"""The derived equations of the robots of ``geomech.systems.robots`` against independent
models (``check_eom`` and the model of the bodies of ``tests/test_systems_physics.py``
check their L and δW; this file checks the equations themselves).

- ``hand``: every acceleration (the palm's ẍ and each link's ω̇) agrees with the
  Euler–Lagrange equations of the hand written in NumPy in its absolute link angles φ,
  ``q = cos φ r + sin φ (a × r)`` (so ``ω = φ̇``), at random states and inputs.
- ``humanoid_floating``: a free flight with zero input, simulated for 0.5 s, keeps the
  angular momentum about the composite centre of mass and the linear momentum less the
  impulse of the weight (``P(t) + m g t e₃``), both computed from the bodies in NumPy.
- ``six_joint_arm``: with the accelerations of the derived equations, each link satisfies
  the Newton–Euler equations of a single rigid body, ``J Ω̇ + Ω × JΩ = Rᵀ Σ moments about
  its centre of mass``, with the joint forces found by the recursion from the tool (the
  rotor on the link pushing on it with its own Newton and Euler equations), and each
  rotor's spin equation ``aₖ·(rate of its angular momentum) = τₖ`` holds.
"""

from __future__ import annotations

import functools

import numpy as np
import pytest

from geomech import to_standard_form
from geomech.codegen import load_module, module_source
from geomech.numeric import expm_so3
from geomech.simulation import accelerations, simulate
from geomech.systems import get
from geomech.systems.robots import (
    HAND_DIGITS,
    HUMANOID_BODIES,
    HUMANOID_SEGMENT,
    _hand_rest,
)

UP = np.array([0.0, 0.0, 1.0])


@functools.cache
def plant(name):
    s = get(name)
    eom = s.derive()
    sf = to_standard_form(eom, s.variables, list(s.inputs))
    layout = s.layout()
    module = load_module(module_source(sf, layout, lagrangian=s.L), f"robots_{name}")
    return s, layout, module


def params(s):
    return {k: (float(v) if np.isscalar(v) else np.asarray(v, float)) for k, v in s.params.items()}


# ---------------------------------------------------------------------------
# Hand: the equations in the link angles
# ---------------------------------------------------------------------------


class HandAngles:
    """The hand in the coordinates ``z = (x, φ₁, …, φ₁₄)``, plain NumPy. A link point is
    linear in the velocities, ``ẋ_c = ẋ + Σ_{j<k} l_j φ̇_j t_j + ½ l_k φ̇_k t_k`` with
    ``t = a × q``, so the mass matrix is ``M = M_palm + Σ m Jᵀ J + diag(I)``; the
    Euler–Lagrange equations ``M z̈ + Ṁ ż − ∂T/∂z + ∂U/∂z = Q`` take ``Ṁ ż`` and ``∂T/∂z``
    by central differences. ``Q = (F, τ_{d,k} − τ_{d,k+1})``."""

    def __init__(self, p):
        self.p = p
        self.links = []  # (tag, k, kind) in variable order
        for _, tag, n in HAND_DIGITS:
            for k in range(1, n + 1):
                self.links.append((tag, k, "t" if tag == "T" else "f"))
        self.n = 3 + len(self.links)

    def frames(self, tag):
        a = self.p[f"a_{{{tag}}}"]
        r = _hand_rest(a, tag)
        return a, r, np.cross(a, r)

    def directions(self, phi):
        q, t = [], []
        for i, (tag, _, _) in enumerate(self.links):
            a, r, s = self.frames(tag)
            qi = np.cos(phi[i]) * r + np.sin(phi[i]) * s
            q.append(qi)
            t.append(np.cross(a, qi))
        return q, t

    def jacobians(self, z):
        """Per link: (mass, centre of mass, 3 × n Jacobian of its velocity)."""
        p = self.p
        q, t = self.directions(z[3:])
        out = []
        i = 0
        for _, tag, nl in HAND_DIGITS:
            joint = z[:3] + p[f"b_{{{tag}}}"]
            Jj = np.zeros((3, self.n))
            Jj[:, :3] = np.eye(3)
            for k in range(1, nl + 1):
                kind = "t" if tag == "T" else "f"
                lk, mk = p[f"l_{{{kind},{k}}}"], p[f"m_{{{kind},{k}}}"]
                Jc = Jj.copy()
                Jc[:, 3 + i] += 0.5 * lk * t[i]
                out.append((mk, joint + 0.5 * lk * q[i], Jc))
                Jj[:, 3 + i] += lk * t[i]
                joint = joint + lk * q[i]
                i += 1
        return out

    def mass(self, z):
        p = self.p
        M = np.zeros((self.n, self.n))
        M[:3, :3] = p["M"] * np.eye(3)
        for m, _, Jc in self.jacobians(z):
            M += m * Jc.T @ Jc
        for i, (_, k, kind) in enumerate(self.links):
            M[3 + i, 3 + i] += p[f"I_{{{kind},{k}}}"]
        return M

    def kinetic(self, z, zd):
        return 0.5 * zd @ self.mass(z) @ zd

    def potential(self, z):
        g = self.p["g"]
        return self.p["M"] * g * z[2] + sum(m * g * c[2] for m, c, _ in self.jacobians(z))

    def accel(self, z, zd, F, tau, eps=1e-6):
        n = self.n
        E = np.eye(n)
        Mdot_zd = (self.mass(z + eps * zd) - self.mass(z - eps * zd)) @ zd / (2 * eps)
        dT = np.array(
            [(self.kinetic(z + eps * E[i], zd) - self.kinetic(z - eps * E[i], zd)) / (2 * eps)
             for i in range(n)]
        )  # fmt: skip
        dU = np.array(
            [(self.potential(z + eps * E[i]) - self.potential(z - eps * E[i])) / (2 * eps)
             for i in range(n)]
        )  # fmt: skip
        Q = np.zeros(n)
        Q[:3] = F
        for i, (tag, k, _) in enumerate(self.links):
            Q[3 + i] += tau[i]
            nxt = i + 1
            if nxt < len(self.links) and self.links[nxt][0] == tag:
                Q[3 + i] -= tau[nxt]
        return np.linalg.solve(self.mass(z), Q - Mdot_zd + dT - dU)


@pytest.mark.parametrize("seed", (0, 1, 2))
def test_hand_matches_the_equations_in_the_link_angles(seed):
    s, layout, module = plant("hand")
    p = params(s)
    model = HandAngles(p)
    rng = np.random.default_rng(seed)
    z = np.concatenate([rng.normal(size=3) * 0.1, rng.uniform(-1.5, 1.5, model.n - 3)])
    zd = np.concatenate([rng.normal(size=3) * 0.3, rng.uniform(-3, 3, model.n - 3)])
    F = rng.normal(size=3)
    tau = rng.normal(size=model.n - 3) * 0.02
    q, _ = model.directions(z[3:])
    slots = {"x": z[:3], "x_dot": zd[:3]}
    for i, (tag, k, _) in enumerate(model.links):
        slots[f"q_{tag}_{k}"] = q[i]
        slots[f"omega_q_{tag}_{k}"] = zd[3 + i]
    state = layout.pack(**slots)
    a = accelerations(module, state, np.concatenate([F, tau]), p)
    ref = model.accel(z, zd, F, tau)
    scale = np.abs(ref).max()
    assert scale > 1.0
    assert np.abs(a - ref).max() < 1e-6 * scale, np.abs(a - ref).max()


# ---------------------------------------------------------------------------
# Humanoid: momentum in free flight
# ---------------------------------------------------------------------------


def humanoid_momentum(layout, p, state):
    """Total mass, centre of mass, linear momentum and angular momentum about the centre
    of mass, from the ten bodies (positions built outward from the pelvis)."""
    u = layout.unpack(state)
    R = {b: u[f"R_{b}"] for b in HUMANOID_BODIES}
    W = {b: R[b] @ u[f"Omega_R_{b}"] for b in HUMANOID_BODIES}

    def moved(base, b, r):  # base point plus R_b r, with its velocity
        v = R[b] @ r
        return base[0] + v, base[1] + np.cross(W[b], v)

    seg = HUMANOID_SEGMENT
    pelvis = (u["x"], u["x_dot"])
    joint = {"T": moved(pelvis, "p", p["w"])}
    joint["uL"] = moved(joint["T"], "T", p["s_{L}"])
    joint["uR"] = moved(joint["T"], "T", p["s_{R}"])
    joint["tL"] = moved(pelvis, "p", p["h_{L}"])
    joint["tR"] = moved(pelvis, "p", p["h_{R}"])
    for a, b in (("uL", "fL"), ("uR", "fR"), ("tL", "sL"), ("tR", "sR")):
        joint[b] = moved(joint[a], a, p[f"l_{{{seg[a]}}}"])
    com = {"p": pelvis, "T": moved(joint["T"], "T", p["c_{T}"])}
    for b in ("uL", "fL", "uR", "fR", "tL", "sL", "tR", "sR"):
        com[b] = moved(joint[b], b, 0.5 * p[f"l_{{{seg[b]}}}"])
    masses = {b: p[f"m_{{{seg[b]}}}"] for b in HUMANOID_BODIES}
    m = sum(masses.values())
    c = sum(masses[b] * com[b][0] for b in HUMANOID_BODIES) / m
    P = sum(masses[b] * com[b][1] for b in HUMANOID_BODIES)
    vc = P / m
    H = np.zeros(3)
    for b in HUMANOID_BODIES:
        Jw = R[b] @ p[f"J_{{{seg[b]}}}"] @ R[b].T
        H += masses[b] * np.cross(com[b][0] - c, com[b][1] - vc) + Jw @ W[b]
    return m, c, P, H


def test_humanoid_free_flight_conserves_momentum():
    s, layout, module = plant("humanoid_floating")
    p = params(s)
    T = 0.5
    traj = simulate(module, s.x0, T, p, dt=5e-4)
    m, _, P0, H0 = humanoid_momentum(layout, p, traj.state[0])
    assert np.linalg.norm(H0) > 1.0  # x0 turns: the check is not trivial
    worst_P = worst_H = 0.0
    for t, state in zip(traj.t, traj.state):
        _, _, P, H = humanoid_momentum(layout, p, state)
        worst_P = max(worst_P, float(np.linalg.norm(P + m * p["g"] * t * UP - P0)))
        worst_H = max(worst_H, float(np.linalg.norm(H - H0)))
    assert worst_P < 1e-8 * max(1.0, np.linalg.norm(P0)), worst_P
    assert worst_H < 1e-7 * np.linalg.norm(H0), worst_H
    E = traj.energy()
    assert np.max(np.abs(E - E[0])) < 1e-8 * abs(E[0])


def test_humanoid_joint_moments_are_internal():
    """Joint moments change neither momentum: P and the angular momentum about the
    centre of mass have the same rates with random joint moments as without (F = 0)."""
    s, layout, module = plant("humanoid_floating")
    p = params(s)
    rng = np.random.default_rng(3)
    u = np.concatenate([np.zeros(3), rng.normal(size=27) * 5.0])
    dt = 1e-3

    def rates(u):
        tr = simulate(module, s.x0, 2 * dt, p, u=lambda t, x: u, dt=dt / 4)
        _, _, P0, H0 = humanoid_momentum(layout, p, tr.state[0])
        _, _, P1, H1 = humanoid_momentum(layout, p, tr.state[-1])
        return P1 - P0, H1 - H0

    dP, dH = rates(u)
    dP0, dH0 = rates(np.zeros(30))
    assert np.linalg.norm(dP - dP0) < 1e-9 and np.linalg.norm(dH - dH0) < 1e-9


# ---------------------------------------------------------------------------
# Arm: the Newton–Euler equations of each link
# ---------------------------------------------------------------------------


def _arm_state(rng, layout):
    slots = {}
    for k in range(1, 7):
        slots[f"R_{k}"] = expm_so3(rng.normal(size=3))
        slots[f"Omega_R_{k}"] = rng.normal(size=3)
        slots[f"psi_{k}"] = float(rng.normal())
        slots[f"psi_{k}_dot"] = float(rng.normal() * 30)
    return slots, layout.pack(**slots)


@pytest.mark.parametrize("seed", (0, 1, 2))
def test_arm_links_satisfy_the_rigid_body_equations(seed):
    s, layout, module = plant("six_joint_arm")
    p = params(s)
    rng = np.random.default_rng(seed)
    slots, state = _arm_state(rng, layout)
    tau = rng.normal(size=6) * 0.2
    acc = accelerations(module, state, tau, p)
    sl = layout.accel_slices
    R = [np.asarray(slots[f"R_{k}"]) for k in range(1, 7)]
    Om = [np.asarray(slots[f"Omega_R_{k}"]) for k in range(1, 7)]
    dpsi = [slots[f"psi_{k}_dot"] for k in range(1, 7)]
    dOm = [acc[sl[f"\\frac{{d}}{{dt}}(\\Omega_{{R_{{{k}}}}})"]] for k in range(1, 7)]
    ddpsi = [float(acc[sl[f"\\frac{{d}}{{dt}}(\\frac{{d}}{{dt}}(\\psi_{{{k}}}))"]][0])
             for k in range(1, 7)]  # fmt: skip
    g = p["g"] * UP
    a = [p[f"a_{{{k}}}"] for k in range(1, 7)]
    Jr = [p[f"J_{{r{k}}}"] for k in range(1, 7)]

    # kinematics: joints p_k, their accelerations, centres of mass and theirs
    pos, pacc = [np.zeros(3)], [np.zeros(3)]
    com, cacc = [], []
    for k in range(6):
        w, al = R[k] @ Om[k], R[k] @ dOm[k]
        r = R[k] @ p[f"l_{{{k + 1}}}"]
        com.append(pos[k] + 0.5 * r)
        cacc.append(pacc[k] + np.cross(al, 0.5 * r) + np.cross(w, np.cross(w, 0.5 * r)))
        pos.append(pos[k] + r)
        pacc.append(pacc[k] + np.cross(al, r) + np.cross(w, np.cross(w, r)))

    def rotor_moment(k):
        """Rate of the inertial angular momentum ``R_{k−1} J_r (Ω_{k−1} + a ψ̇)`` of rotor k
        (index from 0; rotor 0 on the ground)."""
        if k == 0:
            return Jr[0] @ (a[0] * ddpsi[0])
        wr = Om[k - 1] + a[k] * dpsi[k]
        dwr = dOm[k - 1] + a[k] * ddpsi[k]
        return R[k - 1] @ (Jr[k] @ dwr + np.cross(Om[k - 1], Jr[k] @ wr))

    # forces: F[k] from the parent assembly on link k at p_k; rotor k + 1 rides on link k
    F = [np.zeros(3)] * 7
    G = [np.zeros(3)] * 7  # force of link k − 1 on rotor k (index from 0), at p_k
    for k in range(5, -1, -1):
        if k < 5:
            G[k + 1] = p["m_{r}"] * (pacc[k + 1] + g)
        F[k] = F[k + 1] + G[k + 1] + p[f"m_{{{k + 1}}}"] * (cacc[k] + g)
    worst, scale = 0.0, 0.0
    for k in range(6):
        J = p[f"J_{{{k + 1}}}"]
        lhs = J @ dOm[k] + np.cross(Om[k], J @ Om[k])
        moment = np.cross(pos[k] - com[k], F[k]) - np.cross(
            pos[k + 1] - com[k], F[k + 1] + G[k + 1]
        )
        if k < 5:
            moment = moment - rotor_moment(k + 1)
        rhs = R[k].T @ moment
        worst = max(worst, float(np.abs(lhs - rhs).max()))
        scale = max(scale, float(np.abs(lhs).max()))
    assert scale > 0.1
    assert worst < 1e-9 * scale, (worst, scale)
    for k in range(6):
        frame = np.eye(3) if k == 0 else R[k - 1]
        spin = a[k] @ (frame.T @ rotor_moment(k))
        assert abs(spin - tau[k]) < 1e-9 * max(1.0, abs(tau[k])), (k, spin, tau[k])


def test_arm_x0_satisfies_the_hinges_and_gears():
    """The documented constraints hold at ``x0`` (with ``ARM_GEAR_RATIOS``)."""
    from geomech.systems.robots import ARM_AXES, ARM_GEAR_RATIOS, ARM_X0_ANGLES

    s = get("six_joint_arm")
    u = s.layout().unpack(s.x0)
    for k in range(6):
        Rp = np.eye(3) if k == 0 else u[f"R_{k}"]
        Op = np.zeros(3) if k == 0 else u[f"Omega_R_{k}"]
        Rc, Oc, ax = u[f"R_{k + 1}"], u[f"Omega_R_{k + 1}"], np.asarray(ARM_AXES[k])
        b1 = np.cross(ax, [0.3, 0.5, 0.7])
        b1 /= np.linalg.norm(b1)
        for b in (b1, np.cross(ax, b1)):
            assert abs((Rp @ b) @ (Rc @ ax)) < 1e-12
        n = ARM_GEAR_RATIOS[k]
        assert np.isclose(float(u[f"psi_{k + 1}_dot"]), n * ax @ (Oc - Op))
        assert np.isclose(float(u[f"psi_{k + 1}"]), n * ARM_X0_ANGLES[k])
