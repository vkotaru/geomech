"""The systems of ``geomech.systems`` taken from papers other than Lee et al. agree with the
equations of motion printed in those papers.

Each paper writes its equations solved for the accelerations (or as a linear system in
them). At ``N_STATES`` random admissible states (``sample_state``: ``|q| = 1``, ``ω ⊥ q``,
``R ∈ SO(3)``, random velocities and inputs) the test computes the accelerations from the
paper's equations, written out below in NumPy, puts them in the state, and evaluates every
equation of ``compute_eom``: each must vanish (on the tangent plane ``(I − qqᵀ)E`` for an
S² equation). The error is relative to ``max(1, |E with zero accelerations|)``, the size
of the terms that the accelerations must balance. Each system is checked at its default
parameters and at a second set with a non-diagonal inertia, so that no product of inertia
is silently assumed zero.
"""

from __future__ import annotations

import functools

import numpy as np
import pytest

from geomech import S2, SO3, compute_eom
from geomech.numeric import Evaluator, hat, sample_state
from geomech.systems import get

N_STATES = 5
TOL = 1e-10
#: the worst relative error of each comparison, printed by ``test_report_paper_errors``
WORST: dict[str, float] = {}
J_FULL = np.array([[0.02, 0.0005, 0.0], [0.0005, 0.025, 0.001], [0.0, 0.001, 0.04]])


@functools.cache
def derived(name):
    s = get(name)
    return s, compute_eom(s.L, s.dW, s.variables)


def acc_key(var):
    """The key of the acceleration of *var* in a ``sample_state`` environment: ω̇ on S², Ω̇
    on SO(3), the second derivative otherwise."""
    if isinstance(var, (S2, SO3)):
        return str(var.get_tangent_vector().t_diff())
    return str(var.t_diff().t_diff())


def vec(env, key):
    return np.asarray(env[key], dtype=float).reshape(3)


def param_sets(s):
    full = dict(s.params)
    full["J"] = J_FULL
    return {"default": dict(s.params), "full J": full}


def states(name, params, seed=0):
    """Random admissible environments with *params*; ``l`` (when a configuration
    variable) is drawn positive."""
    s, _ = derived(name)
    rng = np.random.default_rng(seed)
    for _ in range(N_STATES):
        env = sample_state(s.variables, list(s.inputs), rng)
        for k, v in params.items():
            env[k] = (
                float(v)
                if np.isscalar(v)
                else np.asarray(v, float).reshape((3, 1) if np.ndim(v) == 1 else (3, 3))
            )
        if "l" in env and "l" not in params:
            env["l"] = 0.5 + abs(float(env["l"]))
        yield env


def check(name, label, env, acc):
    """Every equation of the library with the accelerations *acc* vanishes (an S²
    equation on the tangent plane at its point)."""
    s, eom = derived(name)
    zero = dict(env)
    for k, a in acc.items():
        zero[k] = np.zeros_like(np.asarray(env[k], dtype=float))
    full = dict(env)
    for k, a in acc.items():
        full[k] = np.asarray(a, dtype=float).reshape(np.shape(env[k]))
    points = {
        str(v.get_variation_vector()): str(v) for v in s.variables.vectors if isinstance(v, S2)
    }
    for key, (var, eq) in eom.items():
        got = np.atleast_1d(np.asarray(Evaluator(env=dict(full))(eq), float)).reshape(-1)
        size = np.atleast_1d(np.asarray(Evaluator(env=dict(zero))(eq), float)).reshape(-1)
        if key in points:  # an S² equation holds on the tangent plane
            q = vec(env, points[key])
            P = np.eye(3) - np.outer(q, q)
            got, size = P @ got, P @ size
        err = float(np.max(np.abs(got))) / max(1.0, float(np.max(np.abs(size))))
        what = f"{name} ({label})"
        WORST[what] = max(WORST.get(what, 0.0), err)
        assert err < TOL, f"{what}: equation {key} = {got} at the paper's accelerations"


# ---------------------------------------------------------------------------
# Zeng and Sreenath (2019): load suspended from an offset
# ---------------------------------------------------------------------------


def offset_paper_accelerations(env):
    """Zeng and Sreenath (2019), eqs. 7–11 (with eq. 1, ``x_Q = x_L − L q − R r``):

    ``A [ẍ_L + g e₃; Ω̇] = [G₁; G₂] u∥ + [d₁; d₂] + [0; M − Ω × J Ω]`` (eq. 7) with
    ``A = [[m_L I + m_Q q qᵀ, m_Q q q_bᵀ r̂], [−m_Q r̂ q_b qᵀ, J + m_Q (r̂ q_b)(r̂ q_b)ᵀ]]``
    (eq. 11), ``q_b = Rᵀ q``, ``G₁ = m_Q L q qᵀ``, ``G₂ = −m_Q L r̂ q_b qᵀ``,
    ``d₁ = m_Q (q_bᵀ Ω̂² r − L (ω·ω)) q``, ``d₂ = −m_Q (q_bᵀ Ω̂² r − L (ω·ω)) r̂ q_b``,
    ``u = f R e₃ / (m_Q L)``, ``u∥ = (u·q) q``; and
    ``ω̇ = −q̂ u⊥ + q × (ẍ_L + g e₃ − R(Ω̂² + Ω̂̇) r) / L`` (eq. 10), ``u⊥ = −q̂² u``.

    Eq. 7 is six equations in six unknowns: the paper's matrix A is invertible at a generic
    state. The paper's L is the library's l; its e₃ points up, as here.
    """
    mQ, mL, g, L = (float(env[k]) for k in ("m_Q", "m_L", "g", "l"))
    J, R = np.asarray(env["J"], float), np.asarray(env["R"], float)
    e3, r = vec(env, "e3"), vec(env, "r")
    q, w, Om = vec(env, "q"), vec(env, "\\omega_{q}"), vec(env, "\\Omega_{R}")
    f, M = float(env["f"]), vec(env, "M")
    qb, rh, Oh = R.T @ q, hat(r), hat(Om)
    A = np.block(
        [
            [mL * np.eye(3) + mQ * np.outer(q, q), mQ * np.outer(q, qb) @ rh],
            [-mQ * np.outer(rh @ qb, q), J + mQ * np.outer(rh @ qb, rh @ qb)],
        ]
    )
    u = f * R @ e3 / (mQ * L)
    u_par = (u @ q) * q
    u_perp = -hat(q) @ hat(q) @ u
    G = np.vstack([mQ * L * np.outer(q, q), -mQ * L * np.outer(rh @ qb, q)])
    c = qb @ Oh @ Oh @ r - L * (w @ w)
    d = np.concatenate([mQ * c * q, -mQ * c * rh @ qb])
    rhs = G @ u_par + d + np.concatenate([np.zeros(3), M - np.cross(Om, J @ Om)])
    sol = np.linalg.solve(A, rhs)
    xL_dd, Om_d = sol[:3] - g * e3, sol[3:]
    w_d = -hat(q) @ u_perp + np.cross(q, (xL_dd + g * e3 - R @ (Oh @ Oh + hat(Om_d)) @ r) / L)
    return xL_dd, w_d, Om_d


@pytest.mark.parametrize("label", ["default", "full J"])
def test_quadrotor_offset_load_zeng_sreenath_2019_eqs_7_to_11(label):
    """Zeng and Sreenath (2019), eqs. 7–11 (see ``offset_paper_accelerations``): the
    accelerations of the paper's equations satisfy every equation of the library."""
    name = "quadrotor_offset_load"
    s, _ = derived(name)
    xL, q, R = s.symbols["xL"], s.symbols["q"], s.symbols["R"]
    for env in states(name, param_sets(s)[label]):
        xL_dd, w_d, Om_d = offset_paper_accelerations(env)
        acc = {acc_key(xL): xL_dd, acc_key(q): w_d, acc_key(R): Om_d}
        check(name, label, env, acc)


# ---------------------------------------------------------------------------
# Zeng, Kotaru and Sreenath (2019): load suspended from a pulley
# ---------------------------------------------------------------------------


def pulley_paper_accelerations(env):
    """Zeng, Kotaru and Sreenath (2019), eqs. 8 and 10–13:

    ``m_Q L ω̇ = −q × f R e₃ − 2 m_Q L̇ ω`` (eq. 8), ``J Ω̇ = M − τ e_p − Ω × J Ω``
    (eq. 10), and ``D [v̇_L + g e₃; L̈] + H = [(q · f R e₃) q; τ]`` (eq. 11) with
    ``D = [[(m_Q + m_L) I₃, −m_Q q], [m_L r qᵀ, J_P / r]]`` (eq. 12) and
    ``H = [m_Q L (q̇·q̇) q; 0]`` (eq. 13). D is square (4 × 4) with
    ``det D = (J_P (m_Q + m_L) + m_Q m_L r²)(m_Q + m_L)² / r`` (the paper's eq. 14 up to
    the factor (m_Q + m_L)²), so eq. 11 gives v̇_L and L̈. The paper's J_P is the library's
    I_p, its r is 1 / (1/r), its L is l.
    """
    mQ, mL, g, L = (float(env[k]) for k in ("m_Q", "m_L", "g", "l"))
    Ip, r = float(env["I_p"]), 1.0 / float(env["1/r"])
    Ldot = float(env["\\frac{d}{dt}(l)"])
    J, R = np.asarray(env["J"], float), np.asarray(env["R"], float)
    e3, ep = vec(env, "e3"), vec(env, "e_p")
    q, w, Om = vec(env, "q"), vec(env, "\\omega_{q}"), vec(env, "\\Omega_{R}")
    f, M, tau = float(env["f"]), vec(env, "M"), float(env["\\tau"])
    F = f * R @ e3
    w_d = (-np.cross(q, F) - 2 * mQ * Ldot * w) / (mQ * L)
    Om_d = np.linalg.solve(J, M - tau * ep - np.cross(Om, J @ Om))
    qdot = np.cross(w, q)
    D = np.block(
        [
            [(mQ + mL) * np.eye(3), -mQ * q.reshape(3, 1)],
            [mL * r * q.reshape(1, 3), np.array([[Ip / r]])],
        ]
    )
    H = np.concatenate([mQ * L * (qdot @ qdot) * q, [0.0]])
    sol = np.linalg.solve(D, np.concatenate([(q @ F) * q, [tau]]) - H)
    return sol[:3] - g * e3, sol[3], w_d, Om_d


@pytest.mark.parametrize("label", ["default", "full J"])
def test_quadrotor_pulley_load_zeng_kotaru_sreenath_2019_eqs_8_10_to_13(label):
    """Zeng, Kotaru and Sreenath (2019), eqs. 8 and 10–13 (see
    ``pulley_paper_accelerations``): the accelerations of the paper's equations satisfy
    every equation of the library."""
    name = "quadrotor_pulley_load"
    s, _ = derived(name)
    xL, q, R, l = s.symbols["xL"], s.symbols["q"], s.symbols["R"], s.symbols["l"]
    for env in states(name, param_sets(s)[label]):
        xL_dd, l_dd, w_d, Om_d = pulley_paper_accelerations(env)
        acc = {acc_key(xL): xL_dd, acc_key(l): l_dd, acc_key(q): w_d, acc_key(R): Om_d}
        check(name, label, env, acc)


# ---------------------------------------------------------------------------
# Kotaru, Wu and Sreenath (2017): load on an elastic cable with a damper
# ---------------------------------------------------------------------------


def elastic_paper_accelerations(env):
    """Kotaru, Wu and Sreenath (2017), eqs. 9, 11, 13 and 14 (the paper's L is the rest
    length l₀, its l the cable length, q points from the quadrotor to the load):

    ``l̈ = l (q̇·q̇) + (m_Q + m_L)/(m_Q m_L) k (l₀ − l) − (m_Q + m_L)/(m_Q m_L) c l̇
    − (q·f R e₃)/m_Q`` (eq. 14), ``(m_Q + m_L)(v̇_L + g e₃) = (m_Q l̈ + q·f R e₃
    − m_Q l (q̇·q̇)) q`` (eq. 9), ``m_Q l ω̇ = −q × f R e₃ − 2 m_Q l̇ ω`` (eq. 11),
    ``J Ω̇ = M − Ω × J Ω`` (eq. 13).
    """
    mQ, mL, g, k, l0, c = (float(env[x]) for x in ("m_Q", "m_L", "g", "k", "l0", "c"))
    l, ldot = float(env["l"]), float(env["\\frac{d}{dt}(l)"])
    J, R = np.asarray(env["J"], float), np.asarray(env["R"], float)
    e3 = vec(env, "e3")
    q, w, Om = vec(env, "q"), vec(env, "\\omega_{q}"), vec(env, "\\Omega_{R}")
    F = float(env["f"]) * R @ e3
    qdot = np.cross(w, q)
    mr = (mQ + mL) / (mQ * mL)
    l_dd = l * (qdot @ qdot) + mr * k * (l0 - l) - mr * c * ldot - (q @ F) / mQ
    xL_dd = (mQ * l_dd + q @ F - mQ * l * (qdot @ qdot)) * q / (mQ + mL) - g * e3
    w_d = (-np.cross(q, F) - 2 * mQ * ldot * w) / (mQ * l)
    Om_d = np.linalg.solve(J, vec(env, "M") - np.cross(Om, J @ Om))
    return xL_dd, l_dd, w_d, Om_d


@pytest.mark.parametrize("label", ["c = 0", "c random"])
def test_quadrotor_elastic_load_kotaru_wu_sreenath_2017_eqs_9_11_13_14(label):
    """Kotaru, Wu and Sreenath (2017), eqs. 9, 11, 13 and 14 (see
    ``elastic_paper_accelerations``), at the default damper c = 0 and at a random
    c ∈ [0.5, 5] per state: the accelerations of the paper's equations satisfy every
    equation of the library."""
    name = "quadrotor_elastic_load"
    s, _ = derived(name)
    xL, q, R, l = s.symbols["xL"], s.symbols["q"], s.symbols["R"], s.symbols["l"]
    rng = np.random.default_rng(7)
    for env in states(name, dict(s.params)):
        if label != "c = 0":
            env["c"] = float(rng.uniform(0.5, 5.0))
        xL_dd, l_dd, w_d, Om_d = elastic_paper_accelerations(env)
        acc = {acc_key(xL): xL_dd, acc_key(l): l_dd, acc_key(q): w_d, acc_key(R): Om_d}
        check(name, label, env, acc)


# ---------------------------------------------------------------------------
# Bittner and Sreenath (2020): three-link walker, stance dynamics
# ---------------------------------------------------------------------------


def test_three_link_walker_bittner_sreenath_2020_table_3():
    """Bittner and Sreenath (2020), Table 3, three-link walker stance dynamics:

    ``q₁ × ((5/4 m + m_H + m_T) l² q̈₁ + ½ m l² q̈₂ + m_T l L q̈₃ + (3/2 m + m_H + m_T) g l e₃)
    = 0``, ``q₂ × (½ m l² q̈₁ + ¼ m l² q̈₂ + ½ m g l e₃) = q₂ × τ₂``,
    ``q₃ × (m_T l L q̈₁ + m_T L² q̈₃ + m_T g L e₃) = q₃ × τ₃``.

    In the library's convention (``E = −(Euler–Lagrange) + forcing``, as for Lee et al.
    eq. 5.38 in ``tests/test_systems_book.py``) each equation reads ``E_i = −q_i × (…) +
    q_i × τ_i``, compared on the tangent plane at random states and accelerations, with
    ``q̈ = ω̇ × q + ω × (ω × q)``.
    """
    name = "three_link_walker"
    s, eom = derived(name)
    for env in states(name, dict(s.params)):
        m, mH, mT, g, l, L = (float(env[k]) for k in ("m", "m_H", "m_T", "g", "l", "L"))
        e3 = vec(env, "e3")
        q, qdd = {}, {}
        for i in (1, 2, 3):
            qi, wi = vec(env, f"q{i}"), vec(env, f"\\omega_{{q{i}}}")
            wd = vec(env, f"\\frac{{d}}{{dt}}(\\omega_{{q{i}}})")
            q[i], qdd[i] = qi, np.cross(wd, qi) + np.cross(wi, np.cross(wi, qi))
        tau2, tau3 = vec(env, "\\tau_2"), vec(env, "\\tau_3")
        paper = {
            1: np.cross(
                q[1],
                (1.25 * m + mH + mT) * l * l * qdd[1]
                + 0.5 * m * l * l * qdd[2]
                + mT * l * L * qdd[3]
                + (1.5 * m + mH + mT) * g * l * e3,
            ),
            2: np.cross(
                q[2], 0.5 * m * l * l * qdd[1] + 0.25 * m * l * l * qdd[2] + 0.5 * m * g * l * e3
            )
            - np.cross(q[2], tau2),
            3: np.cross(q[3], mT * l * L * qdd[1] + mT * L * L * qdd[3] + mT * g * L * e3)
            - np.cross(q[3], tau3),
        }
        for i in (1, 2, 3):
            var = s.symbols[f"q{i}"]
            got = np.asarray(Evaluator(env=dict(env))(eom[str(var.get_variation_vector())][1]))
            got = got.reshape(3)
            P = np.eye(3) - np.outer(q[i], q[i])
            ref = -paper[i]
            err = float(np.max(np.abs(P @ (got - ref)))) / max(1.0, float(np.max(np.abs(ref))))
            WORST[name] = max(WORST.get(name, 0.0), err)
            assert err < TOL, f"{name}: q{i} equation {got} vs paper {ref} ({err:.1e})"


def _walker_flight(env, xdd, coupling):
    """The library's equations of ``three_link_walker_flight`` written from Table 3 of
    Bittner and Sreenath (2020): ``E_i = −q_i × (…) + q_i × τ_i`` for the links and
    ``E_x = −(…)`` for the foot, with the coefficients of the coupling to ẍ (and the x
    equation) taken from *coupling*."""
    m, mH, mT, g, l, L = (float(env[k]) for k in ("m", "m_H", "m_T", "g", "l", "L"))
    e3 = vec(env, "e3")
    q, qdd = {}, {}
    for i in (1, 2, 3):
        qi, wi = vec(env, f"q{i}"), vec(env, f"\\omega_{{q{i}}}")
        wd = vec(env, f"\\frac{{d}}{{dt}}(\\omega_{{q{i}}})")
        q[i], qdd[i] = qi, np.cross(wd, qi) + np.cross(wi, np.cross(wi, qi))
    c = coupling(m, mH, mT, l, L)
    tau2, tau3 = vec(env, "\\tau_2"), vec(env, "\\tau_3")
    lhs = {
        1: (1.25 * m + mH + mT) * l * l * qdd[1]
        + 0.5 * m * l * l * qdd[2]
        + mT * l * L * qdd[3]
        + c["x1"] * xdd
        + (1.5 * m + mH + mT) * g * l * e3,
        2: 0.5 * m * l * l * qdd[1]
        + 0.25 * m * l * l * qdd[2]
        + c["x2"] * xdd
        + 0.5 * m * g * l * e3,
        3: mT * l * L * qdd[1] + mT * L * L * qdd[3] + c["x3"] * xdd + mT * g * L * e3,
    }
    ref = {i: -np.cross(q[i], lhs[i]) for i in (1, 2, 3)}
    ref[2] = ref[2] + np.cross(q[2], tau2)
    ref[3] = ref[3] + np.cross(q[3], tau3)
    ref["x"] = -(
        c["x1"] * qdd[1] + c["q2x"] * qdd[2] + c["q3x"] * qdd[3] + c["xx"] * xdd + c["g"] * g * e3
    )
    return q, ref


def _compare_walker_flight(label, env, ref, q):
    name = "three_link_walker_flight"
    s, eom = derived(name)
    keys = {str(s.symbols["x"].delta()): "x"}
    keys.update({str(s.symbols[f"q{i}"].get_variation_vector()): i for i in (1, 2, 3)})
    for key, (_, eq) in eom.items():
        got = np.asarray(Evaluator(env=dict(env))(eq), float).reshape(3)
        i = keys[key]
        r = ref[i]
        P = np.eye(3) if i == "x" else np.eye(3) - np.outer(q[i], q[i])
        err = float(np.max(np.abs(P @ (got - r)))) / max(1.0, float(np.max(np.abs(r))))
        what = f"{name} ({label})"
        WORST[what] = max(WORST.get(what, 0.0), err)
        assert err < TOL, f"{what}: equation {key} {got} vs {r} ({err:.1e})"


def _printed_flight_coupling(m, mH, mT, l, L):
    """The coefficients of Table 3 as printed (flight row)."""
    return {
        "x1": (1.75 * m + mH + 2 * mT) * l,
        "x2": 0.75 * m * l,
        "x3": 2 * mT * L,
        "q2x": 0.75 * m * l + 0.5 * mT * L,
        "q3x": 1.5 * mT * L,
        "xx": 2.5 * m + mH + 4 * mT,
        "g": 2 * m + mH + 2 * mT,
    }


def _corrected_flight_coupling(m, mH, mT, l, L):
    """The same coefficients from the bodies of the paper's figure, the stance foot at x:
    total mass ``M = 2m + m_H + m_T``, first moments about the foot along q₁
    ``(3/2 m + m_H + m_T) l``, along q₂ (about the hip) ``½ m l``, along q₃ ``m_T L``."""
    return {
        "x1": (1.5 * m + mH + mT) * l,
        "x2": 0.5 * m * l,
        "x3": mT * L,
        "q2x": 0.5 * m * l,
        "q3x": mT * L,
        "xx": 2 * m + mH + mT,
        "g": 2 * m + mH + mT,
    }


def test_three_link_walker_flight_table_3_at_zero_foot_acceleration():
    """Bittner and Sreenath (2020), Table 3, three-link walker flight dynamics, the link
    equations as printed:
    ``q₁ × ((5/4 m + m_h + m_t) l² q̈₁ + ½ m l² q̈₂ + m_t l L q̈₃ + (7/4 m + m_h + 2m_t) l ẍ
    + (3/2 m + m_h + m_t) l g e₃) = 0``,
    ``q₂ × (½ m l² q̈₁ + ¼ m l² q̈₂ + ¾ m l ẍ + ½ m l g e₃) = q₂ × τ₂``,
    ``q₃ × (m_t l L q̈₁ + m_t L² q̈₃ + 2m_t L ẍ + m_t L g e₃) = q₃ × τ₃``.

    At ẍ = 0 these are compared exactly as printed (the coefficients of q̈ and of gravity
    are those of the stance model, and right); the coefficients of ẍ and the x equation
    are wrong as printed, see the next test."""
    name = "three_link_walker_flight"
    s, _ = derived(name)
    key = acc_key(s.symbols["x"])
    for env in states(name, dict(s.params)):
        env[key] = np.zeros((3, 1))
        q, ref = _walker_flight(env, np.zeros(3), _printed_flight_coupling)
        _compare_links_only(name, env, ref, q)


def _compare_links_only(name, env, ref, q):
    s, eom = derived(name)
    for i in (1, 2, 3):
        eq = eom[str(s.symbols[f"q{i}"].get_variation_vector())][1]
        got = np.asarray(Evaluator(env=dict(env))(eq), float).reshape(3)
        P = np.eye(3) - np.outer(q[i], q[i])
        err = float(np.max(np.abs(P @ (got - ref[i])))) / max(1.0, float(np.max(np.abs(ref[i]))))
        what = f"{name} (printed, ẍ = 0)"
        WORST[what] = max(WORST.get(what, 0.0), err)
        assert err < TOL, f"{what}: q{i} equation {got} vs {ref[i]} ({err:.1e})"


def test_three_link_walker_flight_table_3_coupling_corrected():
    """Bittner and Sreenath (2020), Table 3, flight row, with the coupling to the foot
    acceleration ẍ corrected. As printed, the row cannot be the Euler–Lagrange equations of
    any Lagrangian of these bodies: the gravity term of the x equation,
    ``(2m + m_h + 2m_t) g e₃``, is not the total weight ``(2m + m_h + m_t) g e₃``, and the
    printed coupling is not symmetric (ẍ appears in the q₂ equation with ``¾ m l`` but q̈₂
    in the x equation with ``¾ m l + ½ m_t L``; in the q₃ equation with ``2 m_t L`` but q̈₃
    in the x equation with ``3/2 m_t L``). Derived from the bodies of the paper's figure
    with x the stance foot (``_corrected_flight_coupling``), the coefficients are:

    ===================  ===========================  ========================
    term                 printed                      corrected
    ===================  ===========================  ========================
    q₁ eq., ẍ            (7/4 m + m_h + 2m_t) l       (3/2 m + m_h + m_t) l
    q₂ eq., ẍ            ¾ m l                        ½ m l
    q₃ eq., ẍ            2 m_t L                      m_t L
    x eq., q̈₁            (7/4 m + m_h + 2m_t) l       (3/2 m + m_h + m_t) l
    x eq., q̈₂            ¾ m l + ½ m_t L              ½ m l
    x eq., q̈₃            3/2 m_t L                    m_t L
    x eq., ẍ             5/2 m + m_h + 4m_t           2m + m_h + m_t
    x eq., g e₃          2m + m_h + 2m_t              2m + m_h + m_t
    ===================  ===========================  ========================

    The library's equations are compared with the printed row with these corrections, at
    random states and accelerations."""
    name = "three_link_walker_flight"
    s, _ = derived(name)
    for env in states(name, dict(s.params)):
        xdd = vec(env, acc_key(s.symbols["x"]))
        q, ref = _walker_flight(env, xdd, _corrected_flight_coupling)
        _compare_walker_flight("corrected coupling", env, ref, q)


def test_three_link_walker_flight_printed_coupling_differs():
    """The printed coupling of Table 3 (flight row) is not what the bodies give: at a
    nonzero foot acceleration the library's equations differ from the row as printed (see
    ``test_three_link_walker_flight_table_3_coupling_corrected``)."""
    name = "three_link_walker_flight"
    s, _ = derived(name)
    env = next(states(name, dict(s.params)))
    xdd = vec(env, acc_key(s.symbols["x"]))
    q, ref = _walker_flight(env, xdd, _printed_flight_coupling)
    with pytest.raises(AssertionError):
        _compare_walker_flight("printed", env, ref, q)
    WORST.pop(f"{name} (printed)", None)


# ---------------------------------------------------------------------------
# Kotaru and Sreenath (2020): quadrotors carrying a flexible hose
# ---------------------------------------------------------------------------


def hose_paper_accelerations(env, n, quads):
    """Kotaru and Sreenath (2020), eqs. 5–6 and 14, for n links and quadrotors at the
    joints *quads*:

    ``𝕄 [v̇₀; ω̇₁; …; ω̇ₙ] = b`` (eq. 5) with the block rows
    ``[M₀₀ I₃, −q₁^× M₀₁, …, −qₙ^× M₀ₙ]`` and, for i ≥ 1,
    ``[−M_{i0} q_i^×, M_{i1} q_i^× q₁^×, …, −M_{ii} I₃, …, M_{in} q_i^× qₙ^×]``, and
    ``b₀ = Σ_{i≥1} M₀ᵢ ‖ωᵢ‖² qᵢ + Σ_{k=0}^{n} u_k``,
    ``b_i = −Σ_{k≥1} M_{ik} ‖ω_k‖² q_i^× q_k − l_i q_i^× Σ_{k=i}^{n} u_k``;
    ``u_k = −m̄_k g e₃ + f_k R_k e₃ 1_k``, ``m̄_k = m_k + m_{Qk} 1_k``,
    ``M₀₀ = Σ m̄_k``, ``M₀ᵢ = M_{i0} = l_i Σ_{k≥i} m̄_k``, ``M_{ij} = Σ_{k≥max(i,j)} m̄_k l_i l_j``
    (eq. 14); and ``J_j Ω̇_j = M_j − Ω_j × J_j Ω_j`` (eq. 6). The rows i ≥ 1 are q_i^×(…),
    so the system is solved together with ``q_i · ω̇_i = 0``.
    """
    g, e3 = float(env["g"]), vec(env, "e3")
    one = [1.0 if k in quads else 0.0 for k in range(n + 1)]
    mbar = [
        float(env[f"m{k}"]) + (float(env[f"m_Q{k}"]) if k in quads else 0.0) for k in range(n + 1)
    ]
    ls = [0.0] + [float(env[f"l{i}"]) for i in range(1, n + 1)]
    q = [None] + [vec(env, f"q{i}") for i in range(1, n + 1)]
    w = [None] + [vec(env, f"\\omega_{{q{i}}}") for i in range(1, n + 1)]
    u = []
    for k in range(n + 1):
        uk = -mbar[k] * g * e3
        if one[k]:
            uk = uk + float(env[f"f{k}"]) * np.asarray(env[f"R{k}"], float) @ e3
        u.append(uk)

    def Mij(i, j):
        if i == 0 and j == 0:
            return sum(mbar)
        if i == 0 or j == 0:
            k = max(i, j)
            return ls[k] * sum(mbar[k:])
        return sum(mbar[max(i, j) :]) * ls[i] * ls[j]

    N = 3 * (n + 1)
    A = np.zeros((N + n, N))
    b = np.zeros(N + n)
    A[0:3, 0:3] = Mij(0, 0) * np.eye(3)
    for i in range(1, n + 1):
        A[0:3, 3 * i : 3 * i + 3] = -hat(q[i]) * Mij(0, i)
    b[0:3] = sum(Mij(0, i) * (w[i] @ w[i]) * q[i] for i in range(1, n + 1)) + sum(u)
    for i in range(1, n + 1):
        r = slice(3 * i, 3 * i + 3)
        A[r, 0:3] = -Mij(i, 0) * hat(q[i])
        for j in range(1, n + 1):
            blk = -Mij(i, i) * np.eye(3) if j == i else Mij(i, j) * hat(q[i]) @ hat(q[j])
            A[r, 3 * j : 3 * j + 3] = blk
        b[r] = -sum(Mij(i, k) * (w[k] @ w[k]) * hat(q[i]) @ q[k] for k in range(1, n + 1)) - ls[
            i
        ] * hat(q[i]) @ sum(u[i:])
        A[N + i - 1, 3 * i : 3 * i + 3] = q[i]  # q_i · ω̇_i = 0
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    assert np.max(np.abs(A @ sol - b)) < 1e-9 * max(1.0, np.max(np.abs(b))), "eq. 5 inconsistent"
    out = {"v0": sol[0:3], "w": [None] + [sol[3 * i : 3 * i + 3] for i in range(1, n + 1)]}
    out["Om"] = {}
    for k in quads:
        J = np.asarray(env[f"J{k}"], float)
        Om = vec(env, f"\\Omega_{{R{k}}}")
        out["Om"][k] = np.linalg.solve(J, vec(env, f"M{k}") - np.cross(Om, J @ Om))
    return out


def test_three_quadrotor_hose_kotaru_sreenath_2020_eqs_5_6():
    """Kotaru and Sreenath (2020), eqs. 5, 6 and 14 (see ``hose_paper_accelerations``),
    with I = {0, 2, 4}: the accelerations of the paper's equations satisfy every equation
    of the library."""
    name = "three_quadrotor_hose"
    s, _ = derived(name)
    n, quads = 4, (0, 2, 4)
    for env in states(name, dict(s.params)):
        sol = hose_paper_accelerations(env, n, quads)
        acc = {acc_key(s.symbols["x0"]): sol["v0"]}
        for i, qi in enumerate(s.symbols["qs"], start=1):
            acc[acc_key(qi)] = sol["w"][i]
        for k, R in zip(quads, s.symbols["Rs"]):
            acc[acc_key(R)] = sol["Om"][k]
        check(name, "default", env, acc)


def test_wrong_accelerations_are_detected():
    """The check is not vacuous: perturbing one acceleration of the paper's solution makes
    an equation of the library nonzero."""
    name = "quadrotor_pulley_load"
    s, _ = derived(name)
    xL, q, R, l = s.symbols["xL"], s.symbols["q"], s.symbols["R"], s.symbols["l"]
    env = next(states(name, dict(s.params)))
    xL_dd, l_dd, w_d, Om_d = pulley_paper_accelerations(env)
    acc = {acc_key(xL): xL_dd, acc_key(l): l_dd + 1e-3, acc_key(q): w_d, acc_key(R): Om_d}
    with pytest.raises(AssertionError):
        check(name, "perturbed", env, acc)
    WORST.pop(f"{name} (perturbed)", None)


def test_report_paper_errors(capsys):
    """Prints the worst relative error of each comparison (run with ``-s`` to see it)."""
    if not WORST:
        pytest.skip("run with the comparisons above")
    with capsys.disabled():
        for what, err in sorted(WORST.items()):
            print(f"\n  {what}: worst relative error {err:.1e}")
