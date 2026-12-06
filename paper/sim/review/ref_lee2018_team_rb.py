"""Check multi_quadrotor_rigid_load of geomech against the equations printed in two papers.

    python sim/review/ref_lee2018_team_rb.py

Uses the harness of ``check_appendix.py`` (random admissible states at the default and at
random parameters, every seed of SEEDS, ``compute_eom`` output, tangent projection of S²
equations). The reference equations are coded from the printed papers:

* T. Lee, "Geometric control of multiple quadrotor UAVs transporting a cable-suspended
  rigid body", arXiv:1403.3684v2 (the arXiv version of the rigid-body team paper),
  Eqs. (6)-(9). e3 points down, x_i = x_0 + R_0 ρ_i - l_i q_i with q_i from quadrotor i
  toward the payload, u_i = -f_i R_i e3, u∥ = q qᵀ u, u⊥ = (I - q qᵀ) u,
  M_q = m_0 I + Σ m_i q_i q_iᵀ (printed "m_y I"; m_0 is the only payload mass).
  A geomech state (e3 up) is mapped with D = diag(1, -1, -1): x' = D x, q' = D q,
  ω' = D ω, R' = D R D, Ω' = D Ω, J' = D J D, ρ' = D ρ, M' = D M, f unchanged.

* G. Wu, K. Sreenath, "Geometric control of multiple quadrotors transporting a rigid-body
  load", CDC 2014, Section II: the load pose dynamics A [ẍ_L + g e3; Ω̇_L] =
  Σ [b_i1; b_i2](q_i·(f_i/(m_i L_i)) R_i e3 - ω_i·ω_i) + [c1; c2], the cable attitude
  dynamics ω̇_i = q_i × (-(f_i/(m_i L_i)) R_i e3 + (ẍ_L + g e3)/L_i
  + R_L(Ω̂_L² r_i + Ω̂̇_L r_i)/L_i), the quadrotor attitude dynamics, and the compact
  form A [..] = G u + d. e3 up and q_i from quadrotor i to the load: the frame of geomech,
  with L_i = l_i, r_i = ρ_i, q_ib = R_Lᵀ q_i.

Both papers eliminate the cable tensions. With F_i = m_i(ẍ_Qi + g e3) - f_i R_i e3 (the
geomech frame) and r_q the tangent part of the residual of the cable equation, the
identities q_i × F_i = -m_i l_i r_q and F_i⊥ = m_i l_i q_i × r_q map the papers'
residuals onto the equations of compute_eom (forces minus inertia):
    E_xL = -(r_load_translation + Σ m_i l_i q_i × r_q),
    E_RL = -(r_load_rotation + Σ ρ_i × R_Lᵀ (m_i l_i q_i × r_q)),
    E_qi = l_i q_i × F_i = -m_i l_i² r_q,    E_Ri = -J_i r_R.
(compute_eom returns the coefficient of ξ_i, which enters as δx_Qi = -l_i ξ_i × q_i, so
its cable equation is l_i q_i × F_i: the factor -l_i of SCALES in check_appendix.py.)
This is checked per equation at random accelerations (direct). Independently, the papers'
equations are solved for all accelerations at a random state and input, and the equations
of geomech are evaluated there (forward dynamics).
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
from check_appendix import (  # noqa: E402
    SEEDS,
    Evaluator,
    State,
    cross,
    derived,
    dot,
    project,
    qddot_s2,
    random_params,
    relative,
)

import geomech.systems as S  # noqa: E402
from geomech.numeric import _kinematic_symbols, hat  # noqa: E402

D = np.diag([1.0, -1.0, -1.0])
NS = (1, 2, 3, 4)


def states(system):
    for randomize in (False, True):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            params = random_params(system, rng) if randomize else None
            yield State(system, rng, params)


def tangent(q, v):
    return v - dot(q, v) * q


# ------------------------------------------------------------------ Lee, Eqs. (6)-(9)


def lee_residuals(x, n):
    """Residuals (lhs - rhs) of Eqs. (6)-(9), in the frame of the paper (e3 down)."""
    g, e3 = x["g"], x["e3"]
    m0, J0 = x["m_L"], D @ x["J_L"] @ D
    _, _, A = x.q("x_L")
    RL, OL, OdL = x.q("R_L")
    a0, R0, O0, Od0 = D @ A, D @ RL @ D, D @ OL, D @ OdL
    O0h = hat(O0)
    Mq = m0 * np.eye(3)
    lhs6, rhs6 = 0, 0
    lhs7 = J0 @ Od0 + O0h @ J0 @ O0
    rhs7 = 0
    r8, r9 = {}, {}
    for i in range(1, n + 1):
        m, l, f = x[f"m{i}"], x[f"l{i}"], x[f"f{i}"]
        rho = D @ x[f"\\rho_{i}"]
        rh = hat(rho)
        q, w, wd = (D @ v for v in x.q(f"q{i}"))
        Ri, Oi, Odi = x.q(f"R{i}")
        Ri, Oi, Odi = D @ Ri @ D, D @ Oi, D @ Odi
        Ji, Mi = D @ x[f"J{i}"] @ D, D @ x[f"M{i}"]
        u = -f * Ri @ e3
        upar = q @ q.T @ u
        uperp = (np.eye(3) - q @ q.T) @ u
        Mq = Mq + m * q @ q.T
        lhs6 = lhs6 - m * q @ q.T @ R0 @ rh @ Od0
        common = upar - m * l * dot(w, w) * q - m * q @ q.T @ R0 @ O0h @ O0h @ rho
        rhs6 = rhs6 + common
        lhs7 = lhs7 - m * rh @ R0.T @ q @ q.T @ R0 @ rh @ Od0
        lhs7 = lhs7 + m * rh @ R0.T @ q @ q.T @ (a0 - g * e3)
        rhs7 = rhs7 + rh @ R0.T @ common
        rhs8 = hat(q) @ (a0 - g * e3 - R0 @ rh @ Od0 + R0 @ O0h @ O0h @ rho) / l
        rhs8 = rhs8 - hat(q) @ uperp / (m * l)
        r8[i] = wd - rhs8
        r9[i] = Ji @ Odi + cross(Oi, Ji @ Oi) - Mi
    r6 = Mq @ (a0 - g * e3) + lhs6 - rhs6
    r7 = lhs7 - rhs7
    return r6, r7, r8, r9


def lee_to_geomech(x, n):
    """The tension-free equations of geomech, built from the residuals of Lee."""
    r6, r7, r8, r9 = lee_residuals(x, n)
    RL = D @ x.q("R_L")[0] @ D
    trans, rot = r6, r7
    out = {}
    for i in range(1, n + 1):
        m, l = x[f"m{i}"], x[f"l{i}"]
        q = D @ x.q(f"q{i}")[0]
        rq = tangent(q, r8[i])
        Fperp = m * l * cross(q, rq)
        trans = trans + Fperp
        rot = rot + cross(D @ x[f"\\rho_{i}"], RL.T @ Fperp)
        out[f"q{i}"] = -m * l * l * (D.T @ rq)
        out[f"R{i}"] = -D.T @ r9[i]
    out["x_L"] = -D.T @ trans
    out["R_L"] = -D.T @ rot
    named = {"(6)": [r6], "(7)": [r7], "(8)": list(r8.values()), "(9)": list(r9.values())}
    return out, named


# ------------------------------------------------------------- Wu and Sreenath 2014


def wu_residuals(x, n, compact=False):
    """Residuals (lhs - rhs) of the load pose, cable and quadrotor attitude dynamics of
    Wu and Sreenath; ``compact`` uses the matrix form A [..] = G u + d instead."""
    g, e3, mL, JL = x["g"], x["e3"], x["m_L"], x["J_L"]
    _, _, A = x.q("x_L")
    RL, OL, OdL = x.q("R_L")
    OLh = hat(OL)
    A11, A12, A21, A22 = mL * np.eye(3), np.zeros((3, 3)), np.zeros((3, 3)), JL.copy()
    rhs1, rhs2 = np.zeros((3, 1)), np.zeros((3, 1))
    c1, c2 = np.zeros((3, 1)), -cross(OL, JL @ OL)
    rq, rR = {}, {}
    for i in range(1, n + 1):
        m, Li, f = x[f"m{i}"], x[f"l{i}"], x[f"f{i}"]
        r = x[f"\\rho_{i}"]
        rh = hat(r)
        q, w, wd = x.q(f"q{i}")
        Ri, Oi, Odi = x.q(f"R{i}")
        Ji, Mi = x[f"J{i}"], x[f"M{i}"]
        qb = RL.T @ q
        A11 = A11 + m * q @ q.T
        A12 = A12 - m * q @ qb.T @ rh
        A21 = A21 + m * rh @ qb @ q.T
        A22 = A22 + m * (rh @ qb) @ (rh @ qb).T
        s = (qb.T @ OLh @ OLh @ r).item()
        if compact:
            u = f / (m * Li) * Ri @ e3
            rhs1 = rhs1 + m * Li * q @ q.T @ u
            rhs2 = rhs2 + m * Li * rh @ qb @ q.T @ u
            c1 = c1 - m * (s + Li * dot(w, w)) * q
            c2 = c2 - m * (s + Li * dot(w, w)) * (rh @ qb)
            rhs = -hat(q) @ u + cross(q, (A + g * e3 + RL @ (OLh @ OLh + hat(OdL)) @ r) / Li)
        else:
            k = dot(q, f / (m * Li) * Ri @ e3) - dot(w, w)
            rhs1 = rhs1 + m * Li * q * k
            rhs2 = rhs2 + m * Li * rh @ qb * k
            c1 = c1 - m * s * q
            c2 = c2 - m * s * (rh @ qb)
            inner = -f / (m * Li) * Ri @ e3 + (A + g * e3) / Li
            inner = inner + RL @ (OLh @ OLh @ r + hat(OdL) @ r) / Li
            rhs = cross(q, inner)
        rq[i] = wd - rhs
        rR[i] = Odi - np.linalg.solve(Ji, -cross(Oi, Ji @ Oi) + Mi)
    z = np.vstack([A + g * e3, OdL])
    Am = np.block([[A11, A12], [A21, A22]])
    res = Am @ z - np.vstack([rhs1 + c1, rhs2 + c2])
    return res[:3], res[3:], rq, rR


def wu_to_geomech(x, n, compact=False):
    r1, r2, rq, rR = wu_residuals(x, n, compact)
    RL = x.q("R_L")[0]
    trans, rot, out = r1, r2, {}
    for i in range(1, n + 1):
        m, l = x[f"m{i}"], x[f"l{i}"]
        q = x.q(f"q{i}")[0]
        t = tangent(q, rq[i])
        Fperp = m * l * cross(q, t)
        trans = trans + Fperp
        rot = rot + cross(x[f"\\rho_{i}"], RL.T @ Fperp)
        out[f"q{i}"] = -m * l * l * t
        out[f"R{i}"] = -x[f"J{i}"] @ rR[i]
    out["x_L"] = -trans
    out["R_L"] = -rot
    named = {
        "load translation": [r1],
        "load rotation": [r2],
        "cable": list(rq.values()),
        "quadrotor attitude": list(rR.values()),
    }
    return out, named


# ------------------------------------------------------------------- the comparisons


def solve_paper(x, system, n, residuals):
    """Set the accelerations of x so that the paper's equations hold at its state."""
    keys_list = _kinematic_symbols(system.variables)
    acc = [ks[2] for _, ks in keys_list]

    def refresh():
        x.kin = {str(v): tuple(x.env[k] for k in ks) for v, ks in keys_list}

    def res(z):
        for j, k in enumerate(acc):
            x.env[k] = z[3 * j : 3 * j + 3].reshape(3, 1)
        refresh()
        _, named = residuals(x, n)
        return np.concatenate([np.ravel(v) for vs in named.values() for v in vs])

    size = 3 * len(acc)
    b = res(np.zeros(size))
    A = np.column_stack([res(np.eye(size)[j]) - b for j in range(size)])
    assert A.shape[0] == size, A.shape
    z = np.linalg.solve(A, -b)
    left = res(z)
    assert np.max(np.abs(left)) < 1e-9, left


def compare(label, residuals, eqnames):
    worst = {}
    for n in NS:
        system = S.get("multi_quadrotor_rigid_load", n_quads=n)
        eqs = derived(system)
        for x in states(system):
            ev = Evaluator(env=dict(x.env))
            want, _ = residuals(x, n)
            assert set(want) == set(eqs), (sorted(want), sorted(eqs))
            for v, eq in eqs.items():
                got, w = project(system, x, v, ev(eq), want[v])
                key = "direct " + eqnames(v)
                worst[key] = max(worst.get(key, 0.0), relative(got, w))
            scale = max(np.max(np.abs(ev(eq))) for eq in eqs.values())
            solve_paper(x, system, n, residuals)
            ev = Evaluator(env=dict(x.env))
            for v, eq in eqs.items():
                (r,) = project(system, x, v, ev(eq))
                key = "forward dynamics, geomech " + v.rstrip("0123456789")
                worst[key] = max(worst.get(key, 0.0), float(np.max(np.abs(r))) / max(1, scale))
    for k, v in worst.items():
        print(f"{label}: {k:<44} worst relative difference {v:.1e}")
    return max(worst.values())


def lee_names(v):
    return {"x_L": "x_L  <- Eqs. (6), (8)", "R_L": "R_L  <- Eqs. (7), (8)"}.get(
        v, "q_i  <- Eq. (8)" if v.startswith("q") else "R_i  <- Eq. (9)"
    )


def wu_names(v):
    return {"x_L": "x_L  <- load pose, cable", "R_L": "R_L  <- load pose, cable"}.get(
        v, "q_i  <- cable attitude" if v.startswith("q") else "R_i  <- quadrotor attitude"
    )


def main():
    print(f"n = {NS}, seeds {list(SEEDS)}, default and random parameters")
    results = [
        compare("Lee (arXiv:1403.3684v2)", lee_to_geomech, lee_names),
        compare("Wu-Sreenath CDC 2014", wu_to_geomech, wu_names),
        compare(
            "Wu-Sreenath CDC 2014, compact form",
            lambda x, n: wu_to_geomech(x, n, compact=True),
            wu_names,
        ),
    ]
    print(f"worst: {max(results):.1e}")


if __name__ == "__main__":
    main()
