"""Check geomech's n quadrotors with a point-mass load against the paper that introduced it.

    python sim/review/ref_lee2013_team_pm.py

Reference: T. Lee, K. Sreenath, V. Kumar, "Geometric control of cooperating multiple
quadrotor UAVs with a suspended payload", IEEE CDC 2013, pp. 5510-5515
(hybrid-robotics.berkeley.edu/publications/CDC2013a.pdf), Section II-A, Eqs. (1)-(9),
coded as printed:

    q̇_i = ω_i × q_i,  Ṙ_i = R_i Ω̂_i,  q_i · ω_i = 0,                              (1), (2)
    x_i = y - l_i q_i  (q_i from quadrotor i to the load),
    M_q (ÿ - g e3) = Σ_i ( -m_i l_i |ω_i|² q_i + u_i^∥ ),                          (5)
    ω̇_i = (1/l_i) q̂_i (ÿ - g e3) - 1/(m_i l_i) q̂_i u_i^⊥,                          (6)
    J_i Ω̇_i + Ω_i × J_i Ω_i = M_i,                                                 (7)
    M_q = m_y I + Σ_i m_i q_i q_iᵀ,  u_i = -f_i R_i e3,
    u_i^∥ = q_i q_iᵀ u_i,  u_i^⊥ = (I - q_i q_iᵀ) u_i,                              (8), (9)

with e3 pointing down. A state of geomech (e3 up) is mapped to that frame by D = diag(1,
-1, -1) (rotation by π about e1): y' = D x_L, q' = D q, ω' = D ω, R' = D R D, Ω' = D Ω,
J' = D J D, M' = D M, f unchanged, m_y = m_L. Then u' = D (f R e3), the thrust of geomech.

The paper prints the equations solved for the accelerations, with the cable tensions
already eliminated, so two comparisons are made:

(a) residual map, at random admissible accelerations: with r5, r6_i, r7_i the residuals of
    (5), (6), (7) (lhs - rhs) and P_i = I - q_i q_iᵀ, the equations of geomech must equal,
    after mapping back by Dᵀ,
        x_L:  -(r5 + Σ_i m_i l_i q_i × P_i r6_i)      (force balance on the whole system)
        q_i:  -m_i l_i² P_i r6_i                       (l_i q_i × F_i, compared tangentially)
        R_i:  -r7_i
    These are the identities m_y(ÿ - g e3) + Σ F_i = r5 + Σ m_i l_i q̂_i P_i r6_i and
    q_i × F_i = -m_i l_i P_i r6_i with F_i = m_i(ẍ_i - g e3) - u_i, which hold for any
    accelerations; a wrong term in (5) or (6) breaks them.
(b) forward dynamics: the accelerations given by (5)-(7) at a random state and input are
    substituted into the equations of geomech, which must vanish (scaled by the largest
    equation value at the random accelerations).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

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
from geomech.numeric import _kinematic_symbols  # noqa: E402

D = np.diag([1.0, -1.0, -1.0])  # rotation by π about e1: reverses e3
SIZES = (1, 2, 3, 4, 6)  # default n_quads is 3
E3P = np.array([[0.0], [0.0], [1.0]])  # e3 of the paper (down)


def states(system):
    for randomize in (False, True):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            params = random_params(system, rng) if randomize else None
            yield State(system, rng, params)


def paper_frame(x, n):
    """The state of x in the frame and symbols of the paper."""
    y, yd, ydd = (D @ v for v in x.q("x_L"))
    p = {"my": x["m_L"], "g": x["g"], "y": y, "yd": yd, "ydd": ydd, "quads": []}
    for i in range(1, n + 1):
        q, w, wd = (D @ v for v in x.q(f"q{i}"))
        R, Om, Omd = x.q(f"R{i}")
        Rp = D @ R @ D
        p["quads"].append(
            dict(
                m=x[f"m{i}"],
                l=x[f"l{i}"],
                J=D @ x[f"J{i}"] @ D,
                q=q,
                w=w,
                wd=wd,
                R=Rp,
                Om=D @ Om,
                Omd=D @ Omd,
                u=-x[f"f{i}"] * Rp @ E3P,  # u_i = -f_i R_i e3
                M=D @ x[f"M{i}"],
            )
        )
    return p


def paper_parts(p):
    """Mq, the right side of (5), and per quadrotor u^∥, u^⊥."""
    Mq = p["my"] * np.eye(3)
    rhs5 = np.zeros((3, 1))
    for Q in p["quads"]:
        q = Q["q"]
        Mq = Mq + Q["m"] * q @ q.T
        upar = q @ q.T @ Q["u"]  # (8)
        Q["uperp"] = (np.eye(3) - q @ q.T) @ Q["u"]  # (9)
        rhs5 = rhs5 + (-Q["m"] * Q["l"] * dot(Q["w"], Q["w"]) * q + upar)
    return Mq, rhs5


def rhs6(p, Q, ydd):
    q, l, m = Q["q"], Q["l"], Q["m"]
    return cross(q, ydd - p["g"] * E3P) / l - cross(q, Q["uperp"]) / (m * l)


def rhs7(Q):
    return Q["M"] - cross(Q["Om"], Q["J"] @ Q["Om"])


def residual_map(x, n):
    """(a): the equations of geomech predicted from the residuals of (5)-(7)."""
    p = paper_frame(x, n)
    Mq, r5rhs = paper_parts(p)
    r5 = Mq @ (p["ydd"] - p["g"] * E3P) - r5rhs
    xL = r5
    out = {}
    for i, Q in enumerate(p["quads"], start=1):
        q, m, l = Q["q"], Q["m"], Q["l"]
        P = np.eye(3) - q @ q.T
        r6 = Q["wd"] - rhs6(p, Q, p["ydd"])
        r7 = Q["J"] @ Q["Omd"] - rhs7(Q)
        xL = xL + m * l * cross(q, P @ r6)
        out[f"q{i}"] = D.T @ (-m * l * l * P @ r6)
        out[f"R{i}"] = D.T @ (-r7)
    out["x_L"] = D.T @ (-xL)
    return out


def set_paper_accelerations(x, system, n):
    """(b): solve (5)-(7) for the accelerations and write them into x (geomech frame)."""
    p = paper_frame(x, n)
    Mq, r5rhs = paper_parts(p)
    ydd = p["g"] * E3P + np.linalg.solve(Mq, r5rhs)  # (5)
    acc = {"x_L": D.T @ ydd}
    for i, Q in enumerate(p["quads"], start=1):
        acc[f"q{i}"] = D.T @ rhs6(p, Q, ydd)  # (6)
        acc[f"R{i}"] = D.T @ np.linalg.solve(Q["J"], rhs7(Q))  # (7)
    keys = _kinematic_symbols(system.variables)
    for var, ks in keys:
        x.env[ks[2]] = acc[str(var)]
    x.kin = {str(var): tuple(x.env[k] for k in ks) for var, ks in keys}
    # the paper's own kinematic consistency: ẍ_i = ÿ - l_i q̈_i with q̈ = ω̇ × q - |ω|² q
    for i in range(1, n + 1):
        assert abs(dot(*x.q(f"q{i}")[::2])) < 1e-12  # q · ω̇ = 0 from (6)
        _ = qddot_s2(*x.q(f"q{i}"))


def check(n):
    system = S.get("multi_quadrotor_point_mass", n_quads=n)
    eqs = derived(system)
    worst_a = {k: 0.0 for k in ("x_L", "q_i", "R_i")}
    worst_b = {k: 0.0 for k in ("x_L", "q_i", "R_i")}
    for x in states(system):
        ev = Evaluator(env=dict(x.env))
        want = residual_map(x, n)
        vals = {v: ev(eq) for v, eq in eqs.items()}
        assert set(want) == set(vals)
        for v in eqs:
            got, w = project(system, x, v, vals[v], want[v])
            k = "x_L" if v == "x_L" else v[0] + "_i"
            worst_a[k] = max(worst_a[k], relative(got, w))
        scale = max(float(np.max(np.abs(val))) for val in vals.values())
        set_paper_accelerations(x, system, n)
        ev = Evaluator(env=dict(x.env))
        for v, eq in eqs.items():
            (res,) = project(system, x, v, ev(eq))
            k = "x_L" if v == "x_L" else v[0] + "_i"
            worst_b[k] = max(worst_b[k], float(np.max(np.abs(res))) / max(1.0, scale))
    names = {"x_L": "x_L <- Eq. (5)", "q_i": "q_i <- Eq. (6)", "R_i": "R_i <- Eq. (7)"}
    for k in worst_a:
        print(
            f"Lee 2013 team (n = {n}), {names[k]:<15} residual map {worst_a[k]:.1e}, "
            f"forward dynamics {worst_b[k]:.1e}"
        )
    return max(max(worst_a.values()), max(worst_b.values()))


def main():
    worst = max(check(n) for n in SIZES)
    print(f"worst: {worst:.1e}")


if __name__ == "__main__":
    main()
