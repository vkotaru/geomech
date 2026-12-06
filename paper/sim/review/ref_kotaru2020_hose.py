"""Check the hose model of geomech against the equations printed in the source paper.

    python sim/review/ref_kotaru2020_hose.py

Reference: P. Kotaru, K. Sreenath, "Multiple quadrotors carrying a flexible hose:
dynamics, differential flatness and control", IFAC-PapersOnLine 2020 (arXiv:1911.12650v2),
Eqs. (4)-(6) and the notation (14), coded from the printed page:

    M{q} [v̇0; ω̇1; ...; ω̇n] = rhs,                                                    (5)
      row 0:  M00 v̇0 - Σ_j q_j^× M0j ω̇_j = Σ_i M0i |ω_i|² q_i + Σ_{k=0}^n u_k
      row i:  -Mi0 q_i^× v̇0 - Mii ω̇_i + Σ_{j≠i} Mij q_i^× q_j^× ω̇_j
                  = -Σ_k Mik |ω_k|² q_i^× q_k - l_i q_i^× Σ_{k=i}^n u_k
    J_j Ω̇_j = M_j - Ω_j × J_j Ω_j,  j ∈ I                                              (6)
    u_i = -m̄_i g e3 + f_i R_i e3 1_i,  m̄_i = m_i + m_Qi 1_i,
    M00 = Σ_{k=0}^n m̄_k,  M0i = Mi0 = l_i Σ_{k=i}^n m̄_k,  Mij = Σ_{k=max(i,j)}^n m̄_k l_i l_j.   (14)

Conventions of the paper, the same as geomech's: e3 points up (gravity -m̄ g e3), x_0 is the
first joint of the hose and q_i points from x_{i-1} to x_i (Eq. 1), Ω_j is the body angular
velocity, thrust f_j R_j e3 acts at joint j (Eq. 9), quadrotors attached at the joints I.
No internal forces appear in (5), so nothing is eliminated.

Two comparisons, at the default and at random parameters, seeds SEEDS:
(a) residual: geomech returns forces minus inertia (E = 0), so its x_0 equation is
    -(row 0 lhs - rhs) and its q_i equation is the tangent projection of (row i lhs - rhs)
    (row i is l_i q_i × Σ_{k≥i}(u_k - m̄_k a_k), up to -Mii ω̇_i = Mii q_i^× q_i^× ω̇_i on the
    tangent plane); its R_j equation is rhs - lhs of (6);
(b) forward dynamics: solve the printed (5) for v̇0, ω̇_i (its q_i-components force
    q_i · ω̇_i = 0) and (6) for Ω̇_j, then evaluate geomech's equations there (zero expected).

The library system multi_quadrotor_hose is I = {0, n}; the general attachment sets of the
paper are also checked through hose_system(n, attach).
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from check_appendix import (  # noqa: E402
    SEEDS,
    Evaluator,
    State,
    cross,
    derived,
    dot,
    project,
    random_params,
    relative,
)

import geomech.systems as S  # noqa: E402
from geomech.numeric import _kinematic_symbols  # noqa: E402
from geomech.systems.aerial import hose_system  # noqa: E402


def hat(v):
    a, b, c = np.ravel(v)
    return np.array([[0.0, -c, b], [c, 0.0, -a], [-b, a, 0.0]])


def states(system):
    for randomize in (False, True):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            params = random_params(system, rng) if randomize else None
            yield State(system, rng, params)


def paper_blocks(x, n, attach):
    """Printed mass matrix M{q} (3(n+1) square), right side of (5), and the data of (6)."""
    g, e3 = x["g"], x["e3"]
    l = {i: x[f"l{i}"] for i in range(1, n + 1)}
    mbar = [x[f"m{k}"] + (x[f"m_Q{k}"] if k in attach else 0.0) for k in range(n + 1)]
    q = {i: x.q(f"q{i}")[0] for i in range(1, n + 1)}
    w = {i: x.q(f"q{i}")[1] for i in range(1, n + 1)}
    u = []
    for k in range(n + 1):
        uk = -mbar[k] * g * e3
        if k in attach:
            uk = uk + x[f"f{k}"] * x.q(f"R{k}")[0] @ e3
        u.append(uk)
    # Eq. (14)
    M00 = sum(mbar)
    M0 = {i: l[i] * sum(mbar[i:]) for i in range(1, n + 1)}
    Mij = {
        (i, j): sum(mbar[max(i, j) :]) * l[i] * l[j]
        for i in range(1, n + 1)
        for j in range(1, n + 1)
    }
    I3 = np.eye(3)
    Mbig = np.zeros((3 * (n + 1), 3 * (n + 1)))
    rhs = np.zeros((3 * (n + 1), 1))
    blk = lambda r, c, B: Mbig.__setitem__((slice(3 * r, 3 * r + 3), slice(3 * c, 3 * c + 3)), B)
    blk(0, 0, M00 * I3)
    for j in range(1, n + 1):
        blk(0, j, -hat(q[j]) * M0[j])
    rhs[0:3] = sum(M0[i] * dot(w[i], w[i]) * q[i] for i in range(1, n + 1)) + sum(u)
    for i in range(1, n + 1):
        blk(i, 0, -M0[i] * hat(q[i]))
        for j in range(1, n + 1):
            blk(i, j, -Mij[i, i] * I3 if j == i else Mij[i, j] * hat(q[i]) @ hat(q[j]))
        r = -sum(Mij[i, k] * dot(w[k], w[k]) * cross(q[i], q[k]) for k in range(1, n + 1))
        r = r - l[i] * cross(q[i], sum(u[i:]))
        rhs[3 * i : 3 * i + 3] = r
    return Mbig, rhs


def check(system, n, attach, label):
    eqs = derived(system)
    assert set(eqs) == {"x_0"} | {f"q{i}" for i in range(1, n + 1)} | {
        f"R{k}" for k in attach
    }, sorted(eqs)
    worst = {"x_0 (5, row 0)": 0.0, "q_i (5, rows 1..n)": 0.0, "R_j (6)": 0.0, "forward": 0.0}
    keys = {str(v): k for v, k in _kinematic_symbols(system.variables)}
    for x in states(system):
        ev = Evaluator(env=dict(x.env))
        Mbig, rhs = paper_blocks(x, n, attach)
        acc = np.vstack([x.q("x_0")[2]] + [x.q(f"q{i}")[2] for i in range(1, n + 1)])
        res = Mbig @ acc - rhs  # lhs - rhs of (5), row by row
        got = ev(eqs["x_0"])
        worst["x_0 (5, row 0)"] = max(worst["x_0 (5, row 0)"], relative(got, -res[0:3]))
        for i in range(1, n + 1):
            g_, w_ = project(system, x, f"q{i}", ev(eqs[f"q{i}"]), res[3 * i : 3 * i + 3])
            worst["q_i (5, rows 1..n)"] = max(worst["q_i (5, rows 1..n)"], relative(g_, w_))
        for k in attach:
            J, M = x[f"J{k}"], x[f"M{k}"]
            _, Om, Omd = x.q(f"R{k}")
            want = M - cross(Om, J @ Om) - J @ Omd  # rhs - lhs of (6)
            worst["R_j (6)"] = max(worst["R_j (6)"], relative(ev(eqs[f"R{k}"]), want))
        # (b) forward dynamics of the printed equations, then geomech's residual there
        scale = max(np.max(np.abs(ev(eq))) for eq in eqs.values())
        sol = np.linalg.solve(Mbig, rhs)
        x.env[keys["x_0"][2]] = sol[0:3]
        for i in range(1, n + 1):
            x.env[keys[f"q{i}"][2]] = sol[3 * i : 3 * i + 3]
            assert abs(dot(x.q(f"q{i}")[0], sol[3 * i : 3 * i + 3])) < 1e-9
        for k in attach:
            J, M = x[f"J{k}"], x[f"M{k}"]
            _, Om, _ = x.q(f"R{k}")
            x.env[keys[f"R{k}"][2]] = np.linalg.solve(J, M - cross(Om, J @ Om))
        ev = Evaluator(env=dict(x.env))
        for v, eq in eqs.items():
            (r,) = project(system, x, v, ev(eq))
            worst["forward"] = max(worst["forward"], float(np.max(np.abs(r))) / max(1.0, scale))
    for k, v in worst.items():
        print(f"Kotaru 2020 hose, {label:<34} {k:<20} worst relative difference {v:.1e}")
    return max(worst.values())


def main():
    worst = 0.0
    for n in (1, 2, 3, 4):
        system = S.get("multi_quadrotor_hose", n_links=n)
        worst = max(worst, check(system, n, (0, n), f"multi_quadrotor_hose n={n}, I={{0,{n}}}"))
    for n, attach in ((3, (0,)), (3, (1,)), (3, (0, 1, 3)), (4, (0, 2, 4))):
        label = f"hose_system n={n}, I={{{','.join(map(str, attach))}}}"
        worst = max(worst, check(hose_system(n, attach), n, attach, label))
    print(f"worst: {worst:.1e}")


if __name__ == "__main__":
    main()
