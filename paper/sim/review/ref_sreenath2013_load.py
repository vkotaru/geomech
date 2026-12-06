"""Check geomech's quadrotor_suspended_load against the equations printed in the source paper.

    python sim/review/ref_sreenath2013_load.py

Reference: K. Sreenath, T. Lee, V. Kumar, "Geometric control and differential flatness of
a quadrotor UAV with a cable-suspended load", 52nd IEEE CDC, 2013, pp. 2269-2274
(lab copy https://hybrid-robotics.berkeley.edu/publications/CDC2013.pdf), Section II-A.

Conventions of the paper (Table I, Eqs. (1)-(3)): q is the unit vector from the quadrotor
to the load, x_Q = x_L - l q (1); U = m_Q g e3·x_Q + m_L g e3·x_L (3), so e3 points up,
as in geomech; R maps the body frame to the inertial frame; Ω, M and J_Q are in the body
frame; the thrust f R e3 acts on the quadrotor; ξ·q = 0. These are geomech's conventions
(J_Q = J), so no change of frame is needed. The equations printed in the paper, solved
for the accelerations, with the cable tension already eliminated:

    (6)  (m_Q + m_L)(v̇_L + g e3) = (q·f R e3 - m_Q l (q̇·q̇)) q,
    (8)  m_Q l ω̇ = -q × f R e3,
    (10) J_Q Ω̇ + Ω × J_Q Ω = M,
    (11) m_Q l q̈ + m_Q l (q̇·q̇) q = q × (q × f R e3)       (Remark 2),

with q̇ = ω × q (7) and Ṙ = R Ω̂ (9) the kinematics geomech uses.

geomech returns forces minus inertia for δx_L, ξ and η. With F_L = m_L(ẍ_L + g e3) and
F_Q = m_Q(ẍ_Q + g e3) - f R e3 (ẍ_Q = ẍ_L - l q̈), d'Alembert's principle with
δx_Q = δx_L - l ξ × q gives E_x = -(F_L + F_Q), E_q = l q × F_Q, E_R = M - (J Ω̇ + Ω × J Ω).
Three comparisons, at the default and at random parameters, seeds SEEDS:

(a) residuals at arbitrary accelerations (ω ⊥ q, ω̇ ⊥ q). The printed equations are
    linear combinations of the variational ones; with P = I - q qᵀ and μ = m_Q / m_L,
        r6  = -(I + μ P) E_x + (1 + μ) q × E_q / l,
        P r8 = -(1 + μ) E_q / l - μ P (q × E_x),
        r11 = -μ P E_x + (1 + μ) q × E_q / l,
        r10 = -E_R,
    where r_k is the printed Eq. (k) coded as lhs - rhs. Each r_k is computed from the
    paper's formula, the right-hand side from compute_eom's output.
(b) forward dynamics: the accelerations given by (6), (8), (10) are substituted into
    compute_eom's equations, which must vanish (relative to their size at the sampled
    accelerations).
(c) the accelerations solved from compute_eom's equations (with q·ω̇ = 0) are compared
    with those of (6), (8), (10).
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


def states(system):
    for randomize in (False, True):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            params = random_params(system, rng) if randomize else None
            yield State(system, rng, params)


def acc_keys(system):
    return {str(v): ks[2] for v, ks in _kinematic_symbols(system.variables)}


def paper_accelerations(x):
    """v̇_L, ω̇, Ω̇ from the printed Eqs. (6), (8), (10)."""
    mQ, mL, l, g, e3, J, f, M = (x[k] for k in ("m_Q", "m_L", "l", "g", "e3", "J", "f", "M"))
    q, w, _ = x.q("q")
    R, Om, _ = x.q("R")
    fRe3 = f * R @ e3
    qd = cross(w, q)
    aL = (dot(q, fRe3) - mQ * l * dot(qd, qd)) * q / (mQ + mL) - g * e3  # (6)
    wd = -cross(q, fRe3) / (mQ * l)  # (8)
    Omd = np.linalg.solve(J, M - cross(Om, J @ Om))  # (10)
    return aL, wd, Omd


def paper_residuals(x):
    """Printed Eqs. (6), (8), (10), (11) as lhs - rhs at the accelerations of x."""
    mQ, mL, l, g, e3, J, f, M = (x[k] for k in ("m_Q", "m_L", "l", "g", "e3", "J", "f", "M"))
    _, _, aL = x.q("x_L")
    q, w, wd = x.q("q")
    R, Om, Omd = x.q("R")
    fRe3 = f * R @ e3
    qd = cross(w, q)
    qdd = qddot_s2(q, w, wd)
    return {
        "6": (mQ + mL) * (aL + g * e3) - (dot(q, fRe3) - mQ * l * dot(qd, qd)) * q,
        "8": mQ * l * wd + cross(q, fRe3),
        "10": J @ Omd + cross(Om, J @ Om) - M,
        "11": mQ * l * qdd + mQ * l * dot(qd, qd) * q - cross(q, cross(q, fRe3)),
    }


def set_acc(x, system, aL, wd, Omd):
    keys = acc_keys(system)
    x.env[keys["x_L"]], x.env[keys["q"]], x.env[keys["R"]] = aL, wd, Omd
    x.kin = {str(v): tuple(x.env[k] for k in ks) for v, ks in _kinematic_symbols(system.variables)}


def geomech_values(system, eqs, x):
    ev = Evaluator(env=dict(x.env))
    out = {v: ev(eq) for v, eq in eqs.items()}
    (out["q"],) = project(system, x, "q", out["q"])
    return out


def geomech_accelerations(system, eqs, x):
    """Solve compute_eom's equations (linear in the accelerations) with q·ω̇ = 0."""
    q = x.q("q")[0]

    def residual(z):
        set_acc(x, system, z[0:3].reshape(3, 1), z[3:6].reshape(3, 1), z[6:9].reshape(3, 1))
        E = geomech_values(system, eqs, x)
        return np.concatenate([E["x_L"].ravel(), E["q"].ravel(), E["R"].ravel(), [dot(q, z[3:6])]])

    b = residual(np.zeros(9))
    A = np.column_stack([residual(np.eye(9)[i]) - b for i in range(9)])
    z = np.linalg.lstsq(A, -b, rcond=None)[0]
    left = residual(z)
    assert np.max(np.abs(left)) < 1e-9 * max(1.0, np.max(np.abs(b))), left
    return z[0:3].reshape(3, 1), z[3:6].reshape(3, 1), z[6:9].reshape(3, 1)


def main():
    system = S.get("quadrotor_suspended_load")
    eqs = derived(system)
    assert set(eqs) == {"x_L", "q", "R"}, sorted(eqs)
    worst = {
        "(a) Eq. (6)": 0.0,
        "(a) Eq. (8), tangent part": 0.0,
        "(a) Eq. (10)": 0.0,
        "(a) Eq. (11)": 0.0,
        "(b) E_x at (6),(8),(10)": 0.0,
        "(b) E_q at (6),(8),(10)": 0.0,
        "(b) E_R at (6),(8),(10)": 0.0,
        "(c) v_L dot": 0.0,
        "(c) omega dot": 0.0,
        "(c) Omega dot": 0.0,
    }
    n = 0
    for x in states(system):
        n += 1
        mQ, mL, l = x["m_Q"], x["m_L"], x["l"]
        q, w, wd = x.q("q")
        assert abs(dot(q, w)) < 1e-12 and abs(dot(q, wd)) < 1e-12
        P = np.eye(3) - q @ q.T
        mu = mQ / mL
        # (a) at the sampled (arbitrary) accelerations
        E = geomech_values(system, eqs, x)
        r = paper_residuals(x)
        Ex, Eq, ER = E["x_L"], E["q"], E["R"]
        pred = {
            "6": -(np.eye(3) + mu * P) @ Ex + (1 + mu) * cross(q, Eq) / l,
            "8": -(1 + mu) * Eq / l - mu * P @ cross(q, Ex),
            "10": -ER,
            "11": -mu * P @ Ex + (1 + mu) * cross(q, Eq) / l,
        }
        worst["(a) Eq. (6)"] = max(worst["(a) Eq. (6)"], relative(pred["6"], r["6"]))
        worst["(a) Eq. (8), tangent part"] = max(
            worst["(a) Eq. (8), tangent part"], relative(pred["8"], P @ r["8"])
        )
        worst["(a) Eq. (10)"] = max(worst["(a) Eq. (10)"], relative(pred["10"], r["10"]))
        worst["(a) Eq. (11)"] = max(worst["(a) Eq. (11)"], relative(pred["11"], r["11"]))
        scale = {k: max(1.0, float(np.max(np.abs(v)))) for k, v in E.items()}
        # (b) forward dynamics of the paper, then compute_eom's equations
        a_paper = paper_accelerations(x)
        set_acc(x, system, *a_paper)
        Eb = geomech_values(system, eqs, x)
        for v, label in (("x_L", "E_x"), ("q", "E_q"), ("R", "E_R")):
            key = f"(b) {label} at (6),(8),(10)"
            worst[key] = max(worst[key], float(np.max(np.abs(Eb[v]))) / scale[v])
        # sanity: the printed equations hold at their own accelerations
        assert all(np.max(np.abs(v)) < 1e-9 for v in paper_residuals(x).values())
        # (c) accelerations solved from compute_eom's equations
        a_geo = geomech_accelerations(system, eqs, x)
        for label, ag, ap in zip(("v_L dot", "omega dot", "Omega dot"), a_geo, a_paper):
            worst[f"(c) {label}"] = max(worst[f"(c) {label}"], relative(ag, ap))
    print(
        "Sreenath, Lee, Kumar, CDC 2013 (quadrotor, cable-suspended load) vs "
        f"quadrotor_suspended_load, {n} states (default and random parameters)"
    )
    for k, v in worst.items():
        print(f"  {k:<28} worst relative difference {v:.1e}")
    print(f"worst: {max(worst.values()):.1e}")


if __name__ == "__main__":
    main()
