"""Check the elastic-cable quadrotor of geomech against the equations printed in the paper.

    python sim/review/ref_kotaru2017_elastic.py

Paper: P. Kotaru, G. Wu, K. Sreenath, "Dynamics and control of a quadrotor with a payload
suspended through an elastic cable", ACC 2017, pp. 3906-3913 (PDF of the authors' lab,
hybrid-robotics.berkeley.edu/publications/ACC2017_QuadLoad_ElasticCable.pdf).

Conventions of the paper (Sec. II, Table I): e3 points up (U = m_Q g e3.x_Q + m_L g e3.x_L
+ k(L - l)^2 / 2, Eq. 3), q is the unit vector from the quadrotor to the load,
x_L = x_Q + l q (Eq. 4), Omega in the body frame, omega with q' = omega x q, rest length L,
stretched length l, damping c. Those are the conventions of geomech (quadrotor_elastic_load)
with L -> l0 and c = 0 (geomech has no cable damping); no frame change is needed.

Equations compared, all coded as printed:

* (66)-(69), the Lagrange-d'Alembert equations of Appendix A, i.e. the coefficients of
  delta x_L, delta l, xi, eta in (65). (68) is printed as q x [bracket] = 0; the bracket
  (the xi coefficient of (65)) is compared, and q x (bracket) with q x (geomech).
* Remark 4, the Newton-Euler model with tension T = (k(L - l) - c l') q:
  m_Q(x_Q'' + g e3) = f R e3 - T, m_L(x_L'' + g e3) = T, tension eliminated by d'Alembert
  projection onto delta x_Q = delta x_L - delta l q - l xi x q.
* (8)-(14), the reduced equations: solved for (v_L', omega', Omega', l'') with q.omega' = 0
  at a random state and input; the equations of geomech (and the appendix display of
  check_appendix.quadrotor_elastic_load) are evaluated there and must vanish.
* Paper-internal check with damping c != 0: the solution of (9), (11), (13), (14) must
  satisfy (66)-(69) and Remark 4 (geomech is not involved).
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
from check_appendix import quadrotor_elastic_load as appendix_hand  # noqa: E402

import geomech.systems as S  # noqa: E402
from geomech.numeric import _kinematic_symbols  # noqa: E402

NAME = "quadrotor_elastic_load"


def states(system):
    for randomize in (False, True):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            params = random_params(system, rng) if randomize else None
            yield State(system, rng, params), rng


def kin(x):
    mQ, mL, k, L, g, e3 = x["m_Q"], x["m_L"], x["k"], x["l0"], x["g"], x["e3"]
    l, ld, ldd = x.q("l")
    _, _, aL = x.q("x_L")
    q, w, wd = x.q("q")
    R, Om, Omd = x.q("R")
    F = x["f"] * R @ e3
    qd = cross(w, q)
    qdd = qddot_s2(q, w, wd)
    return mQ, mL, k, L, g, e3, l, ld, ldd, aL, q, w, wd, qd, qdd, R, Om, Omd, F


def appendix_A(x, c=0.0):
    """Coefficients of delta x_L, delta l, xi, eta in (65), as printed in (66)-(69)."""
    mQ, mL, k, L, g, e3, l, ld, ldd, aL, q, w, wd, qd, qdd, R, Om, Omd, F = kin(x)
    J, M = x["J"], x["M"]
    chain = ldd * q + 2 * ld * qd + l * qdd  # l''q + 2 l'q' + l q''
    e66 = mQ * chain + F - (mQ + mL) * (aL + g * e3)  # rhs - lhs of (66)
    e67 = mQ * dot(q, aL + g * e3) - mQ * dot(q, chain) + k * (L - l) - c * ld - dot(q, F)
    bracket68 = cross(q, mQ * l * (aL - chain)) + cross(q, mQ * l * g * e3 - l * F)
    e69 = -J @ Omd - cross(Om, J @ Om) + M
    return {"x_L": e66, "l": e67, "q": bracket68, "R": e69}


def remark4(x, c=0.0):
    """Newton-Euler model of Remark 4, projected onto the admissible virtual displacements."""
    mQ, mL, k, L, g, e3, l, ld, ldd, aL, q, w, wd, qd, qdd, R, Om, Omd, F = kin(x)
    J, M = x["J"], x["M"]
    T = (k * (L - l) - c * ld) * q
    aQ = aL - ldd * q - 2 * ld * qd - l * qdd  # from (4)-(6)
    rQ = mQ * (aQ + g * e3) - (F - T)
    rL = mL * (aL + g * e3) - T
    # sum of -r . delta x with delta x_Q = delta x_L - delta l q - l xi x q
    return {
        "x_L": -(rQ + rL),
        "l": dot(q, rQ),
        "q": l * cross(q, rQ),
        "R": M - J @ Omd - cross(Om, J @ Om),
    }


def reduced(x, c=0.0):
    """Residuals (lhs - rhs) of the printed reduced equations (9), (11), (13), (14)."""
    mQ, mL, k, L, g, e3, l, ld, ldd, aL, q, w, wd, qd, qdd, R, Om, Omd, F = kin(x)
    J, M = x["J"], x["M"]
    qF = dot(q, F)
    r9 = (mQ + mL) * (aL + g * e3) - (mQ * ldd + qF - mQ * l * dot(qd, qd)) * q
    r11 = mQ * l * wd - (-cross(q, F) - 2 * mQ * ld * w)
    r13 = J @ Omd - (M - cross(Om, J @ Om))
    mr = (mQ + mL) / (mQ * mL)
    r14 = ldd - (l * dot(qd, qd) + mr * k * (L - l) - mr * c * ld - qF / mQ)
    return [r9, r11, r13, np.array([[r14]]), np.array([[dot(q, wd)]])]


def solve_reduced(x, system, c=0.0):
    """Set the accelerations of x to the solution of (9), (11), (13), (14), q.omega' = 0."""
    keys = _kinematic_symbols(system.variables)
    acc = {str(v): ks[2] for v, ks in keys}
    slots = [("x_L", 3), ("q", 3), ("R", 3), ("l", 1)]

    def put(z):
        i = 0
        for name, n in slots:
            x.env[acc[name]] = z[i : i + n].reshape(3, 1) if n == 3 else float(z[i])
            i += n
        x.kin = {str(v): tuple(x.env[k] for k in ks) for v, ks in keys}

    def res(z):
        put(z)
        return np.concatenate([np.ravel(r) for r in reduced(x, c)])

    size = 10
    b = res(np.zeros(size))
    A = np.column_stack([res(np.eye(size)[i]) - b for i in range(size)])
    z = np.linalg.lstsq(A, -b, rcond=None)[0]
    left = res(z)
    assert np.max(np.abs(left)) < 1e-9 * max(1.0, np.max(np.abs(b))), left


def main():
    system = S.get(NAME)
    eqs = derived(system)
    worst = {}

    def note(key, val):
        worst[key] = max(worst.get(key, 0.0), val)

    for x, rng in states(system):
        ev = Evaluator(env=dict(x.env))
        got = {v: ev(eq) for v, eq in eqs.items()}
        A, B = appendix_A(x), remark4(x)
        q = x.q("q")[0]
        for v in eqs:
            g_, a_ = project(system, x, v, got[v], A[v])
            note(f"(66)-(69) [{v}]", relative(g_, a_))
            g_, b_ = project(system, x, v, got[v], B[v])
            note(f"Remark 4 [{v}]", relative(g_, b_))
        note("(68) printed, q x bracket", relative(cross(q, got["q"]), cross(q, A["q"])))

        # reduced equations (8)-(14): forward dynamics, then geomech and the appendix display
        scale = max(1.0, max(float(np.max(np.abs(v))) for v in got.values()))
        solve_reduced(x, system)
        ev = Evaluator(env=dict(x.env))
        hand = appendix_hand(x)
        for v, eq in eqs.items():
            (res,) = project(system, x, v, ev(eq))
            note(f"(9),(11),(13),(14) -> geomech [{v}]", float(np.max(np.abs(res))) / scale)
            (res,) = project(system, x, v, hand[v])
            note(f"(9),(11),(13),(14) -> 07_appendix [{v}]", float(np.max(np.abs(res))) / scale)

        # paper-internal: damping c != 0 (not in geomech)
        c = float(rng.uniform(0.5, 2.0))
        solve_reduced(x, system, c)
        for name, fn in (("(66)-(69)", appendix_A), ("Remark 4", remark4)):
            for v, r in fn(x, c).items():
                (r,) = project(system, x, v, r)
                note(f"paper-internal c!=0: reduced -> {name}", float(np.max(np.abs(r))) / scale)

    for k, v in worst.items():
        print(f"Kotaru 2017 elastic cable, {k:<44} worst relative difference {v:.1e}")
    print(f"worst: {max(worst.values()):.1e}")


if __name__ == "__main__":
    main()
