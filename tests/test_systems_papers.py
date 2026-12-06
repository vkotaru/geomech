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
    """Every equation of the library with the accelerations *acc* vanishes."""
    s, eom = derived(name)
    zero = dict(env)
    for k, a in acc.items():
        zero[k] = np.zeros_like(np.asarray(env[k], dtype=float))
    full = dict(env)
    for k, a in acc.items():
        full[k] = np.asarray(a, dtype=float).reshape(np.shape(env[k]))
    q = vec(env, "q")
    P = np.eye(3) - np.outer(q, q)
    for key, (var, eq) in eom.items():
        got = np.atleast_1d(np.asarray(Evaluator(env=dict(full))(eq), float)).reshape(-1)
        size = np.atleast_1d(np.asarray(Evaluator(env=dict(zero))(eq), float)).reshape(-1)
        if key == str(s.symbols["q"].get_variation_vector()):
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
