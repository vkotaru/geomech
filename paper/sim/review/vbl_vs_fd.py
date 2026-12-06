"""Experiment 2: the symbolic variation-based linearization against finite differences.

    GEOMECH_CONTROL=<geomech>/examples/control python sim/review/vbl_vs_fd.py

Part A, the LQR equilibria. For each system of the paper's LQR examples
(``examples/control/run.py`` of the geomech repository, read-only; the first example of
each system), take the example's equilibrium ``x_eq`` and its equilibrium input ``u_eq``
(``control_helper.equilibrium_input``), and compare the reduced ``A``, ``B`` that the
paper's LQR designs with (``geomech.simulation.reduced_linearization`` of the generated
linearization module, before any cyclic coordinate is dropped) against central
differences of the nonlinear generated dynamics (``solve_accelerations``, the simulator's
S² tangent-plane solve) in the same reduced coordinates:

- R, R³: ``x = x_eq + δx``, ``v = v_eq + δv``;
- S¹: ``q = Rot(e, γ) q_eq``, ``ω = ω_eq + δω``;
- S²: ``q = exp((B ξ)^) q_eq``, ``ω = B δω`` (``B = tangent_basis(q_eq)``, ω_eq = 0);
  the configuration rate is ``Bᵀ (q_eq × q̇)`` (the error of ``LQRController.error``) and
  the velocity rate ``Bᵀ ω̇``;
- SO(3): ``R = R_eq exp(η^)``, ``Ω = Ω_eq + δΩ``; ``η̇ = J_r⁻¹(η) (Ω − exp(−η^) Ω_eq)``.

Reported: max |A_sym − A_fd| / max |A_fd| and the same for B, step h = 1e-6 (also
h = 1e-4, 1e-5 in the text output). Timing: ``linearize`` + code generation (once per
system), one evaluation of ``reduced_linearization`` at x_eq, and one finite-difference
Jacobian (2 (n + m) acceleration solves).

Part B, off equilibrium. (B1) For systems without S² points the reduced coordinates above
are exact along a moving reference (``reduced_linearization(..., a=a_ref)``; the
configuration rate uses the exact ``J_r⁻¹``), so the same reduced comparison is made at
states along a trajectory with nonzero Ω: the heavy top spinning, the free rigid body
tumbling under a constant moment, the quadrotor with its rotors' moment, the double rigid
pendulum swinging. (B2) For every system of Part B, S² included (spherical pendulum,
double spherical pendulum, quadrotor with a suspended load swinging), the full blocks
``M_lin, A_lin, B_lin`` are compared with the first variation of the ``compute_eom``
residual ``E(x, a, u)``: ``δE = −M δv̇ + A δx + B δu`` (dynamic rows) against central
differences of ``E`` along perturbation curves that stay on the manifold and on the
constraint set (q·ω = 0, q·ω̇ = 0): ``q_ε = exp(εξ^) q``, ``ω_ε = exp(εξ^)(ω + ε δω_t)``,
``ω̇_ε = exp(εξ^)(ω̇ + ε δω̇_t)``, ``R_ε = R exp(εη^)``; one column per basis
direction of (configuration, velocity, acceleration, input) perturbations. States are taken
at t = 0.3, 0.6, 0.9 s of a 1 s RKMK4 run from the system's ``x0`` (with a constant input
for the forced systems).

Writes ``vbl_fd_rows.tex``, ``vbl_fd_offeq_rows.tex``, ``vbl_fd_macros.tex``,
``vbl_fd.json`` and ``vbl_fd.txt``.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import (  # noqa: E402
    build,
    expm_so3,
    hat,
    log_so3,
    machine,
    machine_line,
    per_call,
    sci,
    secs,
    tex_name,
    write_macros,
)

#: examples/control of the geomech checkout to read; GEOMECH_CONTROL overrides the default
EXAMPLES_DIR = Path(
    os.environ.get(
        "GEOMECH_CONTROL", str(HERE.parents[2] / "examples" / "control")
    )
)
H_MAIN = 1e-6
H_ALL = (1e-4, 1e-5, 1e-6)
ROBOTS = {"humanoid_floating", "hand", "six_joint_arm"}


def rot_axis(e, angle):
    return expm_so3(np.asarray(e, float) * angle)


def jr_inv(eta):
    th = np.linalg.norm(eta)
    E = hat(eta)
    if th < 1e-8:
        return np.eye(3) + 0.5 * E + E @ E / 12.0
    c = 1.0 / th**2 - (1 + np.cos(th)) / (2 * th * np.sin(th))
    return np.eye(3) + 0.5 * E + c * E @ E


class Reduced:
    """The reduced coordinates of ``lqr`` about a reference ``(x_ref, u_ref)``."""

    def __init__(self, model, x_ref, u_ref, p, bases):
        self.model, self.x_ref, self.u_ref, self.p, self.bases = model, x_ref, u_ref, p, bases
        self.cfg_dims, self.vel_dims = [], []
        for v in model.variables:
            d = {"R": 1, "R3": 3, "S1": 1, "S2": 2, "SO3": 3}[v.manifold]
            self.cfg_dims.append(d)
            self.vel_dims.append(d)
            if v.manifold == "S2" and np.linalg.norm(x_ref[v.vel]) > 1e-12:
                raise ValueError("S2 reduced coordinates need ω_ref = 0")
        self.n = sum(self.cfg_dims) + sum(self.vel_dims)

    def split(self, z):
        out, k = [], 0
        for d in self.cfg_dims + self.vel_dims:
            out.append(z[k : k + d])
            k += d
        nv = len(self.cfg_dims)
        return out[:nv], out[nv:]

    def state(self, z):
        x = self.x_ref.copy()
        zc, zv = self.split(z)
        for v, c, w in zip(self.model.variables, zc, zv):
            xr = self.x_ref
            if v.manifold in ("R", "R3"):
                x[v.cfg] = xr[v.cfg] + c
                x[v.vel] = xr[v.vel] + w
            elif v.manifold == "S1":
                e = self.model.axis(v, self.p)
                x[v.cfg] = rot_axis(e, c[0]) @ xr[v.cfg]
                x[v.vel] = xr[v.vel] + w
            elif v.manifold == "S2":
                B = self.bases[v.key]
                q = expm_so3(B @ c) @ xr[v.cfg]
                om = B @ w
                x[v.cfg] = q
                x[v.vel] = om - (om @ q) * q
            elif v.manifold == "SO3":
                R = xr[v.cfg].reshape(3, 3) @ expm_so3(c)
                x[v.cfg] = R.reshape(-1)
                x[v.vel] = xr[v.vel] + w
        return x

    def rate(self, z, u):
        from geomech.simulation.model import solve_accelerations

        x = self.state(z)
        a = solve_accelerations(self.model, x, u, self.p)
        zc, _ = self.split(z)
        cfg_rates, vel_rates = [], []
        for v, c in zip(self.model.variables, zc):
            xr = self.x_ref
            if v.manifold in ("R", "R3"):
                cfg_rates.append(x[v.vel] - xr[v.vel])
                vel_rates.append(a[v.acc])
            elif v.manifold == "S1":
                cfg_rates.append(x[v.vel] - xr[v.vel])
                vel_rates.append(a[v.acc])
            elif v.manifold == "S2":
                B = self.bases[v.key]
                qdot = np.cross(x[v.vel], x[v.cfg])
                cfg_rates.append(B.T @ np.cross(xr[v.cfg], qdot))
                vel_rates.append(B.T @ a[v.acc])
            elif v.manifold == "SO3":
                Om_ref = xr[v.vel]
                cfg_rates.append(jr_inv(c) @ (x[v.vel] - expm_so3(-c) @ Om_ref))
                vel_rates.append(a[v.acc])
        return np.concatenate(cfg_rates + vel_rates)

    def fd(self, h):
        n, m = self.n, len(self.u_ref)
        A = np.zeros((n, n))
        B = np.zeros((n, m))
        z0 = np.zeros(n)
        for k in range(n):
            dz = np.zeros(n)
            dz[k] = h
            A[:, k] = (self.rate(z0 + dz, self.u_ref) - self.rate(z0 - dz, self.u_ref)) / (2 * h)
        for k in range(m):
            du = np.zeros(m)
            du[k] = h
            B[:, k] = (self.rate(z0, self.u_ref + du) - self.rate(z0, self.u_ref - du)) / (2 * h)
        return A, B


def relerr(S, F):
    scale = np.max(np.abs(F)) if F.size else 0.0
    d = np.max(np.abs(S - F)) if F.size else 0.0
    return float(d / scale) if scale > 0 else float(d)


def reduced_compare(b, x_ref, u_ref, p, a_ref=None):
    from geomech.simulation import reduced_linearization
    from geomech.simulation.model import model_of

    lin = b["mods"]["numpy"]["lin"]
    model = model_of(b["mods"]["numpy"]["plant"])
    red = reduced_linearization(lin, x_ref, u_ref, p, a=a_ref)
    R = Reduced(model, x_ref, u_ref, p, red.bases)
    assert R.n == red.A.shape[0], (R.n, red.A.shape)
    out = {}
    for h in H_ALL:
        Afd, Bfd = R.fd(h)
        out[h] = (relerr(red.A, Afd), relerr(red.B, Bfd))
    t_sym = per_call(lambda: reduced_linearization(lin, x_ref, u_ref, p, a=a_ref), min_time=0.1)
    t_fd = per_call(lambda: R.fd(H_MAIN), min_time=0.1, max_reps=200)
    return out, t_sym, t_fd, red


# ---------------------------------------------------------------------------
# Part B2: variation of the residual along admissible curves
# ---------------------------------------------------------------------------


def residual_variation(b, x, a, u, p, h=H_MAIN):
    """``(rel. error, n columns)`` of the dynamic rows of ``−M δv̇ + A δx + B δu`` against
    central differences of the residual ``E`` along admissible perturbation curves."""
    from geomech.simulation.model import model_of

    res = b["mods"]["numpy"]["residual"]
    linm = b["mods"]["numpy"]["lin"]
    model = model_of(b["mods"]["numpy"]["plant"])
    L = linm.LINEARIZATION
    nv = len(model.variables)
    Ml = linm.M_lin(x, a, u, p)
    Al = linm.A_lin(x, a, u, p)
    Bl = linm.B_lin(x, a, u, p)
    st = L["states"]
    dyn = slice(L["rows"][nv]["slice"][0], L["rows"][-1]["slice"][1])
    kin = slice(0, L["rows"][nv - 1]["slice"][1])
    n_pert = st[-1]["slice"][1]

    def curve(eps, which, var, vec):
        """State, accelerations, inputs at ε along one perturbation, and (δx, δa, δu)."""
        xs, as_, us = x.copy(), a.copy(), u.copy()
        dx = np.zeros(n_pert)
        da = np.zeros(model.n_accel)
        du = np.zeros(len(u))
        if which == "u":
            us = u + eps * vec
            return xs, as_, us, dx, da, vec
        k = model.variables.index(var)
        cs = slice(*st[k]["slice"])  # configuration perturbation columns
        vs = slice(*st[nv + k]["slice"])  # velocity perturbation columns
        if var.manifold in ("R", "R3", "S1") and which != "cfg":
            pass
        if var.manifold in ("R", "R3"):
            if which == "cfg":
                xs[var.cfg] += eps * vec
                dx[cs] = vec
            elif which == "vel":
                xs[var.vel] += eps * vec
                dx[vs] = vec
            else:
                as_[var.acc] += eps * vec
                da[var.acc] = vec
        elif var.manifold == "S1":
            if which == "cfg":
                e = model.axis(var, p)
                xs[var.cfg] = rot_axis(e, eps * vec[0]) @ x[var.cfg]
                dx[cs] = vec
            elif which == "vel":
                xs[var.vel] += eps * vec
                dx[vs] = vec
            else:
                as_[var.acc] += eps * vec
                da[var.acc] = vec
        elif var.manifold == "S2":
            q, om, omd = x[var.cfg], x[var.vel], a[var.acc]
            if which == "cfg":
                E = expm_so3(eps * vec)
                xs[var.cfg] = E @ q
                xs[var.vel] = E @ om
                as_[var.acc] = E @ omd
                dx[cs] = vec
                dx[vs] = np.cross(vec, om)
                da[var.acc] = np.cross(vec, omd)
            elif which == "vel":
                xs[var.vel] = om + eps * vec
                dx[vs] = vec
            else:
                as_[var.acc] = omd + eps * vec
                da[var.acc] = vec
        elif var.manifold == "SO3":
            if which == "cfg":
                R = x[var.cfg].reshape(3, 3)
                xs[var.cfg] = (R @ expm_so3(eps * vec)).reshape(-1)
                dx[cs] = vec
            elif which == "vel":
                xs[var.vel] += eps * vec
                dx[vs] = vec
            else:
                as_[var.acc] += eps * vec
                da[var.acc] = vec
        return xs, as_, us, dx, da, du

    dirs = []
    for var in model.variables:
        if var.manifold == "S2":
            from geomech.simulation import tangent_basis

            Bq = tangent_basis(x[var.cfg])
            basis = [Bq[:, 0], Bq[:, 1]]
        elif var.manifold in ("R", "S1"):
            basis = [np.array([1.0])]
        else:
            basis = list(np.eye(3))
        for which in ("cfg", "vel", "acc"):
            for vec in basis:
                dirs.append((which, var, vec))
    for j in range(len(u)):
        e = np.zeros(len(u))
        e[j] = 1.0
        dirs.append(("u", None, e))

    Jfd, Jsym = [], []
    for which, var, vec in dirs:
        xp, ap, up, dx, da, du = curve(h, which, var, vec)
        xm, am, um, *_ = curve(-h, which, var, vec)
        fd = (res.residual(xp, ap, up, p) - res.residual(xm, am, um, p)) / (2 * h)
        # d/dt of the configuration perturbations from the kinematic rows (M = I there)
        dcfg = Al[kin] @ dx
        ddot = np.concatenate([dcfg, da])
        assert ddot.shape[0] == Ml.shape[1], (ddot.shape, Ml.shape)
        pred = -Ml[dyn] @ ddot + Al[dyn] @ dx + Bl[dyn] @ du
        Jfd.append(fd)
        Jsym.append(pred)
    Jfd, Jsym = np.array(Jfd).T, np.array(Jsym).T
    return relerr(Jsym, Jfd), Jfd.shape[1]


OFFEQ = [
    # (system, input as a function of p, reduced check (no S²))
    ("heavy_top", lambda p, n: np.zeros(n), True),
    ("free_rigid_body", lambda p, n: np.array([0.3, -0.2, 0.1]), True),
    ("double_rigid_pendulum", lambda p, n: np.zeros(n), True),
    ("quadrotor", lambda p, n: None, True),
    ("spherical_pendulum", lambda p, n: np.zeros(n), False),
    ("double_spherical_pendulum", lambda p, n: np.zeros(n), False),
    ("quadrotor_suspended_load", lambda p, n: None, False),
]


def hover_input(model, plant, x, p):
    """For the quadrotor systems: thrust (m_total g) and a small moment."""
    n = model.n_inputs
    u = np.zeros(n)
    mass = sum(float(v) for k, v in p.items() if k.startswith("m"))
    u[0] = mass * p["g"]
    u[1:4] = [0.01, -0.02, 0.005]
    return u


def main():
    from geomech.simulation import simulate
    from geomech.simulation.model import model_of, solve_accelerations

    sys.path.insert(0, str(EXAMPLES_DIR))
    import control_helper  # noqa: F401
    import run as examples

    mach = machine()
    seen, rows, recs = set(), [], []
    for ex in examples.EXAMPLES:
        if ex.system in seen or ex.system in ROBOTS:
            continue
        seen.add(ex.system)
        tm = {}
        b = build(ex.system, ex.kwargs, timings=tm)
        s, layout = b["sys"], b["layout"]
        p = dict(s.params)
        plant = b["mods"]["numpy"]["plant"]
        x_eq = layout.pack(**ex.equilibrium(s, layout))
        u_eq, res = control_helper.equilibrium_input(plant, x_eq, p)
        model = model_of(plant)
        a_eq = solve_accelerations(model, x_eq, u_eq, p)
        errs, t_sym, t_fd, red = reduced_compare(b, x_eq, u_eq, p)
        eA, eB = errs[H_MAIN]
        once = tm["linearize"] + tm["codegen_lin_numpy"]
        rec = dict(
            example=ex.name,
            system=ex.system,
            kwargs=ex.kwargs,
            n_reduced=int(red.A.shape[0]),
            n_inputs=int(red.B.shape[1]),
            eq_residual=res,
            max_abs_accel_at_eq=float(np.max(np.abs(a_eq))),
            err={str(h): v for h, v in errs.items()},
            errA=eA,
            errB=eB,
            t_linearize=tm["linearize"],
            t_codegen_lin=tm["codegen_lin_numpy"],
            t_sym_eval=t_sym,
            t_fd_eval=t_fd,
        )
        recs.append(rec)
        print(
            f"{ex.system:36s} n={rec['n_reduced']:3d} m={rec['n_inputs']:2d}  A {eA:.1e}  B {eB:.1e}"
            f"  | h=1e-4: {errs[1e-4][0]:.1e}/{errs[1e-4][1]:.1e}, 1e-5: {errs[1e-5][0]:.1e}/{errs[1e-5][1]:.1e}"
            f"  | once {once:.3f} s, eval {t_sym * 1e3:.3f} ms vs FD {t_fd * 1e3:.2f} ms"
            f"  |a_eq| {rec['max_abs_accel_at_eq']:.1e}",
            flush=True,
        )
        rows.append(
            f"{tex_name(ex.system)} & {rec['n_reduced']} & {rec['n_inputs']} & {sci(eA)} & {sci(eB)}"
            f" & {secs(once)} & {secs(t_sym)} & {secs(t_fd)} \\\\"
        )

    # Part B
    off, off_rows = [], []
    for name, ufun, reduced_ok in OFFEQ:
        b = build(name)
        s, p = b["sys"], dict(b["sys"].params)
        plant = b["mods"]["numpy"]["plant"]
        model = model_of(plant)
        u = ufun(p, model.n_inputs)
        if u is None:
            u = hover_input(model, plant, s.x0, p)
        traj = simulate(plant, s.x0, 1.0, p, u=u, dt=1e-3)
        for t_pick in (0.3, 0.6, 0.9):
            k = int(np.argmin(np.abs(traj.t - t_pick)))
            x = traj.state[k]
            a = solve_accelerations(model, x, u, p)
            vel_norm = float(np.linalg.norm(np.concatenate([x[v.vel] for v in model.variables])))
            rv, ncols = residual_variation(b, x, a, u, p)
            rec = dict(system=name, t=float(traj.t[k]), vel_norm=vel_norm, residual_var=rv, ncols=ncols)
            if reduced_ok:
                errs, t_sym, t_fd, red = reduced_compare(b, x, u, p, a_ref=a)
                rec.update(errA=errs[H_MAIN][0], errB=errs[H_MAIN][1], err={str(h): v for h, v in errs.items()})
            off.append(rec)
            print(
                f"off-eq {name:28s} t={rec['t']:.2f} |v|={vel_norm:.2f}  residual-variation {rv:.1e} ({ncols} cols)"
                + (f"  reduced A {rec['errA']:.1e} B {rec['errB']:.1e}" if reduced_ok else ""),
                flush=True,
            )
            off_rows.append(
                f"{tex_name(name)} & {rec['t']:.1f} & {vel_norm:.2f} & "
                + (f"{sci(rec['errA'])} & {sci(rec['errB'])}" if reduced_ok else "-- & --")
                + f" & {sci(rv)} \\\\"
            )

    (HERE / "vbl_fd_rows.tex").write_text(
        "% written by sim/review/vbl_vs_fd.py; columns: system, reduced state size n, inputs m,\n"
        f"% max|A_sym-A_fd|/max|A_fd|, same for B (central differences, h = {H_MAIN:g}),\n"
        "% linearize + code generation (once), one reduced_linearization evaluation,\n"
        "% one finite-difference Jacobian\n" + "\n".join(rows) + "\n"
    )
    (HERE / "vbl_fd_offeq_rows.tex").write_text(
        "% written by sim/review/vbl_vs_fd.py; columns: system, time on the trajectory (s),\n"
        "% norm of the stacked velocities, reduced A and B rel. errors (systems without S^2),\n"
        "% rel. error of the residual variation -M dv' + A dx + B du against central differences\n"
        + "\n".join(off_rows)
        + "\n"
    )
    macros = {
        "vfdNSystems": str(len(recs)),
        "vfdStep": sci(H_MAIN, 0),
        "vfdMaxA": sci(max(r["errA"] for r in recs)),
        "vfdMaxB": sci(max(r["errB"] for r in recs)),
        "vfdOffMaxReduced": sci(max(r["errA"] for r in off if "errA" in r)),
        "vfdOffMaxReducedB": sci(max(r["errB"] for r in off if "errB" in r)),
        "vfdOffMaxResidual": sci(max(r["residual_var"] for r in off)),
        "vfdMedianSymEval": secs(float(np.median([r["t_sym_eval"] for r in recs]))),
        "vfdMedianFdEval": secs(float(np.median([r["t_fd_eval"] for r in recs]))),
        "vfdMedianOnce": secs(float(np.median([r["t_linearize"] + r["t_codegen_lin"] for r in recs]))),
        "vfdMaxOnce": secs(max(r["t_linearize"] + r["t_codegen_lin"] for r in recs)),
    }
    write_macros(HERE / "vbl_fd_macros.tex", "vbl_vs_fd.py", macros, [machine_line(mach)])
    (HERE / "vbl_fd.json").write_text(
        json.dumps({"machine": mach, "equilibria": recs, "off_equilibrium": off}, indent=1, default=str) + "\n"
    )
    lines = [f"Machine: {machine_line(mach)}", f"main step h = {H_MAIN:g}", ""]
    for r in recs:
        lines.append(
            f"{r['system']:36s} ({r['example']}) n={r['n_reduced']} m={r['n_inputs']} "
            + " ".join(f"h={h}: A {v[0]:.1e} B {v[1]:.1e};" for h, v in r["err"].items())
            + f" linearize {r['t_linearize']:.3f} s codegen {r['t_codegen_lin']:.3f} s"
            f" eval {r['t_sym_eval'] * 1e3:.3f} ms FD {r['t_fd_eval'] * 1e3:.3f} ms"
            f" eq-residual {r['eq_residual']:.1e} max|a_eq| {r['max_abs_accel_at_eq']:.1e}"
        )
    lines.append("")
    for r in off:
        lines.append(
            f"off-eq {r['system']:28s} t={r['t']:.2f} |v|={r['vel_norm']:.2f} residual-variation {r['residual_var']:.1e}"
            + (" " + " ".join(f"h={h}: A {v[0]:.1e} B {v[1]:.1e};" for h, v in r["err"].items()) if "err" in r else "")
        )
    lines.append("")
    lines.append("macros: " + ", ".join(f"{k}={v}" for k, v in macros.items()))
    (HERE / "vbl_fd.txt").write_text("\n".join(lines) + "\n")
    print(lines[-1])


if __name__ == "__main__":
    main()
