"""Experiment 1: the CasADi target against the NumPy target, on every library system.

    python sim/review/codegen_agreement.py              # every library system
    python sim/review/codegen_agreement.py quadrotor    # some systems

For each system of ``geomech.systems`` (default builder arguments): derive the equations,
``to_standard_form`` and ``linearize``; generate the standard-form module (``mass``,
``bias``, ``input_matrix``, ``kinematics``, ``energy``), the ``compute_eom`` residual
module and the linearization module (``M_lin``, ``A_lin``, ``B_lin``) for both targets,
``"numpy"`` and ``"casadi"``. Then at 20 random admissible points (unit q, q on the circle
of an S¹ point, orthonormal R, ω ⊥ q, random velocities, inputs and accelerations with
q·ω̇ = 0), compare

- blocks: every function of the three modules, CasADi (``DM`` converted to NumPy) against
  NumPy, as max |casadi − numpy| / max |numpy| per function, maximum over the samples;
- accelerations: the dynamics function of the simulator. On the NumPy side
  ``geomech.simulation.model.solve_accelerations`` (the S² tangent-plane solve used by
  ``simulate``); on the CasADi side a ``casadi.Function`` of symbolic (MX) state and input
  built by calling the generated CasADi module on MX symbols and doing the same
  S²-projected solve with ``casadi.solve`` (LAPACK QR). This is the function an optimal
  control transcription would call.

Timing (``TIMED`` systems): one call of the NumPy acceleration function against one call
of the compiled CasADi acceleration function (MX, and the SX expansion where it builds),
both from NumPy arrays in and out, median of 5 batches.

Writes ``codegen_agreement_rows.tex`` (one table row per system), ``codegen_macros.tex``
(overall maxima and timings), ``codegen_agreement.json`` and ``codegen_agreement.txt``.
A system whose generation or evaluation fails is recorded with the exception text.
"""

from __future__ import annotations

import json
import sys
import time
import traceback

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    HERE,
    build,
    machine,
    machine_line,
    per_call,
    random_accel,
    random_state,
    sci,
    secs,
    tex_name,
    write_macros,
)

N_SAMPLES = 20
SEED = 20261204
TIMED = ["spherical_pendulum", "quadrotor_suspended_load", "double_rigid_pendulum", "humanoid_floating"]


def casadi_acceleration_function(ca_mod, model, p, sym="MX"):
    """``casadi.Function('a', [x, u], [a])``: the S² tangent-plane solve of
    ``solve_accelerations`` (without its row equilibration) on the generated CasADi
    blocks."""
    import casadi as ca

    S = getattr(ca, sym)
    X = S.sym("x", model.n_state)
    U = S.sym("u", max(model.n_inputs, 1))
    A = ca_mod.mass(X, p)
    b = -ca_mod.bias(X, p)
    if model.n_inputs:
        b = b - ca.mtimes(ca_mod.input_matrix(X, p), U[: model.n_inputs])
    rows_A, rows_b = [], []
    n_a = model.n_accel
    for v in model.variables:
        Ar, br = A[v.acc.start : v.acc.stop, :], b[v.acc.start : v.acc.stop]
        if v.manifold == "S2":
            q = X[v.cfg.start : v.cfg.stop]
            qq = ca.mtimes(q, q.T)
            P = ca.DM.eye(3) - qq
            Ar = ca.mtimes(P, Ar)
            D = Ar[:, v.acc.start : v.acc.stop]
            s = ca.sqrt(ca.sumsqr(D) / 2.0)
            sel = np.zeros((3, n_a))
            sel[:, v.acc.start : v.acc.stop] = np.eye(3)
            Ar = Ar + s * ca.mtimes(qq, ca.DM(sel))
            br = ca.mtimes(P, br)
        rows_A.append(Ar)
        rows_b.append(br)
    AA, bb = ca.vertcat(*rows_A), ca.vertcat(*rows_b)
    a = ca.solve(AA, bb, "lapackqr") if sym == "MX" else ca.solve(AA, bb)
    return ca.Function("accelerations", [X, U], [a])


def rel(ca_val, np_val):
    c = np.asarray(ca_val, dtype=float).reshape(-1)
    n = np.asarray(np_val, dtype=float).reshape(-1)
    if c.shape != n.shape:
        raise ValueError(f"shape mismatch {c.shape} vs {n.shape}")
    scale = np.max(np.abs(n)) if n.size else 0.0
    d = np.max(np.abs(c - n)) if n.size else 0.0
    return float(d / scale) if scale > 0 else float(d)


def run_system(name):
    from geomech.simulation.model import model_of, solve_accelerations

    rec = {"name": name, "ok": False}
    tm = {}
    try:
        b = build(name, targets=("numpy", "casadi"), timings=tm)
    except Exception as exc:  # recorded, not hidden
        rec["failure"] = f"generation: {type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        return rec, None
    rec["timings"] = tm
    s = b["sys"]
    p = dict(s.params)
    npm, cam = b["mods"]["numpy"], b["mods"]["casadi"]
    model = model_of(npm["plant"])
    rec["n_state"], rec["n_accel"], rec["n_inputs"] = model.n_state, model.n_accel, model.n_inputs
    rng = np.random.default_rng(SEED)
    worst = {}
    stage = "build CasADi acceleration function"
    try:
        t = time.perf_counter()
        F = casadi_acceleration_function(cam["plant"], model, p, "MX")
        rec["casadi_function_build_s"] = time.perf_counter() - t
        n_u = model.n_inputs
        for _ in range(N_SAMPLES):
            x = random_state(model, p, rng)
            u = rng.standard_normal(n_u)
            a = random_accel(model, x, rng)
            uu = u if n_u else None
            checks = {
                "mass": lambda m: m["plant"].mass(x, p),
                "bias": lambda m: m["plant"].bias(x, p),
                "input_matrix": lambda m: m["plant"].input_matrix(x, p),
                "energy": lambda m: m["plant"].energy(x, p),
                "kinematics": (
                    (lambda m: m["plant"].kinematics(x, p))
                    if model.s1
                    else (lambda m: m["plant"].kinematics(x))
                ),
                "residual": lambda m: m["residual"].residual(x, a, uu, p),
                "M_lin": lambda m: m["lin"].M_lin(x, a, uu, p),
                "A_lin": lambda m: m["lin"].A_lin(x, a, uu, p),
                "B_lin": lambda m: m["lin"].B_lin(x, a, uu, p),
            }
            for key, f in checks.items():
                stage = f"evaluate {key}"
                worst[key] = max(worst.get(key, 0.0), rel(np.array(f(cam)), f(npm)))
            stage = "accelerations"
            a_np = solve_accelerations(model, x, u if n_u else np.zeros(0), p)
            a_ca = np.array(F(x, u if n_u else np.zeros(1))).reshape(-1)
            worst["accelerations"] = max(worst.get("accelerations", 0.0), rel(a_ca, a_np))
    except Exception as exc:
        rec["failure"] = f"{stage}: {type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["worst"] = worst
        return rec, None
    rec["worst"] = worst
    rec["blocks_max"] = max(v for k, v in worst.items() if k not in ("M_lin", "A_lin", "B_lin", "accelerations"))
    rec["lin_max"] = max(worst["M_lin"], worst["A_lin"], worst["B_lin"])
    rec["acc_max"] = worst["accelerations"]
    rec["ok"] = True
    return rec, (b, model, F, p)


def time_system(name, ctx):
    import casadi as ca
    from geomech.simulation.model import solve_accelerations

    b, model, F, p = ctx
    rng = np.random.default_rng(SEED + 1)
    x = random_state(model, p, rng)
    u = rng.standard_normal(model.n_inputs)
    uc = u if model.n_inputs else np.zeros(1)
    out = {
        "numpy_accel": per_call(lambda: solve_accelerations(model, x, u, p)),
        "casadi_mx_accel": per_call(lambda: np.array(F(x, uc))),
    }
    try:
        if model.n_accel > 12:
            raise RuntimeError(f"skipped: symbolic SX solve of a {model.n_accel}x{model.n_accel} system")
        t = time.perf_counter()
        Fsx = casadi_acceleration_function(b["mods"]["casadi"]["plant"], model, p, "SX")
        out["casadi_sx_build_s"] = time.perf_counter() - t
        out["casadi_sx_accel"] = per_call(lambda: np.array(Fsx(x, uc)))
        out["sx_vs_numpy"] = rel(np.array(Fsx(x, uc)), solve_accelerations(model, x, u, p))
    except Exception as exc:  # recorded
        out["casadi_sx_failure"] = f"{type(exc).__name__}: {exc}"
    # the generated blocks alone (what simulate calls per stage, besides the solve)
    plant_np = b["mods"]["numpy"]["plant"]
    out["numpy_blocks"] = per_call(
        lambda: (plant_np.mass(x, p), plant_np.bias(x, p), plant_np.input_matrix(x, p))
    )
    cam = b["mods"]["casadi"]["plant"]
    X = ca.SX.sym("x", model.n_state)
    blocks = ca.Function(
        "blocks", [X], [cam.mass(X, p), cam.bias(X, p), cam.input_matrix(X, p)]
    )
    out["casadi_sx_blocks"] = per_call(lambda: [np.array(v) for v in blocks(x)])
    # calling the generated CasADi module directly on numbers (interpreted DM arithmetic)
    out["casadi_module_on_DM_blocks"] = per_call(
        lambda: (cam.mass(x, p), cam.bias(x, p), cam.input_matrix(x, p)), min_time=0.1
    )
    return out


def main(argv):
    from geomech.systems import names

    mach = machine()
    todo = argv or names()
    results, timing = [], {}
    for name in todo:
        t0 = time.perf_counter()
        rec, ctx = run_system(name)
        rec["wall_s"] = time.perf_counter() - t0
        if rec["ok"]:
            print(
                f"{name:36s} blocks {rec['blocks_max']:.1e}  lin {rec['lin_max']:.1e}"
                f"  accel {rec['acc_max']:.1e}  ({rec['wall_s']:.1f} s)",
                flush=True,
            )
        else:
            print(f"{name:36s} FAILED: {rec['failure']}", flush=True)
        if ctx is not None and name in TIMED:
            timing[name] = time_system(name, ctx)
            print("   timing:", {k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in timing[name].items()}, flush=True)
        results.append(rec)

    ok = [r for r in results if r["ok"]]
    failed = [r for r in results if not r["ok"]]
    overall = {
        "blocks": max((r["blocks_max"] for r in ok), default=float("nan")),
        "lin": max((r["lin_max"] for r in ok), default=float("nan")),
        "acc": max((r["acc_max"] for r in ok), default=float("nan")),
    }
    rows = []
    for r in results:
        if r["ok"]:
            rows.append(
                f"{tex_name(r['name'])} & {r['n_state']} & {sci(r['blocks_max'])} & "
                f"{sci(r['lin_max'])} & {sci(r['acc_max'])} \\\\"
            )
        else:
            rows.append(f"{tex_name(r['name'])} & \\multicolumn{{4}}{{l}}{{failed: see codegen\\_agreement.txt}} \\\\")
    (HERE / "codegen_agreement_rows.tex").write_text(
        "% written by sim/review/codegen_agreement.py; columns: system, state size,\n"
        f"% max rel. diff CasADi vs NumPy over {N_SAMPLES} random admissible points of the\n"
        "% standard-form/residual/energy/kinematics blocks, of M_lin/A_lin/B_lin, and of the\n"
        "% accelerations (dynamics function)\n" + "\n".join(rows) + "\n"
    )
    macros = {
        "cgNSystems": str(len(results)),
        "cgNOk": str(len(ok)),
        "cgNFailed": str(len(failed)),
        "cgNSamples": str(N_SAMPLES),
        "cgMaxBlocks": sci(overall["blocks"]),
        "cgMaxLin": sci(overall["lin"]),
        "cgMaxAcc": sci(overall["acc"]),
    }
    short = {
        "spherical_pendulum": "SphPend",
        "quadrotor_suspended_load": "QuadLoad",
        "double_rigid_pendulum": "DblRigid",
        "humanoid_floating": "Humanoid",
    }
    for name, t in timing.items():
        k = short[name]
        macros[f"cgT{k}Numpy"] = secs(t["numpy_accel"])
        macros[f"cgT{k}CasadiMX"] = secs(t["casadi_mx_accel"])
        if "casadi_sx_accel" in t:
            macros[f"cgT{k}CasadiSX"] = secs(t["casadi_sx_accel"])
        macros[f"cgT{k}NumpyBlocks"] = secs(t["numpy_blocks"])
        macros[f"cgT{k}CasadiBlocks"] = secs(t["casadi_sx_blocks"])
    write_macros(
        HERE / "codegen_macros.tex", "codegen_agreement.py", macros, [machine_line(mach)]
    )
    (HERE / "codegen_agreement.json").write_text(
        json.dumps({"machine": mach, "results": results, "timing": timing, "overall": overall}, indent=1, default=str)
        + "\n"
    )
    lines = [f"Machine: {machine_line(mach)}", f"Samples per system: {N_SAMPLES}, seed {SEED}", ""]
    for r in results:
        if r["ok"]:
            w = r["worst"]
            lines.append(
                f"{r['name']:36s} " + " ".join(f"{k}={v:.1e}" for k, v in w.items())
            )
        else:
            lines.append(f"{r['name']:36s} FAILED {r['failure']}")
            lines.append(r.get("traceback", ""))
    lines.append("")
    lines.append(f"overall max: blocks {overall['blocks']:.2e}, linearization {overall['lin']:.2e}, accelerations {overall['acc']:.2e}")
    lines.append(f"systems ok {len(ok)} / {len(results)}; failed: {[r['name'] for r in failed]}")
    for name, t in timing.items():
        lines.append(f"timing {name}: " + ", ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in t.items()))
    (HERE / "codegen_agreement.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-2 - len(timing):]))


if __name__ == "__main__":
    main(sys.argv[1:])
