"""Largest scaling of each LQR example's start that still converges.

    python start_scaling.py <geomech>/examples/control [--workers 6] [--only name ...]

For each converging LQR example of the control table (the stabilizable ones
and the three spacecraft), the start x0 of the example is moved along the ray from the
equilibrium through x0, scaled by a factor s:

- an R or R³ coordinate as x_eq + s (x0 − x_eq);
- an S¹ or S² point along the great circle from q_eq through q0, by s times its angle;
- an SO(3) point as R_eq exp(s log(R_eqᵀ R0));
- every velocity as s v0 (the velocities are zero at the equilibrium), an S² velocity
  projected on the tangent plane of the scaled point.

s = 1 is the start of the paper. The closed loop of the example (same gain, same RKMK4 step)
is simulated for twice the example's horizon, and a start converges by the criterion of
the paper (ε ≤ 2 % over the last 10 % of the run). The factor is doubled from 1 until a
start fails, then bisected 6 times between the last converging and the first failing
factor. The factor is capped where the largest S¹, S² or SO(3) angle reaches 180°
(beyond it the scaled point is no longer on the same geodesic ray) and at 64.
Convergence need not be monotone in s; the result is the first failure found along the
ray, not a region of attraction.

Writes start_scaling.json, start_scaling.txt and start_scaling_macros.tex next to this
script.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import machine

#: the examples of Fig. 5 are all but these two (the cart with a spherical pendulum is not stabilizable)
SKIP = {
    "cart_spherical_pendulum_inverted_in_plane",
    "cart_spherical_pendulum_out_of_plane",
}
CAP = 64.0
BISECT = 6
HORIZON_FACTOR = 2.0

_RUN = None


def _load(control_dir: str):
    global _RUN
    if _RUN is None:
        sys.path.insert(0, control_dir)
        import run as run_mod  # examples/control/run.py

        _RUN = run_mod
    return _RUN


def _so3_log(R):
    from geomech.numeric import log_so3

    return np.asarray(log_so3(R), float)


def _so3_exp(w):
    from geomech.numeric import expm_so3

    return np.asarray(expm_so3(w), float)


def _rotate_about(q, axis, angle):
    return _so3_exp(axis * angle) @ q


def scaled_start(layout, x_eq, x0, s):
    """The start scaled by *s* along the ray from *x_eq* through *x0* (module docstring)."""
    eq, st = layout.unpack(x_eq), layout.unpack(x0)
    out = {}
    for c in layout.configuration:
        a, b = np.asarray(eq[c.name], float), np.asarray(st[c.name], float)
        if c.manifold in ("R", "R3"):
            out[c.name] = a + s * (b - a)
        elif c.manifold in ("S1", "S2"):
            ax = np.cross(a, b)
            n = np.linalg.norm(ax)
            th = np.arctan2(n, float(a @ b))
            out[c.name] = a.copy() if n < 1e-15 else _rotate_about(a, ax / n, s * th)
        elif c.manifold == "SO3":
            out[c.name] = a @ _so3_exp(s * _so3_log(a.T @ b))
        else:
            raise ValueError(c.manifold)
    for c, v in zip(layout.configuration, layout.velocity, strict=True):
        w = s * np.asarray(st[v.name], float)
        if c.manifold == "S2":
            q = out[c.name]
            w = w - (w @ q) * q
        out[v.name] = w
    return layout.pack(**out)


def max_angle(layout, x_eq, x0):
    """The largest S¹, S² or SO(3) angle (rad) between *x_eq* and *x0*."""
    eq, st = layout.unpack(x_eq), layout.unpack(x0)
    best = 0.0
    for c in layout.configuration:
        a, b = np.asarray(eq[c.name], float), np.asarray(st[c.name], float)
        if c.manifold in ("S1", "S2"):
            best = max(best, float(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)))
        elif c.manifold == "SO3":
            best = max(best, float(np.linalg.norm(_so3_log(a.T @ b))))
    return best


def study(args):
    name, control_dir = args
    run_mod = _load(control_dir)
    helper = sys.modules["control_helper"]
    ex = next(e for e in run_mod.EXAMPLES if e.name == name)
    sys_, layout, *_ = helper.build(ex.system, ex.kwargs)
    x_eq = layout.pack(**ex.equilibrium(sys_, layout))
    x0 = ex.perturbation(sys_, layout, x_eq)
    theta = max_angle(layout, x_eq, x0)
    cap = min(CAP, np.pi / theta) if theta > 0 else CAP
    horizon = HORIZON_FACTOR * ex.horizon
    trials = []
    t_start = time.perf_counter()

    def converges(s):
        start = scaled_start(layout, x_eq, x0, s)
        e = dataclasses.replace(ex, perturbation=lambda *_a, _x=start: _x)
        m = helper.run(e, horizon=horizon, save=False)
        ok = bool(m.get("converged"))
        trials.append(
            {
                "s": s,
                "converged": ok,
                "failure": m.get("failure"),
                "settling_time": m.get("settling_time"),
                "initial_error": m.get("initial_error"),
            }
        )
        print(f"{name}: s = {s:.4g} {'ok' if ok else 'FAIL'}", flush=True)
        return ok

    lo, hi = 0.0, None
    s = 1.0
    while True:
        s = min(s, cap)
        if converges(s):
            lo = s
            if s >= cap:
                break
            s *= 2
        else:
            hi = s
            break
    if hi is not None and lo > 0:
        for _ in range(BISECT):
            mid = 0.5 * (lo + hi)
            if converges(mid):
                lo = mid
            else:
                hi = mid
    best = next((t for t in trials if t["s"] == lo), None)
    return {
        "name": name,
        "nominal_max_angle_rad": theta,
        "cap": cap,
        "capped": hi is None,
        "s_converged": lo,
        "s_failed": hi,
        "max_angle_at_s_rad": theta * lo,
        "initial_error_at_s": best["initial_error"] if best else None,
        "horizon": horizon,
        "trials": trials,
        "seconds": time.perf_counter() - t_start,
    }


def fmt_s(r):
    if r["s_converged"] == 0:
        return "$< 1$"
    v = f"{np.floor(10 * r['s_converged'] + 1e-9) / 10:.1f}"  # rounded down
    return f"$\\geq {v}$" if r["capped"] else f"${v}$"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("control_dir")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--only", nargs="*")
    ap.add_argument(
        "--from-json",
        action="store_true",
        help="rewrite the outputs from start_scaling.json",
    )
    a = ap.parse_args(argv)
    if a.from_json:
        write(json.loads((HERE / "start_scaling.json").read_text()))
        return
    control_dir = str(Path(a.control_dir).resolve())
    run_mod = _load(control_dir)
    names = [e.name for e in run_mod.EXAMPLES if e.name not in SKIP]
    if a.only:
        names = [n for n in names if n in a.only]
    with ProcessPoolExecutor(a.workers) as pool:
        results = list(pool.map(study, [(n, control_dir) for n in names]))
    stored = HERE / "start_scaling.json"
    if a.only and stored.exists():  # rerun some examples, keep the stored others
        fresh = {r["name"]: r for r in results}
        order = [e.name for e in run_mod.EXAMPLES if e.name not in SKIP]
        old = {r["name"]: r for r in json.loads(stored.read_text())["results"]}
        old.update(fresh)
        results = [old[n] for n in order if n in old]
    out = {
        "machine": machine(),
        "cap": CAP,
        "bisections": BISECT,
        "horizon_factor": HORIZON_FACTOR,
        "results": results,
    }
    (HERE / "start_scaling.json").write_text(json.dumps(out, indent=1) + "\n")
    write(out)


def write(out):
    results = out["results"]
    lines = []
    for r in results:
        lines.append(
            f"{r['name']:45s} s* {fmt_s(r):>12s}  fail {r['s_failed']}  "
            f"angle {np.degrees(r['max_angle_at_s_rad']):7.1f} deg  ({r['seconds']:.0f} s)"
        )
    (HERE / "start_scaling.txt").write_text("\n".join(lines) + "\n")
    macros = ["% written by sim/review/start_scaling.py"]
    for r in results:
        macros.append(
            f"\\expandafter\\def\\csname ss@{r['name']}\\endcsname{{{fmt_s(r)}}}"
        )
    macros.append("\\newcommand{\\startscale}[1]{\\csname ss@#1\\endcsname}")
    capped = sum(r["capped"] for r in results)
    failed = [r for r in results if not r["capped"]]
    macros.append(f"\\newcommand{{\\ssNCapped}}{{{capped}}}")
    macros.append(f"\\newcommand{{\\ssNFailed}}{{{len(failed)}}}")
    if failed:
        smin = min(r["s_converged"] for r in failed)
        macros.append(
            f"\\newcommand{{\\ssMin}}{{{np.floor(10 * smin + 1e-9) / 10:.1f}}}"
        )
    (HERE / "start_scaling_macros.tex").write_text("\n".join(macros) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
