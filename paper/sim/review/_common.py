"""Shared helpers of the review scripts in ``sim/review/`` (not a script itself).

Building a library system's modules (NumPy and CasADi targets), random admissible states
on the manifold, the machine description written next to every result, and LaTeX
formatting.
"""

from __future__ import annotations

import platform
import re
import statistics
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def machine() -> dict:
    """CPU model, core count and the versions of Python and the numeric packages."""
    cpu = "unknown"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    import os

    import numpy
    import scipy
    import sympy

    out = {
        "cpu": cpu,
        "cores": os.cpu_count(),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "sympy": sympy.__version__,
    }
    try:
        import casadi

        out["casadi"] = casadi.__version__
    except ImportError:
        out["casadi"] = "not installed"
    try:
        out["loadavg"] = os.getloadavg()[0]
    except OSError:
        pass
    return out


def machine_line(m: dict | None = None) -> str:
    m = m or machine()
    s = (
        f"{m['cpu']}, {m['cores']} logical cores; Python {m['python']}, NumPy {m['numpy']},"
        f" SciPy {m['scipy']}, SymPy {m['sympy']}, CasADi {m['casadi']}"
    )
    if "loadavg" in m:
        s += f"; 1-min load average at start {m['loadavg']:.1f} (shared machine)"
    return s


def timed(f, runs=3):
    """``(result of the last run, median wall time)`` over *runs* calls of *f*."""
    out, ts = None, []
    for _ in range(runs):
        t = time.perf_counter()
        out = f()
        ts.append(time.perf_counter() - t)
    return out, statistics.median(ts)


def per_call(f, min_time=0.2, max_reps=20000):
    """Median time per call of *f* (seconds), from 5 batches of repeated calls."""
    f()
    t = time.perf_counter()
    f()
    one = max(time.perf_counter() - t, 1e-7)
    reps = int(min(max_reps, max(1, min_time / one / 5)))
    batches = []
    for _ in range(5):
        t = time.perf_counter()
        for _ in range(reps):
            f()
        batches.append((time.perf_counter() - t) / reps)
    return statistics.median(batches)


# ---------------------------------------------------------------------------
# random admissible states
# ---------------------------------------------------------------------------


def expm_so3(w):
    from geomech.numeric import expm_so3 as _e

    return _e(np.asarray(w, float))


def log_so3(R):
    from geomech.numeric import log_so3 as _l

    return np.asarray(_l(np.asarray(R, float)), float).reshape(3)


def hat(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0.0]])


def random_state(model, p, rng, vel_scale=1.0, cfg_scale=1.0):
    """A random state on the manifold of a generated module's ``Model``: unit ``q`` (on
    the circle of an S¹ point), orthonormal ``R``, ``ω ⊥ q``."""
    x = np.zeros(model.n_state)
    for v in model.variables:
        if v.manifold in ("R", "R3"):
            x[v.cfg] = cfg_scale * rng.standard_normal(v.cfg.stop - v.cfg.start)
            x[v.vel] = vel_scale * rng.standard_normal(v.vel.stop - v.vel.start)
        elif v.manifold == "S2":
            q = rng.standard_normal(3)
            q /= np.linalg.norm(q)
            w = rng.standard_normal(3)
            x[v.cfg] = q
            x[v.vel] = vel_scale * (w - (w @ q) * q)
        elif v.manifold == "S1":
            e = model.axis(v, p)
            r = rng.standard_normal(3)
            r -= (r @ e) * e
            x[v.cfg] = r / np.linalg.norm(r)
            x[v.vel] = vel_scale * rng.standard_normal(1)
        elif v.manifold == "SO3":
            x[v.cfg] = expm_so3(rng.standard_normal(3) * 2.0).reshape(-1)
            x[v.vel] = vel_scale * rng.standard_normal(3)
        else:  # pragma: no cover
            raise ValueError(v.manifold)
    return x


def random_accel(model, x, rng):
    """Random accelerations with ``q · ω̇ = 0`` on every S² point."""
    a = rng.standard_normal(model.n_accel)
    for v in model.s2:
        q = x[v.cfg]
        a[v.acc] -= (a[v.acc] @ q) * q
    return a


# ---------------------------------------------------------------------------
# building modules
# ---------------------------------------------------------------------------


def build(name, kwargs=None, *, targets=("numpy",), linearization=True, timings=None):
    """Derive a library system and generate its modules.

    Returns ``dict(sys, eom, sf, lin, layout, mods)`` with ``mods[target]`` a dict of
    ``plant`` (standard form with energy), ``lin`` (linearization) and ``residual``
    (``compute_eom`` equations). *timings*, a dict, receives the wall time of each step.
    """
    from geomech import linearize, to_standard_form
    from geomech.codegen import load_module, module_source
    from geomech.systems import get

    timings = {} if timings is None else timings
    s = get(name, **(kwargs or {}))
    t = time.perf_counter()
    eom = s.derive()
    timings["derive"] = time.perf_counter() - t
    inputs = list(s.inputs)
    t = time.perf_counter()
    sf = to_standard_form(eom, s.variables, inputs)
    timings["standard_form"] = time.perf_counter() - t
    lin = None
    if linearization:
        t = time.perf_counter()
        lin = linearize(eom, s.variables, inputs)
        timings["linearize"] = time.perf_counter() - t
    layout = s.layout()
    mods = {}
    tag = re.sub(r"\W", "_", name + "_" + "_".join(f"{k}{v}" for k, v in (kwargs or {}).items()))
    for target in targets:
        m = {}
        t = time.perf_counter()
        m["plant"] = load_module(
            module_source(sf, layout, target=target, lagrangian=s.L), f"plant_{target}_{tag}"
        )
        timings[f"codegen_plant_{target}"] = time.perf_counter() - t
        t = time.perf_counter()
        m["residual"] = load_module(module_source(eom, layout, target=target), f"res_{target}_{tag}")
        timings[f"codegen_residual_{target}"] = time.perf_counter() - t
        if lin is not None:
            t = time.perf_counter()
            m["lin"] = load_module(module_source(lin, layout, target=target), f"lin_{target}_{tag}")
            timings[f"codegen_lin_{target}"] = time.perf_counter() - t
        mods[target] = m
    return dict(sys=s, eom=eom, sf=sf, lin=lin, layout=layout, mods=mods)


# ---------------------------------------------------------------------------
# LaTeX
# ---------------------------------------------------------------------------


def sci(x, digits=1):
    """``$1.2 \\times 10^{-9}$``; ``$0$`` for zero."""
    if x == 0:
        return "$0$"
    if not np.isfinite(x):
        return "--"
    m, e = f"{x:.{digits}e}".split("e")
    return f"${m} \\times 10^{{{int(e)}}}$"


def secs(t):
    """A time in s, ms or µs, as LaTeX text."""
    if t >= 1:
        return f"{t:.2f}\\,s" if t < 100 else f"{t:.0f}\\,s"
    if t >= 1e-3:
        return f"{t * 1e3:.3g}\\,ms"
    return f"{t * 1e6:.3g}\\,\\textmu s"


def tex_name(name: str) -> str:
    return "\\texttt{" + name.replace("_", "\\_") + "}"


def macro_name(*parts) -> str:
    """A LaTeX control-sequence name from parts (letters only)."""
    digits = "Zero One Two Three Four Five Six Seven Eight Nine".split()
    out = ""
    for p in parts:
        for ch in str(p):
            if ch.isalpha():
                out += ch
            elif ch.isdigit():
                out += digits[int(ch)]
    return out


def write_macros(path: Path, script: str, macros: dict, header_lines=()):
    """Write ``\\newcommand``\\s (names must be letters only)."""
    lines = [f"% written by sim/review/{script}; do not edit"]
    lines += [f"% {h}" for h in header_lines]
    for k, v in macros.items():
        assert re.fullmatch(r"[A-Za-z]+", k), k
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    path.write_text("\n".join(lines) + "\n")
