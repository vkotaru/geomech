"""Experiment 4: the cost of ``instantiate`` for the symbolic-n models.

    python sim/review/instantiate_cost.py            # n = 3, 10, 30
    python sim/review/instantiate_cost.py 3 10       # other sizes

For each of the five models of ``geomech.indexed.systems``:

- the symbolic derivation once for every n (``model.eom()``, i.e.
  ``compute_indexed_eom``), median of 3;
- for each n: ``eom.instantiate(n)`` (median of 3); producing code from it
  (``to_standard_form`` of the instantiated equations plus ``module_source`` of the
  NumPy standard-form module, median of 3); and, for comparison, the ordinary
  ``compute_eom`` of the Lagrangian unrolled at that n (``model.unroll(n)``). An unrolled
  derivation runs in a child process with a cap of ``CAP`` seconds per run; it is
  repeated 3 times only when one run takes under 20 s, and a size is not attempted once a
  smaller size of the same model hit the cap;
- a numerical check of the instantiated equations against the unrolled Lagrangian
  (``check_eom``, as the paper's appendix does for n ≤ 6), at each n where it finishes
  within the cap.

Writes ``instantiate_rows.tex``, ``instantiate_macros.tex``, ``instantiate.json`` and
``instantiate.txt``.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import machine, machine_line, secs, timed, write_macros  # noqa: E402

CAP = 300.0
MODELS = [
    "spherical_chain",
    "rigid_chain",
    "quadrotor_flexible_cable",
    "multi_quadrotor_point_mass",
    "multi_quadrotor_rigid_load",
]
TITLES = {
    "spherical_chain": "Spherical chain",
    "rigid_chain": "Rigid chain",
    "quadrotor_flexible_cable": "Quadrotor, flexible cable",
    "multi_quadrotor_point_mass": "$n$ quadrotors, point mass",
    "multi_quadrotor_rigid_load": "$n$ quadrotors, rigid body",
}


def _unrolled_child(name, n, q):
    import geomech.indexed.systems as I
    from geomech import compute_eom

    L, dW, X, _ = I.MODELS[name]().unroll(n)
    t = time.perf_counter()
    compute_eom(L, dW, X)
    q.put(time.perf_counter() - t)


def _check_child(name, n, q):
    import geomech.indexed.systems as I
    from geomech import check_eom

    model = I.MODELS[name]()
    eom = model.eom()
    L, dW, X, inputs = model.unroll(n)
    t = time.perf_counter()
    err = check_eom(L, dW, X, eom.instantiate(n), inputs=inputs)
    q.put((err, time.perf_counter() - t))


def in_child(target, args, cap=CAP):
    """Result of *target* in a child process, or None after *cap* seconds."""
    ctx = mp.get_context("fork")
    q = ctx.Queue()
    p = ctx.Process(target=target, args=(*args, q))
    p.start()
    p.join(cap)
    if p.is_alive():
        p.terminate()
        p.join()
        return None
    try:
        return q.get(timeout=5)
    except Exception:
        return None


def code_from(model, eom_n, n):
    from geomech import to_standard_form
    from geomech.codegen import StateLayout, collect_params, module_source

    L, dW, X, inputs = model.unroll(n)
    sf = to_standard_form(eom_n, X, inputs)
    layout = StateLayout(X, inputs=inputs, params=collect_params([L, dW], X, inputs))
    return module_source(sf, layout)


def main(argv):
    import geomech.indexed.systems as I

    sizes = [int(a) for a in argv] or [3, 10, 30]
    mach = machine()
    recs, rows = [], []
    for name in MODELS:
        model = I.MODELS[name]()
        eom, t_sym = timed(model.eom)
        print(f"{name}: symbolic derivation {t_sym:.3f} s", flush=True)
        capped = False
        for n in sizes:
            _, t_inst = timed(lambda: eom.instantiate(n))
            eom_n = eom.instantiate(n)
            src, t_code = timed(lambda: code_from(model, eom_n, n))
            un, un_runs = None, 0
            if not capped:
                first = in_child(_unrolled_child, (name, n))
                if first is None:
                    capped = True
                else:
                    ts = [first]
                    if first < 20:
                        for _ in range(2):
                            ts.append(in_child(_unrolled_child, (name, n)))
                    un, un_runs = statistics.median(ts), len(ts)
            chk = in_child(_check_child, (name, n))
            rec = dict(
                model=name,
                n=n,
                t_symbolic=t_sym,
                t_instantiate=t_inst,
                t_code=t_code,
                code_lines=src.count("\n"),
                t_unrolled=un,
                unrolled_runs=un_runs,
                unrolled_capped=un is None,
                check_eom=None if chk is None else chk[0],
                t_check=None if chk is None else chk[1],
            )
            recs.append(rec)
            print(
                f"  n={n:3d} instantiate {t_inst:.3f} s, code {t_code:.3f} s ({rec['code_lines']} lines),"
                f" unrolled compute_eom "
                + (f"{un:.2f} s (median of {un_runs})" if un is not None else f"> {CAP:.0f} s (capped)")
                + (f", check_eom {chk[0]:.1e}" if chk else ", check_eom not finished"),
                flush=True,
            )
            rows.append(
                f"{TITLES[name]} & {n} & {secs(t_sym)} & {secs(t_inst)} & {secs(t_code)} & "
                + (secs(un) if un is not None else f"$>{CAP:.0f}$\\,s")
                + " \\\\"
            )
    (HERE / "instantiate_rows.tex").write_text(
        "% written by sim/review/instantiate_cost.py; columns: model, n, symbolic derivation\n"
        "% (once for every n), instantiate(n), standard form + NumPy module source at n,\n"
        f"% unrolled compute_eom at n (child process, cap {CAP:.0f} s); medians of 3 unless noted\n"
        + "\n".join(rows)
        + "\n"
    )
    macros = {}
    for r in recs:
        base = "inst" + "".join(w.capitalize() for w in r["model"].split("_"))
        num = {3: "Three", 10: "Ten", 30: "Thirty"}.get(r["n"], "N" + "x" * r["n"])
        macros[f"{base}{num}Inst"] = secs(r["t_instantiate"])
        macros[f"{base}{num}Code"] = secs(r["t_code"])
        macros[f"{base}{num}Unrolled"] = secs(r["t_unrolled"]) if r["t_unrolled"] is not None else f"$>{CAP:.0f}$\\,s"
        macros[f"{base}Symbolic"] = secs(r["t_symbolic"])
    write_macros(HERE / "instantiate_macros.tex", "instantiate_cost.py", macros, [machine_line(mach)])
    (HERE / "instantiate.json").write_text(json.dumps({"machine": mach, "results": recs}, indent=1) + "\n")
    lines = [f"Machine: {machine_line(mach)}", f"cap per unrolled run: {CAP:.0f} s", ""]
    lines += [json.dumps(r) for r in recs]
    (HERE / "instantiate.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
