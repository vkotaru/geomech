# Scripts of the geomech paper

These scripts compute the numbers that the paper about geomech reports. Run them from the
repository root with geomech installed (`python -m pip install -e ".[dev]"`; SciPy is needed
for the control examples).

| Script | What it does |
|---|---|
| `sim/check_appendix.py` | Compares every equation displayed in the catalog appendix with the output of `compute_eom`, at default and random parameters; fails above 1e-12 relative error. |
| `sim/check_references.py` | Compares the quadrotor with Lee et al. (2010) and the flexible cable (n = 1, 3, 5) with Kotaru et al. (2018). |
| `sim/check_symmetry.py` | Checks that the standard-form mass matrix of every library system is symmetric along a short simulation. |
| `sim/catalog_numbers.py` | Derivation time and numerical check of every catalog entry (the verification table). Timings vary between runs and machines. |
| `sim/scaling_numbers.py` | Derivation time and output size against the number of bodies. |
| `sim/quadrotor_load_lqr.py` | The LQR listing of the quadrotor with a suspended load. |
| `sim/control/export.py` | Turns the stored results of `examples/control/run.py` into the control table, macros and plots. |
| `sim/review/codegen_agreement.py` | Compares the generated CasADi and NumPy code of every library system at random admissible states. |
| `sim/review/vbl_vs_fd.py` | Compares the symbolic variation-based linearization of every LQR example with central differences of the generated dynamics. |
| `sim/review/sympy_baseline.py` | Derives four entries with SymPy mechanics in angles and compares them with geomech, including near the singular angles. |
| `sim/review/instantiate_cost.py` | Cost of instantiating the models with a symbolic number of bodies, against the unrolled derivation. |
| `sim/review/robots_free_motion.py` | Energy and momentum of the three robots over an unforced simulation. |
| `sim/review/start_scaling.py` | Largest factor by which the start of each LQR example can be scaled and still converge. |
| `sim/review/ref_*.py` | Compare the aerial models with the equations printed in the papers that introduced them (Sreenath et al. 2013, Kotaru et al. 2017, Lee et al. 2013, Wu and Sreenath 2014 / Lee 2018, Kotaru and Sreenath 2020). |

```bash
python paper/sim/check_appendix.py
python paper/sim/review/codegen_agreement.py
python paper/sim/review/start_scaling.py examples/control
python examples/control/run.py --all
python paper/sim/control/export.py examples/control/results
```

The scripts write their tables, data and JSON files next to themselves; those outputs are not tracked.
`sim/review/_common.py` holds helpers shared by the scripts in that directory. Timings vary
between runs and machines.
