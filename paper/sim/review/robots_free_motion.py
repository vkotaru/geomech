"""Experiment 5: free motion of the three robots, beyond ``check_eom``.

    python sim/review/robots_free_motion.py

For ``humanoid_floating``, ``hand`` and ``six_joint_arm`` (library defaults): generate the
NumPy standard-form module with its energy, start from the system's ``x0`` plus a random
velocity perturbation (each velocity entry + N(0, 0.1²), the S² parts kept tangent; seed
fixed), set every input to zero and integrate 2 s with the library's RKMK4 integrator at
dt = 1e-3 s and dt = 2.5e-4 s. Reported:

- relative energy drift max_t |E(t) − E(0)| / |E(0)|, and the same divided by the
  initial kinetic energy T(0), T = E(x) − E(x with zero velocities) (E has an arbitrary
  potential reference). The JSON also has max_t T(t), which for the humanoid and the
  hand is dominated by the free fall of the whole body (nothing supports them) and so is
  not used to normalise;
- manifold constraint error: max_t max over points of | |q|² − 1 | (and |q·e| for an S¹
  point) and max_t ‖RᵀR − I‖_F, computed from the stored states, and the integrator's own
  ``Trajectory.max_drift()``;
- humanoid (gravity on, no external force with F = 0, internal joint moments only):
  total linear momentum P = ∂L/∂ẋ (generated from ``geomech.codegen.momenta``; x is the
  pelvis and every body position is x plus a relative vector) against P(0) − m g e₃ t,
  as max_t |P(t) + m g e₃ t − P(0)| / |P(0)|; P is cross-checked against Σ m_b ẋ_b
  from the generated centre-of-mass velocities; angular momentum about the composite
  centre of mass c, H = Σ_b [m_b (x_b − c) × (ẋ_b − ċ) + R_b J_b Ω_b], as
  max_t |H(t) − H(0)| / |H(0)|;
- hand (the palm translates and its attitude is held by a workless moment; gravity on):
  linear momentum P = ∂L/∂ẋ against P(0) − m g e₃ t (no external force acts on the
  hand besides gravity: the holding moment is a pure moment).

Writes ``robots_rows.tex``, ``robots_macros.tex``, ``robots.json`` and ``robots.txt``.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import build, machine, machine_line, sci, write_macros  # noqa: E402

SEED = 11
T_END = 2.0
DTS = (1e-3, 2.5e-4)
VEL_SIGMA = 0.1


def perturbed_x0(model, x0, p, rng):
    x = np.array(x0, float)
    for v in model.variables:
        dv = VEL_SIGMA * rng.standard_normal(v.vel.stop - v.vel.start)
        if v.manifold == "S2":
            q = x[v.cfg]
            dv -= (dv @ q) * q
        x[v.vel] += dv
    return x


def constraint_errors(model, states, p):
    unit, ortho, plane = 0.0, 0.0, 0.0
    for v in model.variables:
        if v.manifold in ("S1", "S2"):
            q = states[:, v.cfg]
            unit = max(unit, float(np.max(np.abs(np.sum(q * q, axis=1) - 1.0))))
            if v.manifold == "S1":
                e = model.axis(v, p)
                plane = max(plane, float(np.max(np.abs(q @ e))))
        if v.manifold == "SO3":
            R = states[:, v.cfg].reshape(-1, 3, 3)
            E = np.einsum("nji,njk->nik", R, R) - np.eye(3)
            ortho = max(ortho, float(np.max(np.linalg.norm(E, axis=(1, 2)))))
    return unit, ortho, plane


def momentum_function(s, layout, key="x"):
    """``P(state)`` = ∂L/∂ẋ of the base translation *key*, generated with the engine."""
    from geomech.codegen import lambdify, momenta

    for name, (v, pexpr) in momenta(s.L, s.variables).items():
        if name.replace("\\", "") in ("dot x", "dot{x}", "frac{d}{dt}(x)") or name.endswith("(x)"):
            return lambdify(pexpr, layout), name
    raise KeyError(f"no momentum of {key}: {list(momenta(s.L, s.variables))}")


def humanoid_extras(s, layout, p):
    from geomech.codegen import lambdify
    from geomech.systems.robots import HUMANOID_BODIES, HUMANOID_SEGMENT

    coms = s.symbols["com"]
    pos = [lambdify(c, layout) for c in coms]
    vel = [lambdify(c.t_diff(), layout) for c in coms]
    masses = [float(p[f"m_{{{HUMANOID_SEGMENT[b]}}}"]) for b in HUMANOID_BODIES]
    inertias = [np.asarray(p[f"J_{{{HUMANOID_SEGMENT[b]}}}"], float) for b in HUMANOID_BODIES]

    def HP(state):
        xs = np.array([np.asarray(f(state, None, p), float).reshape(3) for f in pos])
        vs = np.array([np.asarray(f(state, None, p), float).reshape(3) for f in vel])
        mt = sum(masses)
        c = sum(m * x for m, x in zip(masses, xs)) / mt
        cd = sum(m * v for m, v in zip(masses, vs)) / mt
        un = layout.unpack(state)
        H = np.zeros(3)
        for k, b in enumerate(HUMANOID_BODIES):
            R = np.asarray(un[f"R_{b}"], float).reshape(3, 3)
            Om = np.asarray(un[f"Omega_R_{b}"], float)
            H += masses[k] * np.cross(xs[k] - c, vs[k] - cd) + R @ inertias[k] @ Om
        P = sum(m * v for m, v in zip(masses, vs))
        return H, P, mt

    return HP


def main():
    from geomech.simulation import simulate
    from geomech.simulation.model import model_of

    mach = machine()
    recs, rows = [], []
    for name in ("humanoid_floating", "hand", "six_joint_arm"):
        b = build(name, linearization=False)
        s, layout = b["sys"], b["layout"]
        p = dict(s.params)
        plant = b["mods"]["numpy"]["plant"]
        model = model_of(plant)
        rng = np.random.default_rng(SEED)
        x0 = perturbed_x0(model, s.x0, p, rng)
        x_rest = x0.copy()
        for v in model.variables:
            x_rest[v.vel] = 0.0
        E0 = float(plant.energy(x0, p))
        T0 = E0 - float(plant.energy(x_rest, p))
        Pfun = None
        if name in ("humanoid_floating", "hand"):
            Pfun, pkey = momentum_function(s, layout)
        HP = humanoid_extras(s, layout, p) if name == "humanoid_floating" else None
        for dt in DTS:
            t = time.perf_counter()
            traj = simulate(plant, x0, T_END, p, u=None, method="rkmk4", dt=dt)
            wall = time.perf_counter() - t
            E = traj.energy()
            dE = float(np.max(np.abs(E - E0)))
            rest = traj.state.copy()
            for v in model.variables:
                rest[:, v.vel] = 0.0
            Tkin = E - np.array([float(plant.energy(x, p)) for x in rest])
            unit, ortho, plane = constraint_errors(model, traj.state, p)
            rec = dict(
                system=name,
                dt=dt,
                steps=len(traj.t) - 1,
                wall_s=wall,
                E0=E0,
                T0=T0,
                energy_drift_rel=dE / abs(E0),
                energy_drift_over_T0=dE / abs(T0),
                T_max=float(np.max(Tkin)),
                energy_drift_over_Tmax=dE / float(np.max(Tkin)),
                energy_drift_at_1s_rel=float(np.max(np.abs(E[traj.t <= 1.0 + 1e-12] - E0))) / abs(E0),
                unit_err=unit,
                so3_err=ortho,
                s1_plane_err=plane,
                integrator_max_drift=traj.max_drift(),
            )
            e3 = np.array([0.0, 0.0, 1.0])
            if Pfun is not None:
                g = float(p["g"])
                Ps = np.array([np.asarray(Pfun(x, None, p), float).reshape(3) for x in traj.state])
                if name == "humanoid_floating":
                    H0, P0c, mt = HP(traj.state[0])
                else:
                    from geomech.systems.robots import HAND_DIGITS

                    mt = float(p["M"])
                    for _, tag, n in HAND_DIGITS:
                        kind = "t" if tag == "T" else "f"
                        mt += sum(float(p[f"m_{{{kind},{k}}}"]) for k in range(1, n + 1))
                ref = Ps[0][None, :] - mt * g * traj.t[:, None] * e3[None, :]
                rec["mass_total"] = mt
                rec["P0"] = Ps[0].tolist()
                rec["linear_momentum_err_rel"] = float(np.max(np.linalg.norm(Ps - ref, axis=1)) / np.linalg.norm(Ps[0]))
                rec["momentum_key"] = pkey
                if HP is not None:
                    Hs, Pc = [], []
                    for x in traj.state[:: max(1, int(round(0.01 / dt)))]:
                        H, P, _ = HP(x)
                        Hs.append(H)
                        Pc.append(P)
                    Hs = np.array(Hs)
                    rec["H0"] = Hs[0].tolist()
                    rec["angular_momentum_err_rel"] = float(np.max(np.linalg.norm(Hs - Hs[0], axis=1)) / np.linalg.norm(Hs[0]))
                    rec["P_vs_sum_mv"] = float(np.max(np.abs(np.array(Pc) - Ps[:: max(1, int(round(0.01 / dt)))])) / np.linalg.norm(Ps[0]))
            recs.append(rec)
            print(json.dumps(rec), flush=True)
            mom = (
                sci(rec["linear_momentum_err_rel"]) if "linear_momentum_err_rel" in rec else "--"
            )
            ang = sci(rec["angular_momentum_err_rel"]) if "angular_momentum_err_rel" in rec else "--"
            cons = max(unit, ortho, plane)
            rows.append(
                f"\\texttt{{{name.replace('_', chr(92) + '_')}}} & {dt:g} & {sci(rec['energy_drift_rel'])} & "
                f"{sci(rec['energy_drift_over_T0'])} & {mom} & {ang} & {sci(cons)} \\\\"
            )
    (HERE / "robots_rows.tex").write_text(
        "% written by sim/review/robots_free_motion.py; columns: system, dt (s), max|E-E0|/|E0|,\n"
        "% max|E-E0|/T(0) (T kinetic energy at the start), linear momentum error (P + m g e3 t vs P0, rel.), angular momentum\n"
        "% about the c.o.m. (rel.), max constraint error (|q|^2-1, |q.e|, ||R^T R - I||_F);\n"
        f"% zero inputs, 2 s RKMK4 from x0 plus N(0, {VEL_SIGMA}^2) velocity noise\n" + "\n".join(rows) + "\n"
    )
    macros = {}
    short = {"humanoid_floating": "Humanoid", "hand": "Hand", "six_joint_arm": "Arm"}
    for r in recs:
        k = short[r["system"]] + ("Coarse" if r["dt"] == DTS[0] else "Fine")
        macros[f"rb{k}Energy"] = sci(r["energy_drift_rel"])
        macros[f"rb{k}EnergyKin"] = sci(r["energy_drift_over_T0"])
        macros[f"rb{k}Constraint"] = sci(max(r["unit_err"], r["so3_err"], r["s1_plane_err"]))
        if "linear_momentum_err_rel" in r:
            macros[f"rb{k}LinMom"] = sci(r["linear_momentum_err_rel"])
        if "angular_momentum_err_rel" in r:
            macros[f"rb{k}AngMom"] = sci(r["angular_momentum_err_rel"])
    write_macros(HERE / "robots_macros.tex", "robots_free_motion.py", macros, [machine_line(mach)])
    (HERE / "robots.json").write_text(json.dumps({"machine": mach, "results": recs}, indent=1) + "\n")
    (HERE / "robots.txt").write_text(
        f"Machine: {machine_line(mach)}\n\n" + "\n".join(json.dumps(r) for r in recs) + "\n"
    )


if __name__ == "__main__":
    main()
