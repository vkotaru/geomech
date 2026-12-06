"""Experiment 3: geomech against SymPy mechanics (``sympy.physics.mechanics``) in angles.

    python sim/review/sympy_baseline.py

Four shared systems, each derived by both tools from the same Lagrangian with the same
parameters (the library defaults; inertia matrices are general symmetric symbols on both
sides, as geomech's ``J`` is):

- spherical pendulum: SymPy in spherical angles, ``q = (sinθ cosφ, sinθ sinφ, −cosθ)``;
- double spherical pendulum: two such pairs of angles;
- heavy top: SymPy with ZXZ (proper) Euler angles, ``R = Rz(φ) Rx(θ) Rz(ψ)``;
- free rigid body: SymPy with ZYX (Tait–Bryan) angles.

SymPy side: ``dynamicsymbols``, a ``ReferenceFrame`` oriented with ``orient_body_fixed``
(rigid bodies) or the particle positions (pendulums), the Lagrangian, and
``LagrangesMethod(L, q).form_lagranges_equations()``, then ``mass_matrix`` and
``forcing``; no simplification (the time of ``sympy.simplify`` on the result is reported
separately where it finishes in 120 s). geomech side: ``compute_eom`` (and
``to_standard_form``). Times are medians of 3 runs.

Size: SymPy ``count_ops`` of the mass matrix plus the forcing vector (raw output), and
the number of additive terms after ``expand``; geomech: the paper's term count (the
additive terms of the derived equations, ``addends``, as ``sim/catalog_numbers.py``) and
the number of nodes of the expression trees.

Agreement: 20 random states away from the coordinate singularities; the angles and rates
are mapped to (q, ω) or (R, Ω), both models' accelerations are evaluated (SymPy: solve
``MM q̈ = F`` and map to ω̇ = q × q̈ or Ω̇; geomech: the generated NumPy module with the
simulator's solve), max relative difference.

Singularity: ``det`` of the SymPy mass matrix (simplified), and, along a family of states
with the same physical velocity approaching the singular configuration (θ → 0 for the
spherical angles and ZXZ, θ → π/2 for ZYX), the condition number of the SymPy mass matrix
and the relative difference of the two models' accelerations.

Writes ``sympy_rows.tex``, ``sympy_singular_rows.tex``, ``sympy_macros.tex``,
``sympy_baseline.json`` and ``sympy_baseline.txt``.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.physics.mechanics import LagrangesMethod, ReferenceFrame, dynamicsymbols

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from _common import (  # noqa: E402
    build,
    machine,
    machine_line,
    sci,
    secs,
    timed,
    write_macros,
)

N_SAMPLES = 20
SEED = 7


def sym_J(name="J"):
    a = sp.symbols(f"{name}11 {name}12 {name}13 {name}22 {name}23 {name}33")
    J = sp.Matrix([[a[0], a[1], a[2]], [a[1], a[3], a[4]], [a[2], a[4], a[5]]])
    return J, a


def J_values(Jnum, a):
    return {a[0]: Jnum[0, 0], a[1]: Jnum[0, 1], a[2]: Jnum[0, 2], a[3]: Jnum[1, 1], a[4]: Jnum[1, 2], a[5]: Jnum[2, 2]}


# ---------------------------------------------------------------------------
# SymPy models
# ---------------------------------------------------------------------------


def sph(th, ph):
    return sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), -sp.cos(th)])


def model_spherical(n):
    """n-link spherical chain (n = 1, 2) in spherical angles; returns a dict."""
    t = dynamicsymbols._t
    th = dynamicsymbols(" ".join(f"theta{i}" for i in range(1, n + 1)))
    ph = dynamicsymbols(" ".join(f"phi{i}" for i in range(1, n + 1)))
    th, ph = (list(th) if n > 1 else [th]), (list(ph) if n > 1 else [ph])
    g = sp.Symbol("g")
    m = sp.symbols(" ".join(f"m{i}" for i in range(1, n + 1)))
    l = sp.symbols(" ".join(f"l{i}" for i in range(1, n + 1)))
    m, l = (list(m) if n > 1 else [m]), (list(l) if n > 1 else [l])
    qs = [sph(th[i], ph[i]) for i in range(n)]
    x = sp.zeros(3, 1)
    L = 0
    for i in range(n):
        x = x + l[i] * qs[i]
        v = x.diff(t)
        L += sp.Rational(1, 2) * m[i] * (v.T * v)[0] - m[i] * g * x[2]
    coords = []
    for i in range(n):
        coords += [th[i], ph[i]]
    lm = LagrangesMethod(L, coords)
    lm.form_lagranges_equations()
    MM, F = lm.mass_matrix, lm.forcing
    return dict(MM=MM, F=F, coords=coords, qs=qs, g=g, m=m, l=l)


def model_rigid(order, gravity):
    """Rigid body with body-fixed Euler angles *order* (``"ZXZ"``, ``"ZYX"``); heavy top
    potential ``m g l (R e₃)·e₃`` when *gravity*."""
    q1, q2, q3 = dynamicsymbols("q1 q2 q3")
    N = ReferenceFrame("N")
    B = ReferenceFrame("B")
    B.orient_body_fixed(N, (q1, q2, q3), order)
    w = B.ang_vel_in(N)
    Om = sp.Matrix([w.dot(B.x), w.dot(B.y), w.dot(B.z)])
    J, a = sym_J()
    L = sp.Rational(1, 2) * (Om.T * J * Om)[0]
    m, g, l = sp.symbols("m g l")
    if gravity:
        L -= m * g * l * B.z.dot(N.z)
    lm = LagrangesMethod(L, [q1, q2, q3])
    lm.form_lagranges_equations()
    R = N.dcm(B)  # inertial components = R · body components
    return dict(MM=lm.mass_matrix, F=lm.forcing, coords=[q1, q2, q3], Om=Om, R=R, J=a, m=m, g=g, l=l)


# ---------------------------------------------------------------------------
# numeric functions
# ---------------------------------------------------------------------------


def numeric_spherical(md, params):
    t = dynamicsymbols._t
    coords = md["coords"]
    rates = [c.diff(t) for c in coords]
    accs = [c.diff(t, 2) for c in coords]
    qs_, qd_, qa_ = sp.symbols(f"c0:{len(coords)}"), sp.symbols(f"r0:{len(coords)}"), sp.symbols(f"a0:{len(coords)}")
    sub = {**dict(zip(accs, qa_)), **dict(zip(rates, qd_)), **dict(zip(coords, qs_))}
    sub_p = {md["g"]: params["g"]}
    n = len(md["qs"])
    names = ["m", "l"] if n == 1 else None
    for i in range(n):
        sub_p[md["m"][i]] = params["m" if n == 1 else f"m{i + 1}"]
        sub_p[md["l"][i]] = params["l" if n == 1 else f"l{i + 1}"]
    del names
    MM = sp.lambdify([qs_, qd_], md["MM"].subs(sub).subs(sub_p), "numpy")
    F = sp.lambdify([qs_, qd_], md["F"].subs(sub).subs(sub_p), "numpy")
    q = [sp.lambdify([qs_], qq.subs(sub), "numpy") for qq in md["qs"]]
    qdot = [sp.lambdify([qs_, qd_], qq.diff(t).subs(sub), "numpy") for qq in md["qs"]]
    qddot = [sp.lambdify([qs_, qd_, qa_], qq.diff(t, 2).subs(sub), "numpy") for qq in md["qs"]]
    jac = [sp.lambdify([qs_], qq.subs(sub).jacobian(qs_), "numpy") for qq in md["qs"]]
    return dict(MM=MM, F=F, q=q, qdot=qdot, qddot=qddot, jac=jac)


def numeric_rigid(md, params):
    t = dynamicsymbols._t
    coords = md["coords"]
    rates = [c.diff(t) for c in coords]
    accs = [c.diff(t, 2) for c in coords]
    qs_, qd_, qa_ = sp.symbols("c0:3"), sp.symbols("r0:3"), sp.symbols("a0:3")
    sub = {**dict(zip(accs, qa_)), **dict(zip(rates, qd_)), **dict(zip(coords, qs_))}
    sub_p = J_values(np.asarray(params["J"], float), md["J"])
    for k in ("m", "g", "l"):
        if k in params:
            sub_p[md[k]] = params[k]
    MM = sp.lambdify([qs_, qd_], md["MM"].subs(sub).subs(sub_p), "numpy")
    F = sp.lambdify([qs_, qd_], md["F"].subs(sub).subs(sub_p), "numpy")
    R = sp.lambdify([qs_], md["R"].subs(sub), "numpy")
    Om = sp.lambdify([qs_, qd_], md["Om"].subs(sub), "numpy")
    Omd = sp.lambdify([qs_, qd_, qa_], md["Om"].diff(t).subs(sub), "numpy")
    W = sp.lambdify([qs_], md["Om"].subs(sub).jacobian(qd_), "numpy")  # Ω = W(angles) rates
    return dict(MM=MM, F=F, R=R, Om=Om, Omd=Omd, W=W)


def sympy_accel(fn, c, r):
    MM = np.asarray(fn["MM"](c, r), float)
    F = np.asarray(fn["F"](c, r), float).reshape(-1)
    return np.linalg.solve(MM, F), np.linalg.cond(MM)


def rel(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / max(np.max(np.abs(b)), 1e-300))


# ---------------------------------------------------------------------------
# geomech side
# ---------------------------------------------------------------------------


def count_nodes(expr):
    nodes = getattr(expr, "nodes", None)
    return 1 + (sum(count_nodes(c) for c in nodes) if nodes else 0)


def geomech_side(name):
    from geomech import compute_eom, to_standard_form
    from geomech.core.transformations.utils import addends
    from geomech.simulation.model import model_of
    from geomech.systems import get

    s = get(name)
    eom, t_eom = timed(lambda: compute_eom(s.L, s.dW, s.variables))
    _, t_sf = timed(lambda: to_standard_form(compute_eom(s.L, s.dW, s.variables), s.variables, list(s.inputs)))
    terms = sum(len(addends(eq)) for _, eq in eom.values())
    nodes = sum(count_nodes(eq) for _, eq in eom.values())
    b = build(name, linearization=False)
    plant = b["mods"]["numpy"]["plant"]
    model = model_of(plant)
    return dict(sys=s, t_eom=t_eom, t_eom_sf=t_sf, terms=terms, nodes=nodes, plant=plant, model=model)


def geomech_cond(gm, x):
    """Condition number of the geomech mass matrix at *x* (S² rows tangent-projected as in
    the simulator's solve: the projected block plus its normal stabiliser)."""
    M = np.asarray(gm["plant"].mass(x, dict(gm["sys"].params)), float)
    for v in gm["model"].s2:
        q = x[v.cfg]
        P = np.eye(3) - np.outer(q, q)
        M[v.acc] = P @ M[v.acc]
        s = np.sqrt(np.sum(M[v.acc, v.acc] ** 2) / 2.0)
        M[v.acc, v.acc] += s * np.outer(q, q)
    return float(np.linalg.cond(M))


def geomech_accel(gm, x):
    from geomech.simulation.model import solve_accelerations

    return solve_accelerations(gm["model"], x, np.zeros(gm["model"].n_inputs), dict(gm["sys"].params))


# ---------------------------------------------------------------------------
# per system
# ---------------------------------------------------------------------------


def sympy_sizes(md):
    MM, F = md["MM"], md["F"]
    ops = int(sp.count_ops(MM) + sp.count_ops(F))
    terms = sum(len(sp.Add.make_args(sp.expand(e))) for e in list(MM) + list(F) if e != 0)
    return ops, terms


def try_simplify(md, limit=120.0):
    """``sympy.simplify`` of every entry, with a wall-time cap checked per entry."""
    t0 = time.perf_counter()
    out = []
    for e in list(md["MM"]) + list(md["F"]):
        if time.perf_counter() - t0 > limit:
            return None, time.perf_counter() - t0
        out.append(sp.simplify(e))
    return int(sum(sp.count_ops(e) for e in out)), time.perf_counter() - t0


def spherical_state(fn, c, r, n):
    """The geomech state [q₁..q_n, ω₁..ω_n] of angles *c* and rates *r*."""
    qs = [np.asarray(fn["q"][i](c), float).reshape(3) for i in range(n)]
    qd = [np.asarray(fn["qdot"][i](c, r), float).reshape(3) for i in range(n)]
    om = [np.cross(qs[i], qd[i]) for i in range(n)]
    return np.concatenate(qs + om), qs


def run_spherical(n, name):
    gm = geomech_side(name)
    params = dict(gm["sys"].params)
    md, t_sym = timed(lambda: model_spherical(n))
    ops, terms = sympy_sizes(md)
    fn = numeric_spherical(md, params)
    rng = np.random.default_rng(SEED)
    worst = 0.0
    for _ in range(N_SAMPLES):
        c = np.empty(2 * n)
        c[0::2] = rng.uniform(0.3, np.pi - 0.3, n)
        c[1::2] = rng.uniform(-np.pi, np.pi, n)
        r = rng.standard_normal(2 * n)
        x, qs = spherical_state(fn, c, r, n)
        acc, _ = sympy_accel(fn, c, r)
        om_dot = [np.cross(qs[i], np.asarray(fn["qddot"][i](c, r, acc), float).reshape(3)) for i in range(n)]
        worst = max(worst, rel(np.concatenate(om_dot), geomech_accel(gm, x)))
    # determinant and the approach to the pole (theta_1 -> 0), same physical velocity
    th1 = md["coords"][0]
    det = sp.factor(sp.simplify(md["MM"].det()))
    det_tex = sp.latex(det.subs(th1, sp.Symbol("theta_1"))) if n == 1 else None
    sing = []
    for th in (1e-1, 1e-3, 1e-5, 1e-7):
        c = np.zeros(2 * n)
        c[0] = th
        c[1] = 0.4
        if n > 1:
            c[2], c[3] = 1.0, -0.3
        # physical velocities: ω₁ fixed (tangent at q₁, magnitude 1, not along a meridian)
        qs = [np.asarray(fn["q"][i](c), float).reshape(3) for i in range(n)]
        targets = []
        for i, w in enumerate(([0.6, 0.8, 0.0], [0.0, 0.5, 0.5])[:n]):
            w = np.asarray(w) - (np.asarray(w) @ qs[i]) * qs[i]
            targets.append(np.cross(w, qs[i]))  # q̇ = ω × q
        r = np.zeros(2 * n)
        for i in range(n):
            Jq = np.asarray(fn["jac"][i](c), float)[:, 2 * i : 2 * i + 2]
            r[2 * i : 2 * i + 2] = np.linalg.lstsq(Jq, targets[i], rcond=None)[0]
        x, qs = spherical_state(fn, c, r, n)
        try:
            acc, cond = sympy_accel(fn, c, r)
            om_dot = [np.cross(qs[i], np.asarray(fn["qddot"][i](c, r, acc), float).reshape(3)) for i in range(n)]
            d = rel(np.concatenate(om_dot), geomech_accel(gm, x))
        except np.linalg.LinAlgError as exc:
            cond, d = float("inf"), f"singular: {exc}"
        sing.append(dict(theta=th, cond=float(cond), rel=d, geomech_cond=geomech_cond(gm, x), rates=r.tolist()))
    return dict(
        system=name,
        coords="spherical angles",
        t_sympy=t_sym,
        sympy_ops=ops,
        sympy_terms=terms,
        t_geomech=gm["t_eom"],
        t_geomech_sf=gm["t_eom_sf"],
        geomech_terms=gm["terms"],
        geomech_nodes=gm["nodes"],
        agreement=worst,
        det=str(det),
        det_tex=det_tex,
        singular=sing,
        md=md,
    )


def run_rigid(order, gravity, name):
    gm = geomech_side(name)
    params = dict(gm["sys"].params)
    md, t_sym = timed(lambda: model_rigid(order, gravity))
    ops, terms = sympy_sizes(md)
    fn = numeric_rigid(md, params)
    rng = np.random.default_rng(SEED)
    worst, kin = 0.0, 0.0
    mid = np.pi / 2 if order == "ZXZ" else 0.0  # middle angle away from its singularity
    for _ in range(N_SAMPLES):
        c = np.array([rng.uniform(-np.pi, np.pi), mid + rng.uniform(-1.0, 1.0), rng.uniform(-np.pi, np.pi)])
        r = rng.standard_normal(3)
        R = np.asarray(fn["R"](c), float)
        Om = np.asarray(fn["Om"](c, r), float).reshape(3)
        # consistency of the map: Rᵀ Ṙ = hat(Ω), Ṙ by a central difference in time
        h = 1e-6
        Rd = (np.asarray(fn["R"](c + h * r), float) - np.asarray(fn["R"](c - h * r), float)) / (2 * h)
        S = R.T @ Rd
        kin = max(kin, float(np.max(np.abs(np.array([S[2, 1], S[0, 2], S[1, 0]]) - Om))))
        acc, _ = sympy_accel(fn, c, r)
        Omd = np.asarray(fn["Omd"](c, r, acc), float).reshape(3)
        x = np.concatenate([R.reshape(-1), Om])
        worst = max(worst, rel(Omd, geomech_accel(gm, x)))
    det = sp.factor(sp.simplify(md["MM"].det()))
    Jm, _ = sym_J()
    det_tex = "\\det(J)\\," + sp.latex(
        sp.simplify(det / Jm.det()).subs(md["coords"][1], sp.Symbol("theta"))
    )
    sing = []
    th_sing = 0.0 if order == "ZXZ" else np.pi / 2
    for d_th in (1e-1, 1e-3, 1e-5, 1e-7):
        c = np.array([0.4, th_sing - d_th if order == "ZYX" else d_th, -0.7])
        Om_phys = np.array([0.6, -0.8, 1.0])
        W = np.asarray(fn["W"](c), float)
        r = np.linalg.solve(W, Om_phys)
        R = np.asarray(fn["R"](c), float)
        x = np.concatenate([R.reshape(-1), Om_phys])
        try:
            acc, cond = sympy_accel(fn, c, r)
            Omd = np.asarray(fn["Omd"](c, r, acc), float).reshape(3)
            dd = rel(Omd, geomech_accel(gm, x))
        except np.linalg.LinAlgError as exc:
            cond, dd = float("inf"), f"singular: {exc}"
        sing.append(dict(theta_offset=d_th, cond=float(cond), rel=dd, geomech_cond=geomech_cond(gm, x), rates=r.tolist()))
    return dict(
        system=name,
        coords=f"{order} Euler angles",
        t_sympy=t_sym,
        sympy_ops=ops,
        sympy_terms=terms,
        t_geomech=gm["t_eom"],
        t_geomech_sf=gm["t_eom_sf"],
        geomech_terms=gm["terms"],
        geomech_nodes=gm["nodes"],
        agreement=worst,
        kinematics_check=kin,
        det=str(det),
        det_tex=det_tex,
        singular=sing,
        md=md,
    )


def main():
    mach = machine()
    runs = [
        lambda: run_spherical(1, "spherical_pendulum"),
        lambda: run_spherical(2, "double_spherical_pendulum"),
        lambda: run_rigid("ZXZ", True, "heavy_top"),
        lambda: run_rigid("ZYX", False, "free_rigid_body"),
    ]
    recs = []
    for f in runs:
        r = f()
        simp_ops, t_simp = try_simplify(r.pop("md"))
        r["sympy_simplified_ops"], r["t_sympy_simplify"] = simp_ops, t_simp
        recs.append(r)
        print(
            f"{r['system']:28s} ({r['coords']}): sympy {r['t_sympy']:.3f} s, {r['sympy_ops']} ops,"
            f" {r['sympy_terms']} terms (simplify: {t_simp:.1f} s -> {simp_ops} ops) | geomech"
            f" {r['t_geomech']:.4f} s (+sf {r['t_geomech_sf']:.4f} s), {r['geomech_terms']} terms,"
            f" {r['geomech_nodes']} nodes | agreement {r['agreement']:.1e} | det = {r['det']}",
            flush=True,
        )
        for s_ in r["singular"]:
            print("    singular approach:", s_, flush=True)

    titles = {
        "spherical_pendulum": "Spherical pendulum",
        "double_spherical_pendulum": "Double spherical pendulum",
        "heavy_top": "Heavy top",
        "free_rigid_body": "Free rigid body",
    }
    coords_tex = {
        "spherical angles": "$(\\theta,\\varphi)$",
        "ZXZ Euler angles": "ZXZ Euler",
        "ZYX Euler angles": "ZYX Euler",
    }
    rows, srows = [], []
    for r in recs:
        rows.append(
            f"{titles[r['system']]} & {coords_tex[r['coords']]} & {secs(r['t_sympy'])} & {secs(r['t_geomech'])}"
            f" & {r['sympy_ops']} & {r['sympy_terms']} & {r['geomech_terms']} & {r['geomech_nodes']}"
            f" & {sci(r['agreement'])} \\\\"
        )
        for s_ in r["singular"]:
            off = s_.get("theta", s_.get("theta_offset"))
            d = s_["rel"]
            srows.append(
                f"{titles[r['system']]} & {sci(off, 0)} & {sci(s_['cond'])} & "
                + (sci(d) if isinstance(d, float) else "singular")
                + f" & {s_['geomech_cond']:.3g} \\\\"
            )
    (HERE / "sympy_rows.tex").write_text(
        "% written by sim/review/sympy_baseline.py; columns: system, SymPy coordinates,\n"
        "% SymPy LagrangesMethod time (median of 3), geomech compute_eom time (median of 3),\n"
        "% SymPy count_ops(MM)+count_ops(F) (raw), SymPy additive terms after expand,\n"
        "% geomech additive terms (paper's count), geomech tree nodes,\n"
        f"% max rel. diff of the accelerations over {N_SAMPLES} random states\n" + "\n".join(rows) + "\n"
    )
    (HERE / "sympy_singular_rows.tex").write_text(
        "% written by sim/review/sympy_baseline.py; columns: system, distance of the middle angle\n"
        "% from its singular value (rad), condition number of the SymPy mass matrix, rel. diff of\n"
        "% SymPy vs geomech accelerations at the same physical state, condition number of the\n"
        "% geomech mass matrix there (S^2 rows tangent-projected as in the simulator)\n" + "\n".join(srows) + "\n"
    )
    short = {"spherical_pendulum": "Sph", "double_spherical_pendulum": "DblSph", "heavy_top": "Top", "free_rigid_body": "Free"}
    macros = {}
    for r in recs:
        k = short[r["system"]]
        macros[f"sb{k}TSympy"] = secs(r["t_sympy"])
        macros[f"sb{k}TGeomech"] = secs(r["t_geomech"])
        macros[f"sb{k}Ops"] = str(r["sympy_ops"])
        macros[f"sb{k}SympyTerms"] = str(r["sympy_terms"])
        macros[f"sb{k}Terms"] = str(r["geomech_terms"])
        macros[f"sb{k}Agree"] = sci(r["agreement"])
        if r.get("det_tex"):
            macros[f"sb{k}Det"] = "$" + r["det_tex"] + "$"
    write_macros(HERE / "sympy_macros.tex", "sympy_baseline.py", macros, [machine_line(mach)])
    (HERE / "sympy_baseline.json").write_text(json.dumps({"machine": mach, "results": recs}, indent=1, default=str) + "\n")
    lines = [f"Machine: {machine_line(mach)}", ""]
    for r in recs:
        lines.append(json.dumps(r, default=str))
    (HERE / "sympy_baseline.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
