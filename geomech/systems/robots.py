"""Larger robots: a floating humanoid on R³ × SO(3)¹⁰, a hand on R³ × (S¹)¹⁴ and a six-joint
arm on SO(3)⁶ × R⁶.

Each system is the unconstrained Lagrangian and virtual work of its bodies, as
``compute_eom`` takes them: the joints that these robots have in reality but that the
engine cannot express (a hinge between two bodies on SO(3), a gear between a motor and a
link) are constraints that a user adds outside geomech, and each docstring says which. Ω
is the body-frame angular velocity (``Ṙ = R Ω̂``), η the variation (``δR = R η̂``); on S¹,
``q̇ = ω a × q`` and ``δq = γ a × q``. Gravity acts along −e₃. The parameters are
illustrative: masses and sizes of an adult-sized humanoid, a human-sized hand and a
small industrial arm, with the inertias of uniform boxes and rods.
"""

from __future__ import annotations

import numpy as np

from geomech.core.base import SO3, I, Matrix, Scalar, Vector, ZeroVector, getScalars
from geomech.core.operations import Dot, MVMul, Transpose
from geomech.dynamics.variables import SystemVariables
from geomech.systems._base import (
    E3,
    HALF,
    Reference,
    frozen_array,
    make_system,
    register,
    rot,
)


def _inertia(name):
    return Matrix(name, attr=["Constant", "SymmetricMatrix"])


def _cvec(name, *attr):
    return Vector(name, attr=["Constant", *attr])


def box_inertia(m, a, b, c) -> np.ndarray:
    """The inertia of a uniform box of mass *m* and edges *a*, *b*, *c* (along e₁, e₂, e₃)
    about its centre of mass."""
    return m / 12 * np.diag([b * b + c * c, a * a + c * c, a * a + b * b])


# ---------------------------------------------------------------------------
# Floating humanoid
# ---------------------------------------------------------------------------

#: The ten bodies of ``humanoid_floating``: pelvis, torso, left upper arm and forearm,
#: right upper arm and forearm, left thigh and shank, right thigh and shank.
HUMANOID_BODIES = ("p", "T", "uL", "fL", "uR", "fR", "tL", "sL", "tR", "sR")
#: The nine ball joints of ``humanoid_floating``: (parent, child, name), in input order.
HUMANOID_JOINTS = (
    ("p", "T", "waist"),
    ("T", "uL", "shoulder L"),
    ("uL", "fL", "elbow L"),
    ("T", "uR", "shoulder R"),
    ("uR", "fR", "elbow R"),
    ("p", "tL", "hip L"),
    ("tL", "sL", "knee L"),
    ("p", "tR", "hip R"),
    ("tR", "sR", "knee R"),
)
#: The segment of each limb body (left and right share their parameters).
HUMANOID_SEGMENT = {
    "p": "p", "T": "T", "uL": "u", "uR": "u", "fL": "f", "fR": "f",
    "tL": "t", "tR": "t", "sL": "s", "sR": "s",
}  # fmt: skip
#: Box size (m) of each segment along its body axes e₁ (forward), e₂ (left), e₃ (up for
#: the pelvis and torso, along the limb for the limbs); the inertias are those of uniform
#: boxes of these sizes.
HUMANOID_SIZE = {
    "p": (0.22, 0.32, 0.16),
    "T": (0.22, 0.38, 0.50),
    "u": (0.08, 0.08, 0.30),
    "f": (0.065, 0.065, 0.27),
    "t": (0.12, 0.12, 0.42),
    "s": (0.09, 0.09, 0.42),
}
#: Mass (kg) of each segment (71.4 kg in all).
HUMANOID_MASS = {"p": 12.0, "T": 28.0, "u": 2.2, "f": 1.5, "t": 8.0, "s": 4.0}
_LIMB_NAME = {"u": "upper arm", "f": "forearm", "t": "thigh", "s": "shank"}


@register("R³ × SO(3)¹⁰")
def humanoid_floating():
    """Floating humanoid of ten rigid bodies on ball joints, on R³ × SO(3)¹⁰: the pelvis is
    the floating base, with centre of mass x and attitude R_p; the torso hangs on a waist
    ball joint, each arm on a shoulder and an elbow, each leg on a hip and a knee.

    Bodies (tag: body): ``p`` pelvis, ``T`` torso, ``uL``/``uR`` upper arms, ``fL``/``fR``
    forearms, ``tL``/``tR`` thighs, ``sL``/``sR`` shanks; each has attitude ``R_b`` and
    body angular velocity ``Ω_b``. The left and right limbs share the parameters of their
    segment (``m_u``, ``J_u``, ``l_u`` for both upper arms, and so on). All offsets are
    constant body-frame vectors. Joint points: waist ``p_T = x + R_p w``; shoulders
    ``p_uL = p_T + R_T s_L``, ``p_uR = p_T + R_T s_R``; hips ``p_tL = x + R_p h_L``,
    ``p_tR = x + R_p h_R``; elbow and knee at the end of the upper limb,
    ``p_c = p_a + R_a l_a`` (``l_u`` for an elbow, ``l_t`` for a knee). Centres of mass:
    ``x_p = x``, torso ``x_T = p_T + R_T c_T``, a limb body b at the middle of its
    segment, ``x_b = p_b + ½ R_b l_b``. With ``J_b`` about the centre of mass,

    ``L = Σ_b [½ m_b ẋ_b·ẋ_b + ½ Ω_b·J_bΩ_b − m_b g e₃·x_b]``.

    Inputs ``[F, M_T, M_uL, M_fL, M_uR, M_fR, M_tL, M_sL, M_tR, M_sR]``: a force F on the
    pelvis at x, and per joint an inertial-frame moment ``M_c`` that acts on the child c
    and, opposite, on the parent (``HUMANOID_JOINTS``):
    ``δW = F·δx + Σ_joints [η_c·(R_cᵀM_c) − η_par·(R_parᵀM_c)]``. The joint moments are
    internal: with ``F = 0`` the total linear momentum changes only by the weight
    (``Ṗ = −m g e₃``) and the angular momentum about the composite centre of mass is
    conserved, which a test checks by simulation.

    Every joint is a ball joint (three rotational degrees of freedom); there are no joint
    limits, no contact with the ground and no feet. A hinged elbow or knee, contact and
    impacts are constraints and events that a user adds outside geomech. Defaults: 71.4 kg
    in all (``HUMANOID_MASS``), each body a uniform box (``HUMANOID_SIZE``), limbs hanging
    along their body −e₃ at ``R_b = I``, so the identity attitudes are an upright stance.

    Scene: each body is a box of its default size (a box's size is a number: it does not
    follow the parameters), placed from the parameters; the left limbs and the right limbs
    have different colours, a sphere on the torso marks the head (drawn only; its mass is
    in the torso's), a dark sphere marks each joint, and the left hand and the right foot
    leave traces.
    """
    g = Scalar("g", attr=["Constant"])
    e3 = _cvec("e3")
    x, F = Vector("x"), Vector("F")
    R = {b: SO3(f"R_{{{b}}}") for b in HUMANOID_BODIES}
    Om = {b: R[b].get_tangent_vector() for b in HUMANOID_BODIES}
    eta = {b: R[b].get_variation_vector() for b in HUMANOID_BODIES}
    segs = ("p", "T", "u", "f", "t", "s")
    m = {k: Scalar(f"m_{{{k}}}", attr=["Constant"]) for k in segs}
    J = {k: _inertia(f"J_{{{k}}}") for k in segs}
    lv = {k: _cvec(f"l_{{{k}}}") for k in ("u", "f", "t", "s")}
    w, cT = _cvec("w"), _cvec("c_{T}")
    off = {"uL": _cvec("s_{L}"), "uR": _cvec("s_{R}"), "tL": _cvec("h_{L}"), "tR": _cvec("h_{R}")}
    seg = HUMANOID_SEGMENT

    joint, com, end = {}, {"p": x}, {}
    joint["T"] = x + R["p"] * w
    com["T"] = joint["T"] + R["T"] * cT
    for c in ("uL", "uR"):
        joint[c] = joint["T"] + R["T"] * off[c]
    for c in ("tL", "tR"):
        joint[c] = x + R["p"] * off[c]
    for a, b in (("uL", "fL"), ("uR", "fR"), ("tL", "sL"), ("tR", "sR")):
        com[a] = joint[a] + R[a] * lv[seg[a]] * HALF
        joint[b] = joint[a] + R[a] * lv[seg[a]]
        com[b] = joint[b] + R[b] * lv[seg[b]] * HALF
        end[b] = joint[b] + R[b] * lv[seg[b]]

    L = None
    for b in HUMANOID_BODIES:
        k = seg[b]
        v = com[b].t_diff()
        term = (
            HALF * m[k] * Dot(v, v) + HALF * Dot(Om[b], J[k] * Om[b]) - m[k] * g * Dot(e3, com[b])
        )
        L = term if L is None else L + term
    dW = Dot(x.delta(), F)
    moments = []
    for par, ch, _ in HUMANOID_JOINTS:
        M = Vector(f"M_{{{ch}}}")
        moments.append(M)
        dW = (
            dW
            + Dot(eta[ch], MVMul(Transpose(R[ch]), M))
            - Dot(eta[par], MVMul(Transpose(R[par]), M))
        )

    params: dict = {"g": 9.81, "e3": E3}
    for k in segs:
        params[f"m_{{{k}}}"] = HUMANOID_MASS[k]
        params[f"J_{{{k}}}"] = box_inertia(HUMANOID_MASS[k], *HUMANOID_SIZE[k])
    for k in ("u", "f", "t", "s"):
        params[f"l_{{{k}}}"] = np.array([0.0, 0.0, -HUMANOID_SIZE[k][2]])
    params.update(
        {
            "w": np.array([0.0, 0.0, 0.10]),
            "c_{T}": np.array([0.0, 0.0, 0.26]),
            "s_{L}": np.array([0.0, 0.24, 0.46]),
            "s_{R}": np.array([0.0, -0.24, 0.46]),
            "h_{L}": np.array([0.0, 0.10, -0.07]),
            "h_{R}": np.array([0.0, -0.10, -0.07]),
        }
    )

    # a relaxed pose: elbows and knees bent, arms a little out, every body turning
    rel = {
        "T": rot([0.0, 0.08, 0.0]),
        "uL": rot([-0.25, -0.2, 0.0]),
        "fL": rot([0.0, -0.6, 0.0]),
        "uR": rot([0.25, 0.15, 0.0]),
        "fR": rot([0.0, -0.4, 0.0]),
        "tL": rot([0.05, -0.3, 0.0]),
        "sL": rot([0.0, 0.5, 0.0]),
        "tR": rot([-0.05, -0.1, 0.0]),
        "sR": rot([0.0, 0.3, 0.0]),
    }
    att = {"p": rot([0.02, -0.05, 0.1])}
    for par, ch, _ in HUMANOID_JOINTS:
        att[ch] = att[par] @ rel[ch]
    rates = {
        "p": [0.1, -0.2, 0.15], "T": [0.0, 0.3, -0.1], "uL": [0.5, -0.8, 0.2],
        "fL": [0.2, 1.0, -0.3], "uR": [-0.4, 0.6, 0.1], "fR": [0.1, -0.9, 0.2],
        "tL": [0.3, 0.4, 0.0], "sL": [-0.2, -0.7, 0.1], "tR": [-0.1, 0.5, 0.2],
        "sR": [0.2, 0.6, -0.1],
    }  # fmt: skip
    x0: dict = {"x": [0.0, 0.0, 1.0], "x_dot": [0.2, 0.0, 0.5]}
    for b in HUMANOID_BODIES:
        x0[f"R_{b}"] = att[b]
        x0[f"Omega_R_{b}"] = rates[b]

    def scene(layout, s):
        from geomech.viz import Box, PointMass, RigidBody, Scene, Sphere, Trace

        sc = Scene(layout)
        sc.add(
            RigidBody(R["p"], x, Box(*HUMANOID_SIZE["p"]), axes=False, color="link1",
                      name="pelvis")
        )  # fmt: skip
        sc.add(
            RigidBody(R["T"], joint["T"], Box(*HUMANOID_SIZE["T"]), offset=cT, color="link1",
                      name="torso")
        )  # fmt: skip
        sc.add(
            RigidBody(R["T"], joint["T"], Sphere(0.11), offset=[0.0, 0.0, 0.66], axes=False,
                      color="#e0b48c", name="head")
        )  # fmt: skip
        for b in ("uL", "fL", "tL", "sL", "uR", "fR", "tR", "sR"):
            k = seg[b]
            color = "link2" if b.endswith("L") else "link3"
            sc.add(
                RigidBody(R[b], joint[b], Box(*HUMANOID_SIZE[k]), offset=lv[k] * HALF,
                          axes=False, color=color, name=f"{_LIMB_NAME[k]} {b[1]}")
            )  # fmt: skip
        for _, ch, name in HUMANOID_JOINTS:
            sc.add(PointMass(joint[ch], radius=0.045, color="#1d2733", name=name))
        sc.add(Trace(end["fL"], name="left hand"))
        sc.add(Trace(end["sR"], name="right foot"))
        return sc

    return make_system(
        "humanoid_floating",
        "R³ × SO(3)¹⁰",
        L,
        dW,
        SystemVariables(vectors=[x], matrices=[R[b] for b in HUMANOID_BODIES]),
        [F, *moments],
        params,
        Reference(
            "check_eom",
            note="Ten rigid bodies on ball joints with the pelvis as floating base; no"
            " contact, no joint limits. The joint moments are internal, so the angular"
            " momentum about the centre of mass is conserved without F.",
        ),
        x0=x0,
        symbols=dict(
            x=x,
            F=F,
            R=tuple(R[b] for b in HUMANOID_BODIES),
            M=tuple(moments),
            joints=tuple(joint[ch] for _, ch, _ in HUMANOID_JOINTS),
            com=tuple(com[b] for b in HUMANOID_BODIES),
            hand_L=end["fL"],
            hand_R=end["fR"],
            foot_L=end["sL"],
            foot_R=end["sR"],
        ),
        scene=scene,
    )


# ---------------------------------------------------------------------------
# Hand
# ---------------------------------------------------------------------------

#: The digits of ``hand``: (name, tag, number of links); the tag names their symbols.
HAND_DIGITS = (
    ("index", "1", 3),
    ("middle", "2", 3),
    ("ring", "3", 3),
    ("little", "4", 3),
    ("thumb", "T", 2),
)
#: Tilt of the thumb's flexion plane from the fingers' (rad).
HAND_THUMB_TILT = float(np.deg2rad(40.0))


def _hand_rest(a, tag):
    """The rest direction of a digit (straight out), in the plane normal to its axis *a*."""
    r = np.array([0.8, -0.6, 0.0]) if tag == "T" else np.array([1.0, 0.0, 0.0])
    r = r - (r @ a) * a
    return r / np.linalg.norm(r)


@register("R³ × (S¹)¹⁴")
def hand():
    """Hand with a palm, four three-link fingers and a two-link thumb, on R³ × (S¹)¹⁴: the
    palm translates (x ∈ R³) and does not rotate, and every link is a rigid rod whose
    direction turns on a circle in the flexion plane of its digit.

    Digit d (``HAND_DIGITS``: index, middle, ring, little with tags 1–4, the thumb T) is
    hinged to the palm at ``x + b_d`` and flexes in the plane normal to its unit axis
    ``a_d`` (the fingers about e₂, the thumb's plane tilted 40°). Link k of the digit has
    direction ``q_{d,k}``, an ``S1`` point with axis ``a_d`` (``q̇ = ω a_d × q``, ω the
    absolute rate of the link about ``a_d``), length ``l_k``, mass ``m_k`` and moment of
    inertia ``I_k`` about its centre for a rotation about ``a_d``; the four fingers share
    ``m_{f,k}, l_{f,k}, I_{f,k}`` and the thumb has ``m_{t,k}, l_{t,k}, I_{t,k}``. Joints
    ``p_{d,1} = x + b_d``, ``p_{d,k+1} = p_{d,k} + l_k q_{d,k}``; link centres
    ``x_{d,k} = p_{d,k} + ½ l_k q_{d,k}``. With M the palm's mass,

    ``L = ½ M ẋ·ẋ − M g e₃·x + Σ_{d,k} [½ m_k ẋ_{d,k}·ẋ_{d,k} + ½ I_k ω_{d,k}²
    − m_k g e₃·x_{d,k}]``.

    Inputs ``[F, τ_{1,1}, τ_{1,2}, τ_{1,3}, …, τ_{T,1}, τ_{T,2}]``: a force F on the palm and
    a torque ``τ_{d,k}`` about ``a_d`` at each joint, acting on link k and, opposite, on
    link k − 1: ``δW = F·δx + Σ_{d,k} τ_{d,k} (γ_{d,k} − γ_{d,k−1})``, with γ the variation of
    q and ``γ_{d,0} = 0``. The palm's attitude is held fixed by whatever holds the hand
    (the model has no palm rotation): the moment that holds it, and the reaction of the
    first joint of each digit on the palm, do no work. A test compares the equations with
    a model of the hand in its joint angles.

    Every joint is a hinge, expressed exactly by the S¹ points; nothing is left for the
    user to constrain. There are no joint limits and no contact between the digits.
    Defaults: a 0.45 kg palm; finger links 45, 26 and 20 mm long, thumb links 40 and
    30 mm, uniform rods (``I = m l²/12``).

    Scene: the palm is a box at x; each link is a rod between its joints (it follows the
    parameters), the thumb's in a different colour, with a sphere at each joint; the tips
    of the index finger and of the thumb leave traces.
    """
    from geomech.core.base import S1  # not at import time: see geomech.systems.circles

    Mp, g = getScalars("M g", attr=["Constant"])
    e3 = _cvec("e3")
    x, F = Vector("x"), Vector("F")
    xd = x.t_diff()
    L = HALF * Mp * Dot(xd, xd) - Mp * g * Dot(e3, x)
    dW = Dot(x.delta(), F)
    qs, taus, joints = [], [], {}
    for _, tag, n in HAND_DIGITS:
        kind = "t" if tag == "T" else "f"
        ks = range(1, n + 1)
        ms = getScalars(" ".join(f"m_{{{kind},{k}}}" for k in ks), attr=["Constant"])
        ls = getScalars(" ".join(f"l_{{{kind},{k}}}" for k in ks), attr=["Constant"])
        Is = getScalars(" ".join(f"I_{{{kind},{k}}}" for k in ks), attr=["Constant"])
        a = _cvec(f"a_{{{tag}}}", "UnitNorm")
        p = x + _cvec(f"b_{{{tag}}}")
        pts = [p]
        prev = None
        for k, m, l, I_k in zip(ks, ms, ls, Is):
            q = S1(f"q_{{{tag},{k}}}", axis=a)
            tau = Scalar(f"\\tau_{{{tag},{k}}}")
            qs.append(q)
            taus.append(tau)
            c = p + q * (l * HALF)
            vc = c.t_diff()
            om = q.get_tangent_vector()
            L = L + HALF * m * Dot(vc, vc) + HALF * I_k * om * om - m * g * Dot(e3, c)
            gamma = q.get_variation_vector()
            dW = dW + tau * (gamma if prev is None else gamma - prev)
            prev = gamma
            p = p + q * l
            pts.append(p)
        joints[tag] = pts

    params: dict = {"g": 9.81, "e3": E3, "M": 0.45}
    spec = {
        "f": ([0.045, 0.026, 0.020], [0.014, 0.008, 0.005]),
        "t": ([0.040, 0.030], [0.016, 0.008]),
    }
    for kind, (ls_, ms_) in spec.items():
        for k, (lk, mk) in enumerate(zip(ls_, ms_), 1):
            params[f"l_{{{kind},{k}}}"] = lk
            params[f"m_{{{kind},{k}}}"] = mk
            params[f"I_{{{kind},{k}}}"] = mk * lk**2 / 12
    for tag, y in zip("1234", (-0.036, -0.012, 0.012, 0.036)):
        params[f"a_{{{tag}}}"] = np.array([0.0, 1.0, 0.0])
        params[f"b_{{{tag}}}"] = np.array([0.045, y, 0.0])
    params["a_{T}"] = np.array([0.0, np.cos(HAND_THUMB_TILT), -np.sin(HAND_THUMB_TILT)])
    params["b_{T}"] = np.array([-0.010, -0.050, 0.0])

    # slightly flexed, every link turning
    x0: dict = {"x": [0.0, 0.0, 0.0], "x_dot": [0.0, 0.0, 0.05]}
    for _, tag, n in HAND_DIGITS:
        a = params[f"a_{{{tag}}}"]
        r = _hand_rest(a, tag)
        for k in range(1, n + 1):
            th = -0.12 * k
            x0[f"q_{tag}_{k}"] = np.cos(th) * r + np.sin(th) * np.cross(a, r)
            x0[f"omega_q_{tag}_{k}"] = -0.4 * k

    def scene(layout, s):
        from geomech.viz import Box, PointMass, RigidBody, Rod, Scene, Trace

        sc = Scene(layout)
        sc.add(RigidBody(I, x, Box(0.09, 0.10, 0.018), axes=False, color="link1", name="palm"))
        for name, tag, n in HAND_DIGITS:
            pts = joints[tag]
            color = "link4" if tag == "T" else "link2"
            for k in range(n):
                r = 0.0075 - 0.0008 * k
                sc.add(Rod(pts[k], pts[k + 1], radius=r, color=color, name=f"{name} {k + 1}"))
                sc.add(PointMass(pts[k], radius=1.15 * r, color="#1d2733",
                                 name=f"{name} joint {k + 1}"))  # fmt: skip
            sc.add(PointMass(pts[n], radius=0.0075 - 0.0008 * n, color=color, name=f"{name} tip"))
        sc.add(Trace(joints["1"][-1], name="index tip path"))
        sc.add(Trace(joints["T"][-1], name="thumb tip path"))
        return sc

    return make_system(
        "hand",
        "R³ × (S¹)¹⁴",
        L,
        dW,
        SystemVariables(vectors=[x, *qs]),
        [F, *taus],
        params,
        Reference(
            "check_eom",
            note="A translating palm with four three-link fingers and a two-link thumb, each"
            " link a rigid rod on S¹ in its digit's flexion plane; the hinges are exact (S¹),"
            " the palm's attitude is held fixed.",
        ),
        x0=x0,
        symbols=dict(
            x=x,
            F=F,
            q=tuple(qs),
            tau=tuple(taus),
            tips=tuple(joints[tag][-1] for _, tag, _ in HAND_DIGITS),
        ),
        scene=scene,
    )


# ---------------------------------------------------------------------------
# Six-joint arm
# ---------------------------------------------------------------------------

_E1, _E2, _E3 = np.eye(3)
#: The joint axes of ``six_joint_arm`` (the same in the parent's and the child's frame at
#: the zero joint angles): base yaw, shoulder, elbow, wrist pitch, wrist yaw, tool roll.
ARM_AXES = tuple(frozen_array(a) for a in (_E3, _E2, _E2, _E2, _E3, _E1))
#: Joint k to joint k + 1 in the frame of link k (m).
ARM_LINKS = tuple(frozen_array([0.0, 0.0, z]) for z in (0.16, 0.45, 0.40, 0.10, 0.10, 0.12))
#: Link masses (kg); the last includes a 1 kg payload.
ARM_MASS = (4.0, 6.0, 4.0, 1.5, 1.2, 1.8)
#: The gear ratios ``n_k`` that ``x0`` satisfies (``ψ_k = n_k θ_k``); the gears are
#: constraints the user adds, so the ratios are not parameters of the system.
ARM_GEAR_RATIOS = (100.0, 100.0, 100.0, 50.0, 50.0, 50.0)
#: The joint angles (rad) and rates (rad/s) of ``x0``: the straight, upright arm turning
#: about the vertical by its base yaw and its wrist yaw, the rotors at the geared rates.
ARM_X0_ANGLES = (0.3, 0.0, 0.0, 0.0, 0.4, 0.0)
ARM_X0_RATES = (0.5, 0.0, 0.0, 0.0, -0.8, 0.0)
_ARM_ROTOR = (0.4, 4e-5, 2e-5)  # rotor mass, spin and transverse inertia


def arm_forward_kinematics(theta, theta_dot):
    """``(R, Ω)`` of the six links of ``six_joint_arm`` at the joint angles *theta* and
    rates *theta_dot*, with every joint a hinge about ``ARM_AXES``:
    ``Rₖ = Rₖ₋₁ exp(θₖ âₖ)``, ``Ωₖ = Qₖᵀ Ωₖ₋₁ + aₖ θ̇ₖ`` (``R₀ = I``, ``Ω₀ = 0``)."""
    from geomech.numeric import expm_so3

    Rs, Oms = [], []
    Rp, Op = np.eye(3), np.zeros(3)
    for a, th, dth in zip(ARM_AXES, theta, theta_dot):
        Q = expm_so3(np.asarray(a) * th)
        Rp, Op = Rp @ Q, Q.T @ Op + np.asarray(a) * dth
        Rs.append(Rp)
        Oms.append(Op)
    return Rs, Oms


@register("SO(3)⁶ × R⁶")
def six_joint_arm():
    """Six-joint serial arm with geared motors, unconstrained, on SO(3)⁶ × R⁶: six links on
    SO(3) chained by spherical joints, and six motor rotors with spin angles ψ₁ … ψ₆.

    Link k has attitude Rₖ, mass mₖ, inertia Jₖ about its centre of mass, and goes from
    its joint pₖ to the next, ``pₖ₊₁ = pₖ + Rₖlₖ`` (``p₁ = 0``: link 1 is pinned at the
    origin), with its centre of mass at ``xₖ = pₖ + ½ Rₖlₖ``. Rotor k is mounted on the
    parent of joint k (link k − 1, the ground for k = 1) at pₖ and spins about the joint
    axis ``aₖ`` (a unit vector of the parent's frame) relative to it, so its angular
    velocity in the parent's frame is ``Ω_{k−1} + aₖψ̇ₖ`` (``Ω₀ = 0``); ``J_{rk}`` is its
    inertia, axisymmetric about ``aₖ``, and ``m_r`` the mass of each rotor (rotor 1 does
    not move). Then

    ``L = Σₖ [½ mₖ ẋₖ·ẋₖ + ½ Ωₖ·JₖΩₖ − mₖ g e₃·xₖ + ½ (Ω_{k−1} + aₖψ̇ₖ)·J_{rk}(Ω_{k−1} + aₖψ̇ₖ)]
    + Σ_{k≥2} [½ m_r ṗₖ·ṗₖ − m_r g e₃·pₖ]``.

    Inputs ``[τ₁, …, τ₆]``: the motor torque τₖ acts on rotor k about aₖ and, opposite, on
    its parent, ``δW = Σₖ τₖ (δψₖ + aₖ·η_{k−1}) − Σₖ τₖ aₖ·η_{k−1} = Σₖ τₖ δψₖ``.

    These are 24 coordinates. The hinges and gears of a real arm are constraints that are
    **not** part of the system; the user adds them (for example as rows of a KKT solve):
    hinge k, ``(R_{k−1}b)·(Rₖaₖ) = 0`` for the two unit directions b ⊥ aₖ (two rows; R₀ = I),
    and gear k, ``ψ̇ₖ = nₖ aₖ·(Ωₖ − Ω_{k−1})`` (one row), 18 rows that leave 6 degrees of
    freedom. The motor torques then reach the links only through the gear rows'
    multipliers. ``x0`` satisfies these constraints with the ratios ``ARM_GEAR_RATIOS``
    at the joint angles ``ARM_X0_ANGLES`` (``arm_forward_kinematics``): the straight arm
    upright, turning about the vertical, which is a steady motion of the unconstrained
    system too. From a bent pose the unconstrained chain topples under gravity and its
    light wrist links whip, which needs a time step of about 2.5e-4 s to keep the energy
    to 1e-7 over 1 s (``simulate``'s default 1e-3 s keeps it to about 1e-4). A test checks
    each link's equation against the Newton–Euler equations of that rigid body.

    Defaults (``ARM_AXES``, ``ARM_LINKS``, ``ARM_MASS``): joint axes e₃, e₂, e₂, e₂, e₃, e₁;
    links 0.16, 0.45, 0.40, 0.10, 0.10 and 0.12 m along their body e₃, 4, 6, 4, 1.5, 1.2
    and 1.8 kg (the last with a 1 kg payload), each a uniform box 0.08 m square in
    section; rotors of 0.4 kg with ``J_r = diag`` of 4e-5 kg m² about the axis and 2e-5
    across.

    Scene: each link is a box from its joint (placed with the parameters, drawn with its
    default length); each rotor is a cylinder at its joint on the parent, its disc normal
    along the default axis (a cylinder's axis is a fixed body axis), and it does not turn
    with ψₖ (no sine or cosine to build its attitude; it is axisymmetric); the base plate
    is drawn only, the payload is a sphere at the tool point, which leaves a trace.
    """
    g = Scalar("g", attr=["Constant"])
    e3 = _cvec("e3")
    n = len(ARM_AXES)
    R = [SO3(f"R_{{{k}}}") for k in range(1, n + 1)]
    Om = [r.get_tangent_vector() for r in R]
    psi = [Scalar(f"\\psi_{{{k}}}") for k in range(1, n + 1)]
    tau = [Scalar(f"\\tau_{{{k}}}") for k in range(1, n + 1)]
    mr = Scalar("m_{r}", attr=["Constant"])
    Jr = [_inertia(f"J_{{r{k}}}") for k in range(1, n + 1)]
    a = [_cvec(f"a_{{{k}}}", "UnitNorm") for k in range(1, n + 1)]
    ms = [Scalar(f"m_{{{k}}}", attr=["Constant"]) for k in range(1, n + 1)]
    Js = [_inertia(f"J_{{{k}}}") for k in range(1, n + 1)]
    ls = [_cvec(f"l_{{{k}}}") for k in range(1, n + 1)]
    L = None
    dW = None
    joint = [ZeroVector]
    for k in range(n):
        com = joint[k] + R[k] * ls[k] * HALF
        v = com.t_diff()
        term = (
            HALF * ms[k] * Dot(v, v) + HALF * Dot(Om[k], Js[k] * Om[k]) - ms[k] * g * Dot(e3, com)
        )
        w_r = a[k] * psi[k].t_diff() if k == 0 else Om[k - 1] + a[k] * psi[k].t_diff()
        term = term + HALF * Dot(w_r, Jr[k] * w_r)
        if k > 0:
            vr = joint[k].t_diff()
            term = term + HALF * mr * Dot(vr, vr) - mr * g * Dot(e3, joint[k])
        L = term if L is None else L + term
        joint.append(joint[k] + R[k] * ls[k])
        t = tau[k] * psi[k].delta()
        dW = t if dW is None else dW + t

    m_rot, j_spin, j_trans = _ARM_ROTOR
    params: dict = {"g": 9.81, "e3": E3, "m_{r}": m_rot}
    for k in range(n):
        length = float(np.linalg.norm(ARM_LINKS[k]))
        params[f"m_{{{k + 1}}}"] = ARM_MASS[k]
        params[f"J_{{{k + 1}}}"] = box_inertia(ARM_MASS[k], 0.08, 0.08, length)
        params[f"l_{{{k + 1}}}"] = np.array(ARM_LINKS[k])
        params[f"a_{{{k + 1}}}"] = np.array(ARM_AXES[k])
        ax = np.asarray(ARM_AXES[k])
        params[f"J_{{r{k + 1}}}"] = j_trans * np.eye(3) + (j_spin - j_trans) * np.outer(ax, ax)

    Rs, Oms = arm_forward_kinematics(ARM_X0_ANGLES, ARM_X0_RATES)
    x0: dict = {}
    for k in range(n):
        x0[f"R_{k + 1}"] = Rs[k]
        x0[f"Omega_R_{k + 1}"] = Oms[k]
        x0[f"psi_{k + 1}"] = ARM_GEAR_RATIOS[k] * ARM_X0_ANGLES[k]
        x0[f"psi_{k + 1}_dot"] = ARM_GEAR_RATIOS[k] * ARM_X0_RATES[k]

    def scene(layout, s):
        from geomech.viz import Box, Cylinder, PointMass, RigidBody, Scene, Trace

        sc = Scene(layout)
        sc.add(
            RigidBody(I, ZeroVector, Box(0.3, 0.3, 0.02), offset=[0.0, 0.0, -0.01],
                      axes=False, color="#c8c8c8", name="base")
        )  # fmt: skip
        for k in range(n):
            length = float(np.linalg.norm(ARM_LINKS[k]))
            sc.add(
                RigidBody(R[k], joint[k], Box(0.08, 0.06, length), offset=ls[k] * HALF,
                          axes=k == n - 1, color=f"link{1 + k % 2}", name=f"link {k + 1}")
            )  # fmt: skip
            axis = "xyz"[int(np.argmax(np.abs(ARM_AXES[k])))]
            sc.add(
                RigidBody(I if k == 0 else R[k - 1], joint[k], Cylinder(0.05, 0.05, axis),
                          axes=False, color="rotor", name=f"rotor {k + 1}")
            )  # fmt: skip
        sc.add(PointMass(joint[n], radius=0.04, color="load", name="payload"))
        sc.add(Trace(joint[n], name="tool path"))
        return sc

    return make_system(
        "six_joint_arm",
        "SO(3)⁶ × R⁶",
        L,
        dW,
        SystemVariables(scalars=psi, matrices=R),
        tau,
        params,
        Reference(
            "check_eom",
            note="Six links on SO(3) chained by spherical joints and six motor rotors on R,"
            " unconstrained: the hinge (2 rows each) and gear (1 row each) constraints are"
            " added by the user, leaving 6 degrees of freedom.",
        ),
        x0=x0,
        symbols=dict(
            R=tuple(R),
            psi=tuple(psi),
            tau=tuple(tau),
            a=tuple(a),
            joints=tuple(joint[1:]),
            tool=joint[n],
        ),
        scene=scene,
    )


__all__ = [
    "humanoid_floating",
    "hand",
    "six_joint_arm",
    "box_inertia",
    "arm_forward_kinematics",
]
