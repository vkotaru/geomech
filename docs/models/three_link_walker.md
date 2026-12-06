# Three-link walker

The stance phase of a planar-gait biped with a torso, in three dimensions: the stance leg
pivots on a spherical joint at the stance foot (the origin), and the swing leg and the
torso hang from the hip by spherical joints. Unit vectors $q_1$ (stance foot to hip), $q_2$
(hip to swing foot) and $q_3$ (hip to torso mass) describe the links. Each leg has length
$l$ and mass $m$ at its midpoint; the hip is a point mass $m_H$ and the torso a point mass
$m_T$ at distance $L$ from the hip. The configuration manifold is
$S^2 \times S^2 \times S^2$ (6 degrees of freedom). The model, its Lagrangian and its inputs
are those of Bittner and Sreenath, *Symbolic computation of dynamics on smooth manifolds*
(WAFR 2016, Springer 2020), Table 3; as in the paper, the inputs $\tau_2$, $\tau_3$ enter as
$q_i \times \tau_i$ and have no reaction on the stance leg. The paper gives no parameter
values; the defaults are those of Grizzle, Abba and Plestan (IEEE TAC 2001), §IV-D
("Numerical Example", p. 58): $m = 5$, $m_H = 15$, $m_T = 10$ kg, leg length 1 m and
hip-to-torso distance 0.5 m. Library system
`three_link_walker`.

## Animation

One second unforced from the library's initial state: the stance leg 9° from the
vertical, the swing leg 17° from hanging and the torso 6° from upright, all turning. Nothing
holds the torso, which falls past the horizontal, while the stance leg tips from 9° to 14°.
Contact is not modelled. Drag to orbit; the full report (equations, standard form,
parameters) opens in a
<a href="../model-reports/three_link_walker.html">separate page</a>.

<iframe class="model-report" src="../model-reports/three_link_walker.html?view" title="Three-link walker, interactive report" loading="lazy" style="width:100%;height:560px;border:1px solid var(--color-background-border);border-radius:6px"></iframe>

| Symbol | Meaning | Space |
|---|---|---|
| $q_1$ | stance leg, foot to hip | $S^2$ |
| $q_2$ | swing leg, hip to foot | $S^2$ |
| $q_3$ | torso, hip to torso mass | $S^2$ |
| $\omega_{q_i}$ | angular velocity of link $i$, $\dot q_i = \omega_{q_i} \times q_i$ | $T_{q_i} S^2$ |
| $\xi_{q_i}$ | variation of $q_i$: $\delta q_i = \xi_{q_i} \times q_i$ | $T_{q_i} S^2$ |
| $\tau_2, \tau_3$ | the paper's inputs; their work is $\tau_i \cdot \delta q_i$ (the moment $q_i \times \tau_i$ on link $i$) | $\mathbb{R}^3$ |
| $m, m_H, m_T, l, L, g, e_3$ | leg mass, hip mass, torso mass, leg length, torso length, gravity, vertical unit vector | constants |

## Energy, Lagrangian and virtual work

<!-- model:energy -->
Kinetic energy (the terms of $L$ with a velocity):

$$
\begin{aligned}
T = {}& \frac{1}{2} m \left(\frac{1}{2} l \left(\omega_1 \times q_1\right) \cdot \frac{1}{2} l \left(\omega_1 \times q_1\right)\right) \\
& + \frac{1}{2} m_H \left(l \left(\omega_1 \times q_1\right) \cdot l \left(\omega_1 \times q_1\right)\right) \\
& + \frac{1}{2} m \left(\left(l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right) \cdot \left(l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right)\right) \\
& + \frac{1}{2} m_T \left(\left(l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right) \cdot \left(l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right)\right)
\end{aligned}
$$

Potential energy (the other terms, with the sign changed):

$$
\begin{aligned}
V = {}& m g \left(e_3 \cdot \frac{1}{2} l q_1\right) \\
& + m_H g \left(e_3 \cdot l q_1\right) \\
& + m g \left(e_3 \cdot \left(l q_1 + \frac{1}{2} l q_2\right)\right) \\
& + m_T g \left(e_3 \cdot \left(l q_1 + L q_3\right)\right)
\end{aligned}
$$

Lagrangian, $L = T - V$, as the library holds it:

$$
\begin{aligned}
L = {}& \frac{1}{2} m \left(\frac{1}{2} l \left(\omega_1 \times q_1\right) \cdot \frac{1}{2} l \left(\omega_1 \times q_1\right)\right) \\
& -m g \left(e_3 \cdot \frac{1}{2} l q_1\right) \\
& + \frac{1}{2} m_H \left(l \left(\omega_1 \times q_1\right) \cdot l \left(\omega_1 \times q_1\right)\right) \\
& -m_H g \left(e_3 \cdot l q_1\right) \\
& + \frac{1}{2} m \left(\left(l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right) \cdot \left(l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right)\right) \\
& -m g \left(e_3 \cdot \left(l q_1 + \frac{1}{2} l q_2\right)\right) \\
& + \frac{1}{2} m_T \left(\left(l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right) \cdot \left(l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_T g \left(e_3 \cdot \left(l q_1 + L q_3\right)\right)
\end{aligned}
$$

Virtual work of the inputs:

$$
\begin{aligned}
\delta W = {}& \tau_2 \cdot \xi_2 \times q_2 \\
& + \tau_3 \cdot \xi_3 \times q_3
\end{aligned}
$$
<!-- /model:energy -->

## Equations of motion

Derived by `compute_eom`. Each equation is $E = 0$ with
$E = -(\text{Euler–Lagrange}) + \text{forcing}$
([conventions](../conventions.md)); each equation holds on the tangent plane at its $q_i$.

<!-- model:eom -->
Coefficient of $\xi_1$, the equation of $q_1$:

$$
\begin{aligned}
0 = {}& -1.25 m l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -1.5 m g l \left(q_1 \times e_3\right) \\
& -m_H l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -l m_H g \left(q_1 \times e_3\right) \\
& -\frac{1}{2} m l l \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -\frac{1}{2} m l l \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \frac{1}{2} m l l \left(\omega_2 \cdot \omega_2\right) \left(q_1 \times q_2\right) \\
& + m l l \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -\frac{1}{2} m l l \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_T l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_T l L \left(\left(\omega_1 \times q_1\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_T l L \left(q_1 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_T l L \left(q_1 \times q_3\right) \\
& + 2 m_T l L \left(\omega_1 \times \left(q_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_T l L \left(q_1 \times \left(\omega_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l m_T g \left(q_1 \times e_3\right)
\end{aligned}
$$

Coefficient of $\xi_2$, the equation of $q_2$:

$$
\begin{aligned}
0 = {}& -\frac{1}{2} m l l \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -\frac{1}{2} m l l \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \frac{1}{2} m l l \left(\omega_1 \cdot \omega_1\right) \left(q_2 \times q_1\right) \\
& -0.25 m l l \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + m l l \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -\frac{1}{2} m l l \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -\frac{1}{2} m g l \left(q_2 \times e_3\right) \\
& + q_2 \times \tau_2
\end{aligned}
$$

Coefficient of $\xi_3$, the equation of $q_3$:

$$
\begin{aligned}
0 = {}& -m_T L l \left(\left(\omega_3 \times q_3\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_T L l \left(q_3 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_T L l \left(q_3 \times q_1\right) \\
& -m_T L L \left(q_3 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + 2 m_T L l \left(\omega_3 \times \left(q_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_T L l \left(q_3 \times \left(\omega_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -L m_T g \left(q_3 \times e_3\right) \\
& + q_3 \times \tau_3
\end{aligned}
$$
<!-- /model:eom -->

`tests/test_systems_papers.py` checks these equations against the stance dynamics printed
in the paper's Table 3. The paper's printed kinetic energy has two slips that its equations
of motion do not carry: the torso term reads $\tfrac{m_T}{2}(l L \dot q_1 + L^2 \dot q_2)\cdot\dot q_3$
where the torso's kinetic energy $\tfrac{m_T}{2}\lvert l \dot q_1 + L \dot q_3\rvert^2$ gives
$\tfrac{m_T}{2}(2 l L \dot q_1 + L^2 \dot q_3)\cdot\dot q_3$, and the potential energy writes $m_H l$ for
$m_H g l$ (and drops a $+$ before $\tfrac{m}{2} g l\, q_2 \cdot e_3$).

## Code

```python
from geomech import S2, Cross, Dot, Scalar, SystemVariables, Vector, compute_eom
from geomech import getScalars

half = Scalar("0.5", value=0.5, attr=["Constant"])
q1, q2, q3 = S2("q1"), S2("q2"), S2("q3")
xi2, xi3 = q2.get_variation_vector(), q3.get_variation_vector()
m, mH, mT, g, l, Lt = getScalars("m m_H m_T g l L", attr=["Constant"])
e3 = Vector("e3", attr=["Constant"])
tau2, tau3 = Vector("\\tau_2"), Vector("\\tau_3")

xH = q1 * l  # the hip
x1 = q1 * l * half  # stance leg mass
x2 = xH + q2 * l * half  # swing leg mass
xT = xH + q3 * Lt  # torso mass
L = None
for mass, x in ((m, x1), (mH, xH), (m, x2), (mT, xT)):
    v = x.t_diff()
    term = half * mass * Dot(v, v) - mass * g * Dot(e3, x)
    L = term if L is None else L + term
dW = Dot(tau2, Cross(xi2, q2)) + Dot(tau3, Cross(xi3, q3))
eom = compute_eom(L, dW, SystemVariables(vectors=[q1, q2, q3]))
```

The same model is `geomech.systems.get("three_link_walker")`, with default parameters, a
default initial state and the 3-D scene used above.

## Checks

<!-- model:checks -->
| Check | Result |
|---|---|
| `check_eom`: the equations against a numeric Euler–Lagrange evaluation at random states | below $10^{-6}$ |
| Energy $H = T + V$, 1 s unforced from the animation's initial state, RKMK4 with the default step: $\max_t \lvert H(t) - H(0) \rvert$ | below $10^{-7}$, with $H(0) = 348$ |
| Closed form | none compared; the equations are verified numerically (`check_eom`) |
<!-- /model:checks -->
