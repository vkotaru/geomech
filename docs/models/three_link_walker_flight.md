# Three-link walker in flight

The [three-link walker](three_link_walker.md) with the stance foot released: the foot is
at $x \in \mathbb{R}^3$ (the paper's figure), the hip at $x + l q_1$, and the four point
masses (two legs, hip, torso) are those of the stance model. The configuration manifold is
$\mathbb{R}^3 \times S^2 \times S^2 \times S^2$ (9 degrees of freedom). The inputs
$\tau_2$, $\tau_3$ act on the swing leg and the torso as in the stance model ($q_i \times
\tau_i$); nothing acts on $x$, so the walker falls freely and has no equilibrium. The model
is the flight phase of Bittner and Sreenath, *Symbolic computation of dynamics on smooth
manifolds* (WAFR 2016, Springer 2020), Table 3, with the parameters of Grizzle, Abba and
Plestan (IEEE TAC 2001), §IV-D. Library system `three_link_walker_flight`.

## Animation

0.6 seconds unforced: the walker is thrown up and forward (foot 0.2 m above the ground,
moving at 1 m/s forward and 3 m/s up) with the links of the stance model's initial state.
The centre of mass follows a parabola (the hip rises to 1.67 m) while the links turn about
it. Drag to orbit; the full report (equations, standard form, parameters) opens in a
<a href="../model-reports/three_link_walker_flight.html">separate page</a>.

<iframe class="model-report" src="../model-reports/three_link_walker_flight.html?view" title="Three-link walker in flight, interactive report" loading="lazy" style="width:100%;height:560px;border:1px solid var(--color-background-border);border-radius:6px"></iframe>

| Symbol | Meaning | Space |
|---|---|---|
| $x$ | position of the stance foot | $\mathbb{R}^3$ |
| $\dot x$, $\delta x$ | its velocity and variation | $\mathbb{R}^3$ |
| $q_1$ | stance leg, foot to hip | $S^2$ |
| $q_2$ | swing leg, hip to foot | $S^2$ |
| $q_3$ | torso, hip to torso mass | $S^2$ |
| $\omega_{q_i}$ | angular velocity of link $i$, $\dot q_i = \omega_{q_i} \times q_i$ | $T_{q_i} S^2$ |
| $\xi_{q_i}$ | variation of $q_i$: $\delta q_i = \xi_{q_i} \times q_i$ | $T_{q_i} S^2$ |
| $\tau_2, \tau_3$ | the paper's inputs; their work is $\tau_i \cdot \delta q_i$ | $\mathbb{R}^3$ |
| $m, m_H, m_T, l, L, g, e_3$ | leg mass, hip mass, torso mass, leg length, torso length, gravity, vertical unit vector | constants |

## Energy, Lagrangian and virtual work

<!-- model:energy -->
Kinetic energy (the terms of $L$ with a velocity):

$$
\begin{aligned}
T = {}& \frac{1}{2} m \left(\left(\dot{x} + \frac{1}{2} l \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x} + \frac{1}{2} l \left(\omega_1 \times q_1\right)\right)\right) \\
& + \frac{1}{2} m_H \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right)\right)\right) \\
& + \frac{1}{2} m \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right)\right) \\
& + \frac{1}{2} m_T \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right)\right)
\end{aligned}
$$

Potential energy (the other terms, with the sign changed):

$$
\begin{aligned}
V = {}& m g \left(e_3 \cdot \left(x + \frac{1}{2} l q_1\right)\right) \\
& + m_H g \left(e_3 \cdot \left(x + l q_1\right)\right) \\
& + m g \left(e_3 \cdot \left(x + l q_1 + \frac{1}{2} l q_2\right)\right) \\
& + m_T g \left(e_3 \cdot \left(x + l q_1 + L q_3\right)\right)
\end{aligned}
$$

Lagrangian, $L = T - V$, as the library holds it:

$$
\begin{aligned}
L = {}& \frac{1}{2} m \left(\left(\dot{x} + \frac{1}{2} l \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x} + \frac{1}{2} l \left(\omega_1 \times q_1\right)\right)\right) \\
& -m g \left(e_3 \cdot \left(x + \frac{1}{2} l q_1\right)\right) \\
& + \frac{1}{2} m_H \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_H g \left(e_3 \cdot \left(x + l q_1\right)\right) \\
& + \frac{1}{2} m \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right) + \frac{1}{2} l \left(\omega_2 \times q_2\right)\right)\right) \\
& -m g \left(e_3 \cdot \left(x + l q_1 + \frac{1}{2} l q_2\right)\right) \\
& + \frac{1}{2} m_T \left(\left(\dot{x} + l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right) \cdot \left(\dot{x} + l \left(\omega_1 \times q_1\right) + L \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_T g \left(e_3 \cdot \left(x + l q_1 + L q_3\right)\right)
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
([conventions](../conventions.md)); each link equation holds on the tangent plane at its
$q_i$.

<!-- model:eom -->
<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\delta x\)</span>, the equation of <span class="math notranslate nohighlight">\(x\)</span> (16 terms)</summary>

$$
\begin{aligned}
0 = {}& -2 m \ddot{x} \\
& -1.5 m l \left(\dot{\omega_1} \times q_1\right) \\
& + 1.5 m l \left(\omega_1 \cdot \omega_1\right) q_1 \\
& -2 m g e_3 \\
& -m_H \ddot{x} \\
& -m_H l \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_H l q_1 \\
& -m_H g e_3 \\
& -\frac{1}{2} m l \left(\dot{\omega_2} \times q_2\right) \\
& + \frac{1}{2} m l \left(\omega_2 \cdot \omega_2\right) q_2 \\
& -m_T \ddot{x} \\
& -m_T l \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_T l q_1 \\
& -m_T L \left(\dot{\omega_3} \times q_3\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_T L q_3 \\
& -m_T g e_3
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_1\)</span>, the equation of <span class="math notranslate nohighlight">\(q_1\)</span> (28 terms)</summary>

$$
\begin{aligned}
0 = {}& -1.5 m l \left(\left(\omega_1 \times q_1\right) \times \dot{x}\right) \\
& -1.5 m l \left(q_1 \times \ddot{x}\right) \\
& -1.25 m l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + 3 m l \left(\omega_1 \times \left(q_1 \times \dot{x}\right)\right) \\
& -1.5 m l \left(q_1 \times \left(\omega_1 \times \dot{x}\right)\right) \\
& -1.5 m g l \left(q_1 \times e_3\right) \\
& -m_H l \left(\left(\omega_1 \times q_1\right) \times \dot{x}\right) \\
& -m_H l \left(q_1 \times \ddot{x}\right) \\
& -m_H l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + 2 m_H l \left(\omega_1 \times \left(q_1 \times \dot{x}\right)\right) \\
& -m_H l \left(q_1 \times \left(\omega_1 \times \dot{x}\right)\right) \\
& -l m_H g \left(q_1 \times e_3\right) \\
& -\frac{1}{2} m l l \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -\frac{1}{2} m l l \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \frac{1}{2} m l l \left(\omega_2 \cdot \omega_2\right) \left(q_1 \times q_2\right) \\
& + m l l \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -\frac{1}{2} m l l \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_T l \left(\left(\omega_1 \times q_1\right) \times \dot{x}\right) \\
& -m_T l \left(q_1 \times \ddot{x}\right) \\
& -m_T l l \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_T l L \left(\left(\omega_1 \times q_1\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_T l L \left(q_1 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_T l L \left(q_1 \times q_3\right) \\
& + 2 m_T l \left(\omega_1 \times \left(q_1 \times \dot{x}\right)\right) \\
& + 2 m_T l L \left(\omega_1 \times \left(q_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_T l \left(q_1 \times \left(\omega_1 \times \dot{x}\right)\right) \\
& -m_T l L \left(q_1 \times \left(\omega_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l m_T g \left(q_1 \times e_3\right)
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_2\)</span>, the equation of <span class="math notranslate nohighlight">\(q_2\)</span> (12 terms)</summary>

$$
\begin{aligned}
0 = {}& -\frac{1}{2} m l \left(\left(\omega_2 \times q_2\right) \times \dot{x}\right) \\
& -\frac{1}{2} m l \left(q_2 \times \ddot{x}\right) \\
& -\frac{1}{2} m l l \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -\frac{1}{2} m l l \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \frac{1}{2} m l l \left(\omega_1 \cdot \omega_1\right) \left(q_2 \times q_1\right) \\
& -0.25 m l l \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + m l \left(\omega_2 \times \left(q_2 \times \dot{x}\right)\right) \\
& + m l l \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -\frac{1}{2} m l \left(q_2 \times \left(\omega_2 \times \dot{x}\right)\right) \\
& -\frac{1}{2} m l l \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -\frac{1}{2} m g l \left(q_2 \times e_3\right) \\
& + q_2 \times \tau_2
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_3\)</span>, the equation of <span class="math notranslate nohighlight">\(q_3\)</span> (12 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_T L \left(\left(\omega_3 \times q_3\right) \times \dot{x}\right) \\
& -m_T L \left(q_3 \times \ddot{x}\right) \\
& -m_T L l \left(\left(\omega_3 \times q_3\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_T L l \left(q_3 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_T L l \left(q_3 \times q_1\right) \\
& -m_T L L \left(q_3 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + 2 m_T L \left(\omega_3 \times \left(q_3 \times \dot{x}\right)\right) \\
& + 2 m_T L l \left(\omega_3 \times \left(q_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_T L \left(q_3 \times \left(\omega_3 \times \dot{x}\right)\right) \\
& -m_T L l \left(q_3 \times \left(\omega_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -L m_T g \left(q_3 \times e_3\right) \\
& + q_3 \times \tau_3
\end{aligned}
$$

</details>
<!-- /model:eom -->

`tests/test_systems_papers.py` compares these equations with the flight row of the
paper's Table 3. The terms in $\ddot q_i$ and gravity of the link equations agree as
printed; the coupling to the foot acceleration $\ddot x$ and the $x$ equation do not. As
printed, the row is not the Euler–Lagrange equations of any Lagrangian of these bodies: the
gravity term of the $x$ equation is $(2m + m_h + 2m_t) g e_3$ instead of the total weight
$(2m + m_h + m_t) g e_3$, and the coupling is not symmetric. The coefficients derived from
the bodies, with $x$ the stance foot, are:

| Term | Printed | From the bodies |
|---|---|---|
| $q_1$ equation, $\ddot x$ | $(\tfrac74 m + m_h + 2m_t)\, l$ | $(\tfrac32 m + m_h + m_t)\, l$ |
| $q_2$ equation, $\ddot x$ | $\tfrac34 m l$ | $\tfrac12 m l$ |
| $q_3$ equation, $\ddot x$ | $2 m_t L$ | $m_t L$ |
| $x$ equation, $\ddot q_1$ | $(\tfrac74 m + m_h + 2m_t)\, l$ | $(\tfrac32 m + m_h + m_t)\, l$ |
| $x$ equation, $\ddot q_2$ | $\tfrac34 m l + \tfrac12 m_t L$ | $\tfrac12 m l$ |
| $x$ equation, $\ddot q_3$ | $\tfrac32 m_t L$ | $m_t L$ |
| $x$ equation, $\ddot x$ | $\tfrac52 m + m_h + 4m_t$ | $2m + m_h + m_t$ |
| $x$ equation, $g e_3$ | $2m + m_h + 2m_t$ | $2m + m_h + m_t$ |

The same row also gives 10 degrees of freedom for $S^2 \times S^2 \times S^2 \times
\mathbb{R}^3$, which has 9.

## Code

```python
from geomech import S2, Cross, Dot, Scalar, SystemVariables, Vector, compute_eom
from geomech import getScalars

half = Scalar("0.5", value=0.5, attr=["Constant"])
x = Vector("x")  # the stance foot
q1, q2, q3 = S2("q1"), S2("q2"), S2("q3")
xi2, xi3 = q2.get_variation_vector(), q3.get_variation_vector()
m, mH, mT, g, l, Lt = getScalars("m m_H m_T g l L", attr=["Constant"])
e3 = Vector("e3", attr=["Constant"])
tau2, tau3 = Vector("\\tau_2"), Vector("\\tau_3")

xH = x + q1 * l  # the hip
x1 = x + q1 * l * half  # stance leg mass
x2 = xH + q2 * l * half  # swing leg mass
xT = xH + q3 * Lt  # torso mass
L = None
for mass, p in ((m, x1), (mH, xH), (m, x2), (mT, xT)):
    v = p.t_diff()
    term = half * mass * Dot(v, v) - mass * g * Dot(e3, p)
    L = term if L is None else L + term
dW = Dot(tau2, Cross(xi2, q2)) + Dot(tau3, Cross(xi3, q3))
eom = compute_eom(L, dW, SystemVariables(vectors=[x, q1, q2, q3]))
```

The same model is `geomech.systems.get("three_link_walker_flight")`, with default
parameters, a default initial state and the 3-D scene used above.

## Checks

<!-- model:checks -->
| Check | Result |
|---|---|
| `check_eom`: the equations against a numeric Euler–Lagrange evaluation at random states | below $10^{-6}$ |
| Energy $H = T + V$, 0.6 s unforced from the animation's initial state, RKMK4 with the default step: $\max_t \lvert H(t) - H(0) \rvert$ | below $10^{-10}$, with $H(0) = 578$ |
| Closed form | none compared; the equations are verified numerically (`check_eom`) |
<!-- /model:checks -->
