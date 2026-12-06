# Quadrotor with a load on a pulley

The [elastic load](quadrotor_elastic_load.md) with the spring replaced by a pulley: the
cable is wound on a pulley of radius $r$ and moment of inertia $I_p$ about its shaft $e_p$
(fixed in the body frame), driven by a torque $\tau$, so the cable length $l$ is a
configuration variable and the pulley turns at $\dot l / r$. With $r$ small next to $l$ the
quadrotor is at $x_Q = x_L - l q$. The pulley torque does the work $\tau\, \delta l / r$ and
its reaction $-\tau e_p$ acts on the quadrotor. The configuration manifold is
$\mathbb{R}^3 \times SO(3) \times \mathbb{R} \times S^2$ (9 degrees of freedom, 5 inputs).
The model and the default parameters (§V) are those of Zeng, Kotaru and Sreenath,
*Geometric control and differential flatness of a quadrotor UAV with load suspended from a
pulley*, ACC 2019. The parameter `1/r` is the inverse radius (the library has no symbolic
division). Library system `quadrotor_pulley_load`.

## Animation

Six seconds with constant thrust equal to the total weight, the pulley torque
$\tau = -r m_L g$ that holds a load hanging at rest (the paper's eq. 16) and the moment
$M = \tau e_p$ that cancels the pulley's reaction: open loop, with no controller. The
quadrotor starts level and stays level; the load starts 29° off the vertical with the cable
1 m long and paying out at 0.1 m/s. The held torque balances the tension only while the
load hangs still, so as the load swings the cable pays out, to 3.7 m after six seconds.
Drag to orbit; the full report (equations, standard form, parameters) opens in a
<a href="../model-reports/quadrotor_pulley_load.html">separate page</a>.

<iframe class="model-report" src="../model-reports/quadrotor_pulley_load.html?view" title="Quadrotor with a load on a pulley, interactive report" loading="lazy" style="width:100%;height:560px;border:1px solid var(--color-background-border);border-radius:6px"></iframe>

| Symbol | Meaning | Space |
|---|---|---|
| $l$ | cable length | $\mathbb{R}$ |
| $\dot l$ | rate of change of the cable length | $\mathbb{R}$ |
| $\delta l$ | variation of $l$ | $\mathbb{R}$ |
| $x_L$ | position of the load | $\mathbb{R}^3$ |
| $\dot x_L$ | velocity of the load | $\mathbb{R}^3$ |
| $\delta x_L$ | variation of $x_L$ | $\mathbb{R}^3$ |
| $q$ | cable direction, quadrotor to load | $S^2$ |
| $\omega_{q}$ | angular velocity of the cable, $\dot q = \omega_{q} \times q$, $q \cdot \omega_{q} = 0$ | $T_q S^2$ |
| $\xi_{q}$ | variation of $q$: $\delta q = \xi_{q} \times q$ | $T_q S^2$ |
| $R$ | attitude of the quadrotor, body frame to inertial frame | $SO(3)$ |
| $\Omega_{R}$ | body angular velocity, $\dot R = R \widehat{\Omega_{R}}$ | $\mathbb{R}^3$ |
| $\eta_{R}$ | variation of $R$: $\delta R = R \widehat{\eta_{R}}$ | $\mathbb{R}^3$ |
| $f$ | thrust along $R e_3$ | $\mathbb{R}$ |
| $M$ | moment, body frame | $\mathbb{R}^3$ |
| $\tau$ | pulley torque; a positive $\tau$ pays the cable out | $\mathbb{R}$ |
| $m_Q, J, m_L, I_p, 1/r, e_p, g, e_3$ | quadrotor mass and inertia, load mass, pulley inertia, inverse pulley radius, pulley shaft (body frame), gravity, vertical unit vector | constants |

## Energy, Lagrangian and virtual work

<!-- model:energy -->
Kinetic energy (the terms of $L$ with a velocity):

$$
\begin{aligned}
T = {}& \frac{1}{2} m_Q \left(\left(\dot{x_L} -\left(l \left(\omega_{q} \times q\right) + \dot{l} q\right)\right) \cdot \left(\dot{x_L} -\left(l \left(\omega_{q} \times q\right) + \dot{l} q\right)\right)\right) \\
& + \frac{1}{2} m_L \left(\dot{x_L} \cdot \dot{x_L}\right) \\
& + \frac{1}{2} \left(\Omega_{R} \cdot J \Omega_{R}\right) \\
& + \frac{1}{2} I_p 1/r 1/r \dot{l} \dot{l}
\end{aligned}
$$

Potential energy (the other terms, with the sign changed):

$$
\begin{aligned}
V = {}& m_Q g \left(e_3 \cdot \left(x_L -l q\right)\right) \\
& + m_L g \left(e_3 \cdot x_L\right)
\end{aligned}
$$

Lagrangian, $L = T - V$, as the library holds it:

$$
\begin{aligned}
L = {}& \frac{1}{2} m_Q \left(\left(\dot{x_L} -\left(l \left(\omega_{q} \times q\right) + \dot{l} q\right)\right) \cdot \left(\dot{x_L} -\left(l \left(\omega_{q} \times q\right) + \dot{l} q\right)\right)\right) \\
& + \frac{1}{2} m_L \left(\dot{x_L} \cdot \dot{x_L}\right) \\
& + \frac{1}{2} \left(\Omega_{R} \cdot J \Omega_{R}\right) \\
& + \frac{1}{2} I_p 1/r 1/r \dot{l} \dot{l} \\
& -m_Q g \left(e_3 \cdot \left(x_L -l q\right)\right) \\
& -m_L g \left(e_3 \cdot x_L\right)
\end{aligned}
$$

Virtual work of the inputs:

$$
\begin{aligned}
\delta W = {}& \left(\delta x_L -\delta l q -l \left(\xi_{q} \times q\right)\right) \cdot f R e_3 \\
& + \eta_{R} \cdot \left(M -\tau e_p\right) \\
& + \tau 1/r \delta l
\end{aligned}
$$
<!-- /model:energy -->

## Equations of motion

Derived by `compute_eom`. Each equation is $E = 0$ with
$E = -(\text{Euler–Lagrange}) + \text{forcing}$
([conventions](../conventions.md)); the $R$ equation is in the body frame and the $q$
equation holds on the tangent plane at $q$.

<!-- model:eom -->
Coefficient of $\delta l$, the equation of $l$:

$$
\begin{aligned}
0 = {}& m_Q l \left(\omega_{q} \times q \cdot \omega_{q} \times q\right) \\
& + m_Q \left(q \cdot \ddot{x_L}\right) \\
& -m_Q \ddot{l} \\
& -I_p 1/r 1/r \ddot{l} \\
& + m_Q g \left(e_3 \cdot q\right) \\
& -f \left(q \cdot R e_3\right) \\
& + \tau 1/r
\end{aligned}
$$

Coefficient of $\delta x_L$, the equation of $x_L$:

$$
\begin{aligned}
0 = {}& -m_Q \ddot{x_L} \\
& + m_Q l \left(\dot{\omega_{q}} \times q\right) \\
& -\left(\omega_{q} \cdot \omega_{q}\right) m_Q l q \\
& + 2 m_Q \dot{l} \left(\omega_{q} \times q\right) \\
& + m_Q \ddot{l} q \\
& -m_L \ddot{x_L} \\
& -m_Q g e_3 \\
& -m_L g e_3 \\
& + f R e_3
\end{aligned}
$$

Coefficient of $\xi_{q}$, the equation of $q$:

$$
\begin{aligned}
0 = {}& m_Q l \left(\left(\omega_{q} \times q\right) \times \dot{x_L}\right) \\
& + m_Q l \left(q \times \ddot{x_L}\right) \\
& -m_Q l l \left(q \times \left(\dot{\omega_{q}} \times q\right)\right) \\
& -2 m_Q l \dot{l} \omega_{q} \\
& -2 m_Q l \left(\omega_{q} \times \left(q \times \dot{x_L}\right)\right) \\
& + m_Q l \left(q \times \left(\omega_{q} \times \dot{x_L}\right)\right) \\
& + m_Q g l \left(q \times e_3\right) \\
& -l f \left(q \times \left(R e_3\right)\right)
\end{aligned}
$$

Coefficient of $\eta_{R}$, the equation of $R$:

$$
\begin{aligned}
0 = {}& -J \dot{\Omega_{R}} \\
& -\Omega_{R} \times \left(J \Omega_{R}\right) \\
& + M \\
& -\tau e_p
\end{aligned}
$$
<!-- /model:eom -->

`tests/test_systems_papers.py` checks these equations against the paper's eqs. 8 and
10–13: at random states the accelerations that the paper's equations give satisfy every
equation above. (The "Closed form" row of the checks below lists the closed forms
of Lee et al. only.)

## Code

```python
from geomech import S2, SO3, Cross, Dot, Matrix, Scalar, SystemVariables, Vector, compute_eom
from geomech import getScalars

half = Scalar("0.5", value=0.5, attr=["Constant"])
mQ, mL, g, Ip = getScalars("m_Q m_L g I_p", attr=["Constant"])
inv_r = Scalar("1/r", attr=["Constant"])  # the inverse pulley radius
J = Matrix("J", attr=["Constant", "SymmetricMatrix"])
e3 = Vector("e3", attr=["Constant"])
ep = Vector("e_p", attr=["Constant"])  # the pulley shaft, body frame
l = Scalar("l")  # the cable length is a configuration variable
xL, q, R = Vector("x_L"), S2("q"), SO3("R")
xi, Om, eta = q.get_variation_vector(), R.get_tangent_vector(), R.get_variation_vector()
f, M, tau = Scalar("f"), Vector("M"), Scalar("\\tau")

xQ = xL - q * l
vQ, vL, ldot = xQ.t_diff(), xL.t_diff(), l.t_diff()
L = (
    half * mQ * Dot(vQ, vQ)
    + half * mL * Dot(vL, vL)
    + half * Dot(Om, J * Om)
    + half * Ip * inv_r * inv_r * ldot * ldot
    - mQ * g * Dot(e3, xQ)
    - mL * g * Dot(e3, xL)
)
dW = (
    Dot(xL.delta() - q * l.delta() - Cross(xi, q) * l, (R * e3) * f)
    + Dot(eta, M - ep * tau)
    + tau * inv_r * l.delta()
)
eom = compute_eom(L, dW, SystemVariables(scalars=[l], vectors=[xL, q], matrices=[R]))
```

The same model is `geomech.systems.get("quadrotor_pulley_load")`, with default
parameters, a default initial state and the 3-D scene used above.

## Checks

<!-- model:checks -->
| Check | Result |
|---|---|
| `check_eom`: the equations against a numeric Euler–Lagrange evaluation at random states | below $10^{-5}$ |
| Energy $H = T + V$, 6 s unforced from the animation's initial state, RKMK4 with the default step: $\max_t \lvert H(t) - H(0) \rvert$ | below $10^{-10}$, with $H(0) = 7.65$ |
| Closed form | none compared; the equations are verified numerically (`check_eom`) |
<!-- /model:checks -->
