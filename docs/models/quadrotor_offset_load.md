# Quadrotor with a load hung from an offset

The [suspended load](quadrotor_suspended_load.md) with the cable attached at a point $S$
offset from the quadrotor's centre of mass by $r$, fixed in the body frame: the cable
direction $q \in S^2$ points from $S$ to the load and $x_Q = x_L - l q - R r$. The thrust
acts at the centre of mass $x_Q$; the cable force acts at $S$, so it exerts a moment on the
quadrotor and couples the attitude to the load. The configuration manifold is
$\mathbb{R}^3 \times SO(3) \times S^2$ (8 degrees of freedom, 4 inputs). The model and the
default parameters (Table II) are those of Zeng and Sreenath, *Geometric control of a
quadrotor with a load suspended from an offset*, ACC 2019; with $r = 0$ it is the
suspended load. Library system `quadrotor_offset_load`.

## Animation

One second with constant thrust equal to the total weight and the constant moment
$M = m_L g\, r \times e_3$ that balances the load's weight about the centre of mass when the
load hangs straight down: open loop, with no controller. The quadrotor starts level and not
rotating; the load and cable keep the library's initial state (29° off the vertical). As
the load swings the cable's moment changes, and the open-loop attitude is unstable: within
the second the quadrotor tilts by 32°. Drag to orbit; the full report (equations, standard
form, parameters) opens in a
<a href="../model-reports/quadrotor_offset_load.html">separate page</a>.

<iframe class="model-report" src="../model-reports/quadrotor_offset_load.html?view" title="Quadrotor with a load hung from an offset, interactive report" loading="lazy" style="width:100%;height:560px;border:1px solid var(--color-background-border);border-radius:6px"></iframe>

| Symbol | Meaning | Space |
|---|---|---|
| $x_L$ | position of the load | $\mathbb{R}^3$ |
| $\dot x_L$ | velocity of the load | $\mathbb{R}^3$ |
| $\delta x_L$ | variation of $x_L$ | $\mathbb{R}^3$ |
| $q$ | cable direction, suspension point to load | $S^2$ |
| $\omega_{q}$ | angular velocity of the cable, $\dot q = \omega_{q} \times q$, $q \cdot \omega_{q} = 0$ | $T_q S^2$ |
| $\xi_{q}$ | variation of $q$: $\delta q = \xi_{q} \times q$ | $T_q S^2$ |
| $R$ | attitude of the quadrotor, body frame to inertial frame | $SO(3)$ |
| $\Omega_{R}$ | body angular velocity, $\dot R = R \widehat{\Omega_{R}}$ | $\mathbb{R}^3$ |
| $\eta_{R}$ | variation of $R$: $\delta R = R \widehat{\eta_{R}}$ | $\mathbb{R}^3$ |
| $f$ | thrust along $R e_3$, at the centre of mass | $\mathbb{R}$ |
| $M$ | moment, body frame | $\mathbb{R}^3$ |
| $m_Q, J, m_L, l, r, g, e_3$ | quadrotor mass and inertia, load mass, cable length, offset of the suspension point (body frame), gravity, vertical unit vector | constants |

## Energy, Lagrangian and virtual work

<!-- model:energy -->
Kinetic energy (the terms of $L$ with a velocity):

$$
\begin{aligned}
T = {}& \frac{1}{2} m_Q \left(\left(\dot{x_L} -l \left(\omega_{q} \times q\right) -R \widehat{\Omega_{R}} r\right) \cdot \left(\dot{x_L} -l \left(\omega_{q} \times q\right) -R \widehat{\Omega_{R}} r\right)\right) \\
& + \frac{1}{2} \left(\Omega_{R} \cdot J \Omega_{R}\right) \\
& + \frac{1}{2} m_L \left(\dot{x_L} \cdot \dot{x_L}\right)
\end{aligned}
$$

Potential energy (the other terms, with the sign changed):

$$
\begin{aligned}
V = {}& m_Q g \left(e_3 \cdot \left(x_L -l q -R r\right)\right) \\
& + m_L g \left(e_3 \cdot x_L\right)
\end{aligned}
$$

Lagrangian, $L = T - V$, as the library holds it:

$$
\begin{aligned}
L = {}& \frac{1}{2} m_Q \left(\left(\dot{x_L} -l \left(\omega_{q} \times q\right) -R \widehat{\Omega_{R}} r\right) \cdot \left(\dot{x_L} -l \left(\omega_{q} \times q\right) -R \widehat{\Omega_{R}} r\right)\right) \\
& + \frac{1}{2} \left(\Omega_{R} \cdot J \Omega_{R}\right) \\
& + \frac{1}{2} m_L \left(\dot{x_L} \cdot \dot{x_L}\right) \\
& -m_Q g \left(e_3 \cdot \left(x_L -l q -R r\right)\right) \\
& -m_L g \left(e_3 \cdot x_L\right)
\end{aligned}
$$

Virtual work of the inputs:

$$
\begin{aligned}
\delta W = {}& \left(\delta x_L -l \left(\xi_{q} \times q\right) -R \widehat{\eta_{R}} r\right) \cdot f R e_3 \\
& + \eta_{R} \cdot M
\end{aligned}
$$
<!-- /model:energy -->

## Equations of motion

Derived by `compute_eom`. Each equation is $E = 0$ with
$E = -(\text{Euler–Lagrange}) + \text{forcing}$
([conventions](../conventions.md)); the $R$ equation is in the body frame and the $q$
equation holds on the tangent plane at $q$.

<!-- model:eom -->
Coefficient of $\delta x_L$, the equation of $x_L$:

$$
\begin{aligned}
0 = {}& -m_Q \ddot{x_L} \\
& + m_Q l \left(\dot{\omega_{q}} \times q\right) \\
& -\left(\omega_{q} \cdot \omega_{q}\right) m_Q l q \\
& + m_Q R \left(\Omega_{R} \times \left(\Omega_{R} \times r\right)\right) \\
& + m_Q R \left(\dot{\Omega_{R}} \times r\right) \\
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
& -m_Q l \left(\left(\omega_{q} \times q\right) \times \left(R \left(\Omega_{R} \times r\right)\right)\right) \\
& -m_Q l \left(q \times \left(R \left(\Omega_{R} \times \left(\Omega_{R} \times r\right)\right)\right)\right) \\
& -m_Q l \left(q \times \left(R \left(\dot{\Omega_{R}} \times r\right)\right)\right) \\
& -2 m_Q l \left(\omega_{q} \times \left(q \times \dot{x_L}\right)\right) \\
& + 2 m_Q l \left(\omega_{q} \times \left(q \times \left(R \left(\Omega_{R} \times r\right)\right)\right)\right) \\
& + m_Q l \left(q \times \left(\omega_{q} \times \dot{x_L}\right)\right) \\
& -m_Q l \left(q \times \left(\omega_{q} \times \left(R \left(\Omega_{R} \times r\right)\right)\right)\right) \\
& + m_Q g l \left(q \times e_3\right) \\
& -l f \left(q \times \left(R e_3\right)\right)
\end{aligned}
$$

Coefficient of $\eta_{R}$, the equation of $R$:

$$
\begin{aligned}
0 = {}& -m_Q \left(\left(\Omega_{R} \times r\right) \times \left(R^T \dot{x_L}\right)\right) \\
& + m_Q l \left(\left(\Omega_{R} \times r\right) \times \left(R^T \left(\omega_{q} \times q\right)\right)\right) \\
& -m_Q \left(r \times \left(\Omega_{R} \times \left(R^T \dot{x_L}\right)\right)\right) \\
& + m_Q \left(r \times \left(R^T \ddot{x_L}\right)\right) \\
& + m_Q l \left(r \times \left(\Omega_{R} \times \left(R^T \left(\omega_{q} \times q\right)\right)\right)\right) \\
& -m_Q l \left(r \times \left(R^T \left(\dot{\omega_{q}} \times q\right)\right)\right) \\
& + \left(\omega_{q} \cdot \omega_{q}\right) m_Q l \left(r \times \left(R^T q\right)\right) \\
& -m_Q \left(r \times \left(\dot{\Omega_{R}} \times r\right)\right) \\
& + m_Q \left(\Omega_{R} \times \left(r \times \left(R^T \dot{x_L}\right)\right)\right) \\
& -m_Q l \left(\Omega_{R} \times \left(r \times \left(R^T \left(\omega_{q} \times q\right)\right)\right)\right) \\
& -m_Q \left(\Omega_{R} \times \left(r \times \left(\Omega_{R} \times r\right)\right)\right) \\
& -J \dot{\Omega_{R}} \\
& -\Omega_{R} \times \left(J \Omega_{R}\right) \\
& + m_Q g \left(r \times \left(R^T e_3\right)\right) \\
& -f \left(r \times e_3\right) \\
& + M
\end{aligned}
$$
<!-- /model:eom -->

`tests/test_systems_papers.py` checks these equations against the paper's eqs. 7–11: at
random states the accelerations that the paper's equations give satisfy every equation
above. (The "Closed form" row of the checks below lists the closed forms
of Lee et al. only.) The paper's appendix has two slips that its main-text equations do not carry: the
virtual work writes $\delta x_Q = \delta x_L + \delta R\, r - L \delta q$ where its eq. 1 gives
$-\delta R\, r$, and the intermediate attitude equation (eq. 47) lacks the term
$-m_Q \hat r (\hat\Omega^2 + \dot{\hat\Omega}) r$.

## Code

```python
from geomech import S2, SO3, Dot, Matrix, Scalar, SystemVariables, Vector, compute_eom
from geomech import getScalars

half = Scalar("0.5", value=0.5, attr=["Constant"])
mQ, mL, g, l = getScalars("m_Q m_L g l", attr=["Constant"])
J = Matrix("J", attr=["Constant", "SymmetricMatrix"])
e3 = Vector("e3", attr=["Constant"])
r = Vector("r", attr=["Constant"])  # suspension point from the centre of mass, body frame
xL, q, R = Vector("x_L"), S2("q"), SO3("R")
Om, eta = R.get_tangent_vector(), R.get_variation_vector()
f, M = Scalar("f"), Vector("M")

xQ = xL - q * l - R * r
vQ, vL = xQ.t_diff(), xL.t_diff()
L = (
    half * mQ * Dot(vQ, vQ)
    + half * Dot(Om, J * Om)
    + half * mL * Dot(vL, vL)
    - mQ * g * Dot(e3, xQ)
    - mL * g * Dot(e3, xL)
)
dW = Dot(xQ.delta(), (R * e3) * f) + Dot(eta, M)
eom = compute_eom(L, dW, SystemVariables(vectors=[xL, q], matrices=[R]))
```

The same model is `geomech.systems.get("quadrotor_offset_load")`, with default
parameters, a default initial state and the 3-D scene used above.

## Checks

<!-- model:checks -->
| Check | Result |
|---|---|
| `check_eom`: the equations against a numeric Euler–Lagrange evaluation at random states | below $10^{-6}$ |
| Energy $H = T + V$, 1 s unforced from the animation's initial state, RKMK4 with the default step: $\max_t \lvert H(t) - H(0) \rvert$ | below $10^{-11}$, with $H(0) = 7.88$ |
| Closed form | none compared; the equations are verified numerically (`check_eom`) |
<!-- /model:checks -->
