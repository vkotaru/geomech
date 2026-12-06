# Three quadrotors carrying a hose

The [two-quadrotor hose](multi_quadrotor_hose.md) with a third quadrotor in the middle: a
flexible hose of four massless links of lengths $l_i$ and directions $q_i \in S^2$, joined
by spherical joints, with point masses $m_k$ at the joints $x_k = x_0 + \sum_{i \le k} l_i q_i$
($k = 0, \dots, 4$). Quadrotors of mass $m_{Qk}$, inertia $J_k$ and attitude $R_k$ are
attached at their centres of mass to the joints $k \in \mathcal{I} = \{0, 2, 4\}$. The
configuration manifold is $\mathbb{R}^3 \times (S^2)^4 \times SO(3)^3$ (20 degrees of freedom,
12 inputs). The model is that of Kotaru and Sreenath, *Multiple quadrotors carrying a
flexible hose: dynamics, differential flatness and control* (IFAC-PapersOnLine, 2020), whose
formulation covers any set $\mathcal{I}$; `geomech.systems.aerial.hose_system(n_links, attach)`
builds it for any number of quadrotors. Library system `three_quadrotor_hose`.

## Animation

Six seconds with each quadrotor's thrust a third of the total weight and zero moments:
open loop, with no controller. The quadrotors start level and stay level; the hose starts
in the library's sagging shape and swings, and the system drifts. Drag to orbit; the full
report (equations, standard form, parameters) opens in a
<a href="../model-reports/three_quadrotor_hose.html">separate page</a>.

<iframe class="model-report" src="../model-reports/three_quadrotor_hose.html?view" title="Three quadrotors carrying a hose, interactive report" loading="lazy" style="width:100%;height:560px;border:1px solid var(--color-background-border);border-radius:6px"></iframe>

| Symbol | Meaning | Space |
|---|---|---|
| $x_0$ | position of the first end of the hose | $\mathbb{R}^3$ |
| $q_i$ | direction of link $i$, from joint $i-1$ to joint $i$ | $S^2$ |
| $\omega_{q_i}$, $\xi_{q_i}$ | angular velocity and variation of $q_i$ | $T_{q_i} S^2$ |
| $R_k$, $\Omega_{R_k}$, $\eta_{R_k}$ | attitude, body angular velocity and variation of quadrotor $k$ | $SO(3)$, $\mathbb{R}^3$ |
| $f_k$, $M_k$ | thrust along $R_k e_3$ and body moment of quadrotor $k$ | $\mathbb{R}$, $\mathbb{R}^3$ |
| $m_k, l_i, m_{Qk}, J_k, g, e_3$ | joint masses, link lengths, quadrotor masses and inertias, gravity, vertical unit vector | constants |

## Energy, Lagrangian and virtual work

<!-- model:energy -->
Kinetic energy (the terms of $L$ with a velocity):

$$
\begin{aligned}
T = {}& \frac{1}{2} m_0 \left(\dot{x_0} \cdot \dot{x_0}\right) \\
& + \frac{1}{2} m_1 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right)\right)\right) \\
& + \frac{1}{2} m_2 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right)\right) \\
& + \frac{1}{2} m_3 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right)\right)\right) \\
& + \frac{1}{2} m_4 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right)\right) \\
& + \frac{1}{2} m_{Q0} \left(\dot{x_0} \cdot \dot{x_0}\right) \\
& + \frac{1}{2} \left(\Omega_0 \cdot J_0 \Omega_0\right) \\
& + \frac{1}{2} m_{Q2} \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right)\right) \\
& + \frac{1}{2} \left(\Omega_2 \cdot J_2 \Omega_2\right) \\
& + \frac{1}{2} m_{Q4} \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right)\right) \\
& + \frac{1}{2} \left(\Omega_4 \cdot J_4 \Omega_4\right)
\end{aligned}
$$

Potential energy (the other terms, with the sign changed):

$$
\begin{aligned}
V = {}& m_0 g \left(e_3 \cdot x_0\right) \\
& + m_1 g \left(e_3 \cdot \left(x_0 + l_1 q_1\right)\right) \\
& + m_2 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2\right)\right) \\
& + m_3 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3\right)\right) \\
& + m_4 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3 + l_4 q_4\right)\right) \\
& + m_{Q0} g \left(e_3 \cdot x_0\right) \\
& + m_{Q2} g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2\right)\right) \\
& + m_{Q4} g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3 + l_4 q_4\right)\right)
\end{aligned}
$$

Lagrangian, $L = T - V$, as the library holds it:

$$
\begin{aligned}
L = {}& \frac{1}{2} m_0 \left(\dot{x_0} \cdot \dot{x_0}\right) \\
& -m_0 g \left(e_3 \cdot x_0\right) \\
& + \frac{1}{2} m_1 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_1 g \left(e_3 \cdot \left(x_0 + l_1 q_1\right)\right) \\
& + \frac{1}{2} m_2 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_2 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2\right)\right) \\
& + \frac{1}{2} m_3 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_3 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3\right)\right) \\
& + \frac{1}{2} m_4 \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_4 g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3 + l_4 q_4\right)\right) \\
& + \frac{1}{2} m_{Q0} \left(\dot{x_0} \cdot \dot{x_0}\right) \\
& + \frac{1}{2} \left(\Omega_0 \cdot J_0 \Omega_0\right) \\
& -m_{Q0} g \left(e_3 \cdot x_0\right) \\
& + \frac{1}{2} m_{Q2} \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right)\right)\right) \\
& + \frac{1}{2} \left(\Omega_2 \cdot J_2 \Omega_2\right) \\
& -m_{Q2} g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2\right)\right) \\
& + \frac{1}{2} m_{Q4} \left(\left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right) \cdot \left(\dot{x_0} + l_1 \left(\omega_1 \times q_1\right) + l_2 \left(\omega_2 \times q_2\right) + l_3 \left(\omega_3 \times q_3\right) + l_4 \left(\omega_4 \times q_4\right)\right)\right) \\
& + \frac{1}{2} \left(\Omega_4 \cdot J_4 \Omega_4\right) \\
& -m_{Q4} g \left(e_3 \cdot \left(x_0 + l_1 q_1 + l_2 q_2 + l_3 q_3 + l_4 q_4\right)\right)
\end{aligned}
$$

Virtual work of the inputs:

$$
\begin{aligned}
\delta W = {}& \delta x_0 \cdot f_0 R_0 e_3 \\
& + \eta_0 \cdot M_0 \\
& + \left(\delta x_0 + l_1 \left(\xi_1 \times q_1\right) + l_2 \left(\xi_2 \times q_2\right)\right) \cdot f_2 R_2 e_3 \\
& + \eta_2 \cdot M_2 \\
& + \left(\delta x_0 + l_1 \left(\xi_1 \times q_1\right) + l_2 \left(\xi_2 \times q_2\right) + l_3 \left(\xi_3 \times q_3\right) + l_4 \left(\xi_4 \times q_4\right)\right) \cdot f_4 R_4 e_3 \\
& + \eta_4 \cdot M_4
\end{aligned}
$$
<!-- /model:energy -->

## Equations of motion

Derived by `compute_eom`. Each equation is $E = 0$ with
$E = -(\text{Euler–Lagrange}) + \text{forcing}$
([conventions](../conventions.md)); the $R_k$ equations are in the body frame and each
$q_i$ equation holds on the tangent plane at $q_i$.

<!-- model:eom -->
<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\delta x_0\)</span>, the equation of <span class="math notranslate nohighlight">\(x_0\)</span> (51 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_0 \ddot{x_0} \\
& -m_0 g e_3 \\
& -m_1 \ddot{x_0} \\
& -m_1 l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_1 l_1 q_1 \\
& -m_1 g e_3 \\
& -m_2 \ddot{x_0} \\
& -m_2 l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_2 l_1 q_1 \\
& -m_2 l_2 \left(\dot{\omega_2} \times q_2\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_2 l_2 q_2 \\
& -m_2 g e_3 \\
& -m_3 \ddot{x_0} \\
& -m_3 l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_3 l_1 q_1 \\
& -m_3 l_2 \left(\dot{\omega_2} \times q_2\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_3 l_2 q_2 \\
& -m_3 l_3 \left(\dot{\omega_3} \times q_3\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_3 l_3 q_3 \\
& -m_3 g e_3 \\
& -m_4 \ddot{x_0} \\
& -m_4 l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_4 l_1 q_1 \\
& -m_4 l_2 \left(\dot{\omega_2} \times q_2\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_4 l_2 q_2 \\
& -m_4 l_3 \left(\dot{\omega_3} \times q_3\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_4 l_3 q_3 \\
& -m_4 l_4 \left(\dot{\omega_4} \times q_4\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_4 l_4 q_4 \\
& -m_4 g e_3 \\
& -m_{Q0} \ddot{x_0} \\
& -m_{Q0} g e_3 \\
& -m_{Q2} \ddot{x_0} \\
& -m_{Q2} l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q2} l_1 q_1 \\
& -m_{Q2} l_2 \left(\dot{\omega_2} \times q_2\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q2} l_2 q_2 \\
& -m_{Q2} g e_3 \\
& -m_{Q4} \ddot{x_0} \\
& -m_{Q4} l_1 \left(\dot{\omega_1} \times q_1\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q4} l_1 q_1 \\
& -m_{Q4} l_2 \left(\dot{\omega_2} \times q_2\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q4} l_2 q_2 \\
& -m_{Q4} l_3 \left(\dot{\omega_3} \times q_3\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_{Q4} l_3 q_3 \\
& -m_{Q4} l_4 \left(\dot{\omega_4} \times q_4\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_{Q4} l_4 q_4 \\
& -m_{Q4} g e_3 \\
& + f_0 R_0 e_3 \\
& + f_2 R_2 e_3 \\
& + f_4 R_4 e_3
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_1\)</span>, the equation of <span class="math notranslate nohighlight">\(q_1\)</span> (88 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_1 l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_1 l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_1 l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + 2 m_1 l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& -m_1 l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -l_1 m_1 g \left(q_1 \times e_3\right) \\
& -m_2 l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_2 l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_2 l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_2 l_1 l_2 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_2 l_1 l_2 \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_2 l_1 l_2 \left(q_1 \times q_2\right) \\
& + 2 m_2 l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& + 2 m_2 l_1 l_2 \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_2 l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -m_2 l_1 l_2 \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -l_1 m_2 g \left(q_1 \times e_3\right) \\
& -m_3 l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_3 l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_3 l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_3 l_1 l_2 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_3 l_1 l_2 \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_3 l_1 l_2 \left(q_1 \times q_2\right) \\
& -m_3 l_1 l_3 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_3 l_1 l_3 \left(q_1 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_3 l_1 l_3 \left(q_1 \times q_3\right) \\
& + 2 m_3 l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& + 2 m_3 l_1 l_2 \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_3 l_1 l_3 \left(\omega_1 \times \left(q_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_3 l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -m_3 l_1 l_2 \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_3 l_1 l_3 \left(q_1 \times \left(\omega_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l_1 m_3 g \left(q_1 \times e_3\right) \\
& -m_4 l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_4 l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_4 l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_4 l_1 l_2 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_4 l_1 l_2 \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_4 l_1 l_2 \left(q_1 \times q_2\right) \\
& -m_4 l_1 l_3 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_4 l_1 l_3 \left(q_1 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_4 l_1 l_3 \left(q_1 \times q_3\right) \\
& -m_4 l_1 l_4 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_4 l_1 l_4 \left(q_1 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_4 l_1 l_4 \left(q_1 \times q_4\right) \\
& + 2 m_4 l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& + 2 m_4 l_1 l_2 \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_4 l_1 l_3 \left(\omega_1 \times \left(q_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& + 2 m_4 l_1 l_4 \left(\omega_1 \times \left(q_1 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_4 l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -m_4 l_1 l_2 \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_4 l_1 l_3 \left(q_1 \times \left(\omega_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_4 l_1 l_4 \left(q_1 \times \left(\omega_1 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_1 m_4 g \left(q_1 \times e_3\right) \\
& -m_{Q2} l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_{Q2} l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_{Q2} l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_{Q2} l_1 l_2 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_{Q2} l_1 l_2 \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q2} l_1 l_2 \left(q_1 \times q_2\right) \\
& + 2 m_{Q2} l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q2} l_1 l_2 \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_{Q2} l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -m_{Q2} l_1 l_2 \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -l_1 m_{Q2} g \left(q_1 \times e_3\right) \\
& -m_{Q4} l_1 \left(\left(\omega_1 \times q_1\right) \times \dot{x_0}\right) \\
& -m_{Q4} l_1 \left(q_1 \times \ddot{x_0}\right) \\
& -m_{Q4} l_1 l_1 \left(q_1 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& -m_{Q4} l_1 l_2 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_{Q4} l_1 l_2 \left(q_1 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q4} l_1 l_2 \left(q_1 \times q_2\right) \\
& -m_{Q4} l_1 l_3 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_{Q4} l_1 l_3 \left(q_1 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_{Q4} l_1 l_3 \left(q_1 \times q_3\right) \\
& -m_{Q4} l_1 l_4 \left(\left(\omega_1 \times q_1\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_{Q4} l_1 l_4 \left(q_1 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_{Q4} l_1 l_4 \left(q_1 \times q_4\right) \\
& + 2 m_{Q4} l_1 \left(\omega_1 \times \left(q_1 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q4} l_1 l_2 \left(\omega_1 \times \left(q_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_{Q4} l_1 l_3 \left(\omega_1 \times \left(q_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& + 2 m_{Q4} l_1 l_4 \left(\omega_1 \times \left(q_1 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_{Q4} l_1 \left(q_1 \times \left(\omega_1 \times \dot{x_0}\right)\right) \\
& -m_{Q4} l_1 l_2 \left(q_1 \times \left(\omega_1 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_{Q4} l_1 l_3 \left(q_1 \times \left(\omega_1 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_{Q4} l_1 l_4 \left(q_1 \times \left(\omega_1 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_1 m_{Q4} g \left(q_1 \times e_3\right) \\
& + f_2 l_1 \left(q_1 \times \left(R_2 e_3\right)\right) \\
& + f_4 l_1 \left(q_1 \times \left(R_4 e_3\right)\right)
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_2\)</span>, the equation of <span class="math notranslate nohighlight">\(q_2\)</span> (82 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_2 l_2 \left(\left(\omega_2 \times q_2\right) \times \dot{x_0}\right) \\
& -m_2 l_2 \left(q_2 \times \ddot{x_0}\right) \\
& -m_2 l_2 l_1 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_2 l_2 l_1 \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_2 l_2 l_1 \left(q_2 \times q_1\right) \\
& -m_2 l_2 l_2 \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + 2 m_2 l_2 \left(\omega_2 \times \left(q_2 \times \dot{x_0}\right)\right) \\
& + 2 m_2 l_2 l_1 \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_2 l_2 \left(q_2 \times \left(\omega_2 \times \dot{x_0}\right)\right) \\
& -m_2 l_2 l_1 \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -l_2 m_2 g \left(q_2 \times e_3\right) \\
& -m_3 l_2 \left(\left(\omega_2 \times q_2\right) \times \dot{x_0}\right) \\
& -m_3 l_2 \left(q_2 \times \ddot{x_0}\right) \\
& -m_3 l_2 l_1 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_3 l_2 l_1 \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_3 l_2 l_1 \left(q_2 \times q_1\right) \\
& -m_3 l_2 l_2 \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& -m_3 l_2 l_3 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_3 l_2 l_3 \left(q_2 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_3 l_2 l_3 \left(q_2 \times q_3\right) \\
& + 2 m_3 l_2 \left(\omega_2 \times \left(q_2 \times \dot{x_0}\right)\right) \\
& + 2 m_3 l_2 l_1 \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_3 l_2 l_3 \left(\omega_2 \times \left(q_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_3 l_2 \left(q_2 \times \left(\omega_2 \times \dot{x_0}\right)\right) \\
& -m_3 l_2 l_1 \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_3 l_2 l_3 \left(q_2 \times \left(\omega_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l_2 m_3 g \left(q_2 \times e_3\right) \\
& -m_4 l_2 \left(\left(\omega_2 \times q_2\right) \times \dot{x_0}\right) \\
& -m_4 l_2 \left(q_2 \times \ddot{x_0}\right) \\
& -m_4 l_2 l_1 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_4 l_2 l_1 \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_4 l_2 l_1 \left(q_2 \times q_1\right) \\
& -m_4 l_2 l_2 \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& -m_4 l_2 l_3 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_4 l_2 l_3 \left(q_2 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_4 l_2 l_3 \left(q_2 \times q_3\right) \\
& -m_4 l_2 l_4 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_4 l_2 l_4 \left(q_2 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_4 l_2 l_4 \left(q_2 \times q_4\right) \\
& + 2 m_4 l_2 \left(\omega_2 \times \left(q_2 \times \dot{x_0}\right)\right) \\
& + 2 m_4 l_2 l_1 \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_4 l_2 l_3 \left(\omega_2 \times \left(q_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& + 2 m_4 l_2 l_4 \left(\omega_2 \times \left(q_2 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_4 l_2 \left(q_2 \times \left(\omega_2 \times \dot{x_0}\right)\right) \\
& -m_4 l_2 l_1 \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_4 l_2 l_3 \left(q_2 \times \left(\omega_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_4 l_2 l_4 \left(q_2 \times \left(\omega_2 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_2 m_4 g \left(q_2 \times e_3\right) \\
& -m_{Q2} l_2 \left(\left(\omega_2 \times q_2\right) \times \dot{x_0}\right) \\
& -m_{Q2} l_2 \left(q_2 \times \ddot{x_0}\right) \\
& -m_{Q2} l_2 l_1 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_{Q2} l_2 l_1 \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q2} l_2 l_1 \left(q_2 \times q_1\right) \\
& -m_{Q2} l_2 l_2 \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + 2 m_{Q2} l_2 \left(\omega_2 \times \left(q_2 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q2} l_2 l_1 \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_{Q2} l_2 \left(q_2 \times \left(\omega_2 \times \dot{x_0}\right)\right) \\
& -m_{Q2} l_2 l_1 \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -l_2 m_{Q2} g \left(q_2 \times e_3\right) \\
& -m_{Q4} l_2 \left(\left(\omega_2 \times q_2\right) \times \dot{x_0}\right) \\
& -m_{Q4} l_2 \left(q_2 \times \ddot{x_0}\right) \\
& -m_{Q4} l_2 l_1 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_{Q4} l_2 l_1 \left(q_2 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q4} l_2 l_1 \left(q_2 \times q_1\right) \\
& -m_{Q4} l_2 l_2 \left(q_2 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& -m_{Q4} l_2 l_3 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_{Q4} l_2 l_3 \left(q_2 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_{Q4} l_2 l_3 \left(q_2 \times q_3\right) \\
& -m_{Q4} l_2 l_4 \left(\left(\omega_2 \times q_2\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_{Q4} l_2 l_4 \left(q_2 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_{Q4} l_2 l_4 \left(q_2 \times q_4\right) \\
& + 2 m_{Q4} l_2 \left(\omega_2 \times \left(q_2 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q4} l_2 l_1 \left(\omega_2 \times \left(q_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_{Q4} l_2 l_3 \left(\omega_2 \times \left(q_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& + 2 m_{Q4} l_2 l_4 \left(\omega_2 \times \left(q_2 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_{Q4} l_2 \left(q_2 \times \left(\omega_2 \times \dot{x_0}\right)\right) \\
& -m_{Q4} l_2 l_1 \left(q_2 \times \left(\omega_2 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_{Q4} l_2 l_3 \left(q_2 \times \left(\omega_2 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_{Q4} l_2 l_4 \left(q_2 \times \left(\omega_2 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_2 m_{Q4} g \left(q_2 \times e_3\right) \\
& + f_2 l_2 \left(q_2 \times \left(R_2 e_3\right)\right) \\
& + f_4 l_2 \left(q_2 \times \left(R_4 e_3\right)\right)
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_3\)</span>, the equation of <span class="math notranslate nohighlight">\(q_3\)</span> (59 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_3 l_3 \left(\left(\omega_3 \times q_3\right) \times \dot{x_0}\right) \\
& -m_3 l_3 \left(q_3 \times \ddot{x_0}\right) \\
& -m_3 l_3 l_1 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_3 l_3 l_1 \left(q_3 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_3 l_3 l_1 \left(q_3 \times q_1\right) \\
& -m_3 l_3 l_2 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_3 l_3 l_2 \left(q_3 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_3 l_3 l_2 \left(q_3 \times q_2\right) \\
& -m_3 l_3 l_3 \left(q_3 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + 2 m_3 l_3 \left(\omega_3 \times \left(q_3 \times \dot{x_0}\right)\right) \\
& + 2 m_3 l_3 l_1 \left(\omega_3 \times \left(q_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_3 l_3 l_2 \left(\omega_3 \times \left(q_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_3 l_3 \left(q_3 \times \left(\omega_3 \times \dot{x_0}\right)\right) \\
& -m_3 l_3 l_1 \left(q_3 \times \left(\omega_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_3 l_3 l_2 \left(q_3 \times \left(\omega_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -l_3 m_3 g \left(q_3 \times e_3\right) \\
& -m_4 l_3 \left(\left(\omega_3 \times q_3\right) \times \dot{x_0}\right) \\
& -m_4 l_3 \left(q_3 \times \ddot{x_0}\right) \\
& -m_4 l_3 l_1 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_4 l_3 l_1 \left(q_3 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_4 l_3 l_1 \left(q_3 \times q_1\right) \\
& -m_4 l_3 l_2 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_4 l_3 l_2 \left(q_3 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_4 l_3 l_2 \left(q_3 \times q_2\right) \\
& -m_4 l_3 l_3 \left(q_3 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& -m_4 l_3 l_4 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_4 l_3 l_4 \left(q_3 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_4 l_3 l_4 \left(q_3 \times q_4\right) \\
& + 2 m_4 l_3 \left(\omega_3 \times \left(q_3 \times \dot{x_0}\right)\right) \\
& + 2 m_4 l_3 l_1 \left(\omega_3 \times \left(q_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_4 l_3 l_2 \left(\omega_3 \times \left(q_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_4 l_3 l_4 \left(\omega_3 \times \left(q_3 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_4 l_3 \left(q_3 \times \left(\omega_3 \times \dot{x_0}\right)\right) \\
& -m_4 l_3 l_1 \left(q_3 \times \left(\omega_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_4 l_3 l_2 \left(q_3 \times \left(\omega_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_4 l_3 l_4 \left(q_3 \times \left(\omega_3 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_3 m_4 g \left(q_3 \times e_3\right) \\
& -m_{Q4} l_3 \left(\left(\omega_3 \times q_3\right) \times \dot{x_0}\right) \\
& -m_{Q4} l_3 \left(q_3 \times \ddot{x_0}\right) \\
& -m_{Q4} l_3 l_1 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_{Q4} l_3 l_1 \left(q_3 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q4} l_3 l_1 \left(q_3 \times q_1\right) \\
& -m_{Q4} l_3 l_2 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_{Q4} l_3 l_2 \left(q_3 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q4} l_3 l_2 \left(q_3 \times q_2\right) \\
& -m_{Q4} l_3 l_3 \left(q_3 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& -m_{Q4} l_3 l_4 \left(\left(\omega_3 \times q_3\right) \times \left(\omega_4 \times q_4\right)\right) \\
& -m_{Q4} l_3 l_4 \left(q_3 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + \left(\omega_4 \cdot \omega_4\right) m_{Q4} l_3 l_4 \left(q_3 \times q_4\right) \\
& + 2 m_{Q4} l_3 \left(\omega_3 \times \left(q_3 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q4} l_3 l_1 \left(\omega_3 \times \left(q_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_{Q4} l_3 l_2 \left(\omega_3 \times \left(q_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_{Q4} l_3 l_4 \left(\omega_3 \times \left(q_3 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -m_{Q4} l_3 \left(q_3 \times \left(\omega_3 \times \dot{x_0}\right)\right) \\
& -m_{Q4} l_3 l_1 \left(q_3 \times \left(\omega_3 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_{Q4} l_3 l_2 \left(q_3 \times \left(\omega_3 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_{Q4} l_3 l_4 \left(q_3 \times \left(\omega_3 \times \left(\omega_4 \times q_4\right)\right)\right) \\
& -l_3 m_{Q4} g \left(q_3 \times e_3\right) \\
& + f_4 l_3 \left(q_3 \times \left(R_4 e_3\right)\right)
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\xi_4\)</span>, the equation of <span class="math notranslate nohighlight">\(q_4\)</span> (43 terms)</summary>

$$
\begin{aligned}
0 = {}& -m_4 l_4 \left(\left(\omega_4 \times q_4\right) \times \dot{x_0}\right) \\
& -m_4 l_4 \left(q_4 \times \ddot{x_0}\right) \\
& -m_4 l_4 l_1 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_4 l_4 l_1 \left(q_4 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_4 l_4 l_1 \left(q_4 \times q_1\right) \\
& -m_4 l_4 l_2 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_4 l_4 l_2 \left(q_4 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_4 l_4 l_2 \left(q_4 \times q_2\right) \\
& -m_4 l_4 l_3 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_4 l_4 l_3 \left(q_4 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_4 l_4 l_3 \left(q_4 \times q_3\right) \\
& -m_4 l_4 l_4 \left(q_4 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + 2 m_4 l_4 \left(\omega_4 \times \left(q_4 \times \dot{x_0}\right)\right) \\
& + 2 m_4 l_4 l_1 \left(\omega_4 \times \left(q_4 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_4 l_4 l_2 \left(\omega_4 \times \left(q_4 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_4 l_4 l_3 \left(\omega_4 \times \left(q_4 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_4 l_4 \left(q_4 \times \left(\omega_4 \times \dot{x_0}\right)\right) \\
& -m_4 l_4 l_1 \left(q_4 \times \left(\omega_4 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_4 l_4 l_2 \left(q_4 \times \left(\omega_4 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_4 l_4 l_3 \left(q_4 \times \left(\omega_4 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l_4 m_4 g \left(q_4 \times e_3\right) \\
& -m_{Q4} l_4 \left(\left(\omega_4 \times q_4\right) \times \dot{x_0}\right) \\
& -m_{Q4} l_4 \left(q_4 \times \ddot{x_0}\right) \\
& -m_{Q4} l_4 l_1 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_1 \times q_1\right)\right) \\
& -m_{Q4} l_4 l_1 \left(q_4 \times \left(\dot{\omega_1} \times q_1\right)\right) \\
& + \left(\omega_1 \cdot \omega_1\right) m_{Q4} l_4 l_1 \left(q_4 \times q_1\right) \\
& -m_{Q4} l_4 l_2 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_2 \times q_2\right)\right) \\
& -m_{Q4} l_4 l_2 \left(q_4 \times \left(\dot{\omega_2} \times q_2\right)\right) \\
& + \left(\omega_2 \cdot \omega_2\right) m_{Q4} l_4 l_2 \left(q_4 \times q_2\right) \\
& -m_{Q4} l_4 l_3 \left(\left(\omega_4 \times q_4\right) \times \left(\omega_3 \times q_3\right)\right) \\
& -m_{Q4} l_4 l_3 \left(q_4 \times \left(\dot{\omega_3} \times q_3\right)\right) \\
& + \left(\omega_3 \cdot \omega_3\right) m_{Q4} l_4 l_3 \left(q_4 \times q_3\right) \\
& -m_{Q4} l_4 l_4 \left(q_4 \times \left(\dot{\omega_4} \times q_4\right)\right) \\
& + 2 m_{Q4} l_4 \left(\omega_4 \times \left(q_4 \times \dot{x_0}\right)\right) \\
& + 2 m_{Q4} l_4 l_1 \left(\omega_4 \times \left(q_4 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& + 2 m_{Q4} l_4 l_2 \left(\omega_4 \times \left(q_4 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& + 2 m_{Q4} l_4 l_3 \left(\omega_4 \times \left(q_4 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -m_{Q4} l_4 \left(q_4 \times \left(\omega_4 \times \dot{x_0}\right)\right) \\
& -m_{Q4} l_4 l_1 \left(q_4 \times \left(\omega_4 \times \left(\omega_1 \times q_1\right)\right)\right) \\
& -m_{Q4} l_4 l_2 \left(q_4 \times \left(\omega_4 \times \left(\omega_2 \times q_2\right)\right)\right) \\
& -m_{Q4} l_4 l_3 \left(q_4 \times \left(\omega_4 \times \left(\omega_3 \times q_3\right)\right)\right) \\
& -l_4 m_{Q4} g \left(q_4 \times e_3\right) \\
& + f_4 l_4 \left(q_4 \times \left(R_4 e_3\right)\right)
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\eta_0\)</span>, the equation of <span class="math notranslate nohighlight">\(R_0\)</span> (3 terms)</summary>

$$
\begin{aligned}
0 = {}& -J_0 \dot{\Omega_0} \\
& -\Omega_0 \times \left(J_0 \Omega_0\right) \\
& + M_0
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\eta_2\)</span>, the equation of <span class="math notranslate nohighlight">\(R_2\)</span> (3 terms)</summary>

$$
\begin{aligned}
0 = {}& -J_2 \dot{\Omega_2} \\
& -\Omega_2 \times \left(J_2 \Omega_2\right) \\
& + M_2
\end{aligned}
$$

</details>

<details>
<summary>Coefficient of <span class="math notranslate nohighlight">\(\eta_4\)</span>, the equation of <span class="math notranslate nohighlight">\(R_4\)</span> (3 terms)</summary>

$$
\begin{aligned}
0 = {}& -J_4 \dot{\Omega_4} \\
& -\Omega_4 \times \left(J_4 \Omega_4\right) \\
& + M_4
\end{aligned}
$$

</details>
<!-- /model:eom -->

`tests/test_systems_papers.py` checks these equations against the paper's eqs. 5, 6 and 14:
at random states the accelerations that the paper's equations give satisfy every equation
above.

## Code

```python
from geomech.systems import get

system = get("three_quadrotor_hose")  # four links, quadrotors at joints 0, 2 and 4
eom = system.derive()
```

The system carries default parameters, a default initial state and the 3-D scene used
above. `geomech.systems.aerial.hose_system(4, (0, 2, 4))` builds the same Lagrangian and
virtual work (under the name `multi_quadrotor_hose`); other attachment sets give other
teams.

## Checks

<!-- model:checks -->
| Check | Result |
|---|---|
| `check_eom`: the equations against a numeric Euler–Lagrange evaluation at random states | below $10^{-5}$ |
| Energy $H = T + V$, 6 s unforced from the animation's initial state, RKMK4 with the default step: $\max_t \lvert H(t) - H(0) \rvert$ | below $10^{-9}$, with $H(0) = 87.1$ |
| Closed form | none compared; the equations are verified numerically (`check_eom`) |
<!-- /model:checks -->
