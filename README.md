# 2D Planar Differential-Drive Robot Documentation

## Overview
This project models, guides, allocates, controls, and simulates a **2D planar differential-drive robot with in-wheel motors**. Discrete 2D waypoints are interpolated into a smooth $C^2$ arc-length-parameterized cubic spline (`SplinePath2D`). A look-ahead / Line-of-Sight (LOS) guidance controller (`GuidanceController`) computes thrust magnitude $T_{\text{cmd}}$ [N] and desired heading $\theta_{\text{cmd}}$ [rad] commands, which feed a wrapped-angle PID controller with anti-windup (`ThrustThetaController`), a differential-drive control allocator (`ControlAllocator`), and 4th-order Runge-Kutta (RK4) rigid-body dynamics (`InWheelRobot2D`).

The closed loop also includes a noisy strapdown 2D IMU sensor model (`IMUSensor2D`), a configurable fixed beacon array (`RangeBearingSensor2D`), a weighted nonlinear least-squares multilateration estimator (`MultilaterationEstimator`), and a 6-state Extended Kalman Filter (`KalmanFilter2D`). IMU prediction runs at every time step, producing IMU-only dead reckoning that naturally drifts. When `config.beacons.enabled = true`, the EKF is periodically corrected by a global 2D position fix $\mathbf{p}_{ml}$ computed from noisy beacon ranges and body-frame bearings, with an analytically propagated position covariance $\mathbf{R}_{pos}$ (not a hardcoded constant) applied through the Joseph-form update `KalmanFilter2D.updatePosition`. Setting `config.beacons.enabled = false` isolates the drifting IMU-only dead-reckoning baseline so both modes can be compared directly. `GuidanceController` and `ThrustThetaController` consume the estimated state $\hat{\mathbf{x}}$ when `config.ekf.enabled = true` (or the true state $\mathbf{x}_{\mathrm{true}}$ when disabled for nominal comparison), closing the loop on the estimate.

The codebase follows MATLAB R2023b+ OOP engineering standards: strict `arguments` validation, explicit valid defaults on all constrained `classdef` properties, custom error identifiers, SI physical units, decoupled configuration, optional diagnostic plots, and `matlab.unittest.TestCase` verification—using **only base MATLAB** (no Curve Fitting, Mapping, or Optimization Toolboxes required).

---

## Theory & Citations

### Coordinate Convention & State Vector
Following right-handed planar body-frame notation (Fossen, 2011, 2021):
- **Inertial frame $\{n\}$:** $X$ forward, $Y$ left, $Z$ up; yaw angle $\psi$ [rad] is positive counter-clockwise (CCW).
- **Body frame $\{b\}$:** surge velocity $u$ [m/s] forward, sway velocity $v$ [m/s] left, yaw rate $r$ [rad/s] positive CCW.
- **State vector:** $\mathbf{x} = [x,\, y,\, \psi,\, u,\, v,\, r]^\top \in \mathbb{R}^6$.

### Planar Kinematics & Rigid-Body Dynamics
The continuous-time equations of motion driven by left and right wheel thrusts $F_L, F_R$ [N] (Siegwart et al., 2011; Fossen, 2011) are:

**Kinematics:**

$$
\dot{x} = u \cos\psi - v \sin\psi, \qquad \dot{y} = u \sin\psi + v \cos\psi, \qquad \dot{\psi} = r
$$


**Body-Frame Kinetics:**

$$
m(\dot{u} - v r) = (F_L + F_R) - c_u u
$$


$$
m(\dot{v} + u r) = -c_v v
$$


$$
I_z \dot{r} = \frac{L}{2}(F_R - F_L) - c_r r
$$


where $m > 0$ is mass [kg], $I_z > 0$ is yaw inertia [kg·m²], $L > 0$ is wheel track width [m], $c_u, c_v \ge 0$ are linear damping coefficients [N·s/m], and $c_r \ge 0$ is yaw damping [N·m·s/rad].

### Two-Pass Arc-Length Cubic Spline (`SplinePath2D`)
Given ordered waypoints $\{[x_i, y_i]^\top\}_{i=1}^{N}$ with strictly positive segment lengths, `SplinePath2D` constructs a $C^2$ not-a-knot cubic spline (de Boor, 2001) in two passes using base-MATLAB `spline`, `unmkpp`, `mkpp`, and `ppval`:

1. **Chord-length pass:** Build preliminary splines $x(t), y(t)$ parameterized by cumulative chord length $t_i = \sum_{j=1}^{i-1} \|\mathbf{p}_{j+1} - \mathbf{p}_j\|_2$.
2. **Arc-length pass:** Densely sample each segment (retaining every exact original waypoint coordinate), integrate cumulative true arc length

$$
s(t) = \int_0^t \sqrt{\left(\frac{dx}{d\tau}\right)^2 + \left(\frac{dy}{d\tau}\right)^2}\,d\tau
$$

   and refit $x(s), y(s)$ directly against $s \in [0, s_{\text{total}}]$.

This guarantees exact interpolation through every waypoint while keeping $\|\mathbf{p}'(s)\|_2 \approx 1$. First and second derivatives $x'(s), y'(s), x''(s), y''(s)$ are evaluated analytically from differentiated piecewise-polynomial coefficients.

**Unit tangent, path heading, and signed curvature:**

$$
\mathbf{t}(s) = \frac{[x'(s);\, y'(s)]}{\sqrt{x'(s)^2 + y'(s)^2}}, \qquad \theta_p(s) = \mathrm{atan2}(y'(s),\, x'(s))
$$


$$
\kappa(s) = \frac{x'(s)y''(s) - y'(s)x''(s)}{\left(x'(s)^2 + y'(s)^2\right)^{3/2}}
$$


With the right-handed CCW convention, $\kappa(s) > 0$ indicates a left (CCW) turn and $\kappa(s) < 0$ indicates a right (CW) turn.

**Closest-point projection & signed cross-track error:**
For robot position $\mathbf{p} = [x;\, y]$, the closest arc-length parameter $s^\star = \arg\min_{s \in [0, s_{\text{total}}]} \|\mathbf{p} - \mathbf{p}(s)\|_2^2$ is found by vectorized grid search (windowed around the previous hint `s_hint` with automatic global fallback) followed by bounded `fminbnd` refinement. Rotating into the path-tangent frame with left-hand unit normal $\mathbf{n}(s^\star) = [-\sin\theta_p(s^\star);\, \cos\theta_p(s^\star)]$ yields the signed cross-track error (Fossen, 2011, 2021):


$$
e_y = (\mathbf{p} - \mathbf{p}(s^\star))^\top \mathbf{n}(s^\star) = -(x - x(s^\star))\sin\theta_p(s^\star) + (y - y(s^\star))\cos\theta_p(s^\star)
$$


Hence $e_y > 0$ when the robot lies to the **left** of the path, and $e_y < 0$ when to the **right**.

### Line-of-Sight / Look-Ahead Guidance Law (`GuidanceController`)
Following Fossen (2011, 2021) look-ahead LOS guidance and Coulter (1992) pure pursuit, the target point lies a fixed arc-length look-ahead distance $L_d > 0$ ahead of the projected point:


$$
s_{\text{la}} = \min\!\left(s^\star + L_d,\, s_{\text{total}}\right), \qquad \mathbf{p}_{\text{la}} = \begin{bmatrix} x_{\text{la}} \\ y_{\text{la}} \end{bmatrix} = \mathbf{p}(s_{\text{la}})
$$


**Desired heading command:**

$$
\theta_{\text{cmd}} = \mathrm{atan2}(y_{\text{la}} - y,\, x_{\text{la}} - x)
$$

(falling back cleanly to the path tangent $\theta_p(s_{\text{la}})$ if $\|\mathbf{p}_{\text{la}} - \mathbf{p}\|_2 \le 10^{-9}\text{ m}$).

**Curvature-aware thrust command with goal ramp-down:**
Let $\kappa_{\text{eff}} = \max(|\kappa(s^\star)|,\, |\kappa(s_{\text{la}})|)$ and $d_{\text{goal}} = \|\mathbf{p}(s_{\text{total}}) - \mathbf{p}\|_2$. Then:


$$
T_{\text{cmd}} = T_{\text{nom}} \cdot \underbrace{\frac{1}{1 + k_\kappa \kappa_{\text{eff}}}}_{f_\kappa} \cdot f_{e_y} \cdot f_{\text{goal}}
$$


where:
- $f_{e_y} = \frac{1}{1 + k_{e_y}|e_y|}$ if `useCrossTrackScaling` is enabled, otherwise $1$.
- $f_{\text{goal}} = \mathrm{clip}(d_{\text{goal}} / r_{\text{goal}},\, 0,\, 1)$ when near the end of the path ($s_{\text{total}} - s^\star \le \max(2 r_{\text{goal}}, L_d)$ and $d_{\text{goal}} < r_{\text{goal}}$), smoothly ramping thrust to zero at the final waypoint.
- `goalReached` becomes `true` once $d_{\text{goal}} \le r_{\text{goal}}$ near the end of the path, allowing `Simulator` to exit early cleanly.

### Wrapped-Angle Heading PID Control Law & Anti-Windup
To avoid $358^\circ$ unwinding across $\pm\pi$, heading error is wrapped via base-MATLAB `atan2`:


$$
e_\psi = \mathrm{atan2}\!\left(\sin(\theta_{\text{cmd}} - \psi),\, \cos(\theta_{\text{cmd}} - \psi)\right) \in [-\pi, \pi]
$$


Yaw torque follows the PID law with integral clamping, conditional anti-windup under saturation, first-step derivative kick suppression, and wrapped error differences (Åström & Murray, 2008).

### Differential-Drive Control Allocation (Mixer) Matrix
Given desired wrench $[F_x;\, \tau_z]$ (Siegwart et al., 2011):


$$
\begin{bmatrix} F_L \\ F_R \end{bmatrix} = \mathbf{B}^{-1} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix} = \begin{bmatrix} \frac{1}{2} & -\frac{1}{L} \\ \frac{1}{2} & \frac{1}{L} \end{bmatrix} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix}, \qquad F_{w,\text{sat}} = \mathrm{clip}(F_w,\, F_{\min},\, F_{\max})
$$


Actual post-saturation wrench is recovered via $\mathbf{B} = \begin{bmatrix} 1 & 1 \\ -L/2 & L/2 \end{bmatrix}$, satisfying $\mathbf{B}\mathbf{B}^{-1} = \mathbf{I}_2$.

### Noisy 2D IMU Sensor Model (`IMUSensor2D`)
The IMU samples the true body-frame specific force and yaw rate from the plant state derivative $\dot{\mathbf{x}}_{\mathrm{true}} = [\dot{x}, \dot{y}, \dot{\psi}, \dot{u}, \dot{v}, \dot{r}]^\top$ (Groves, 2013; Farrell, 2008):

$$
a_{x,\mathrm{true}} = \dot{u} - v r, \qquad a_{y,\mathrm{true}} = \dot{v} + u r, \qquad \omega_{z,\mathrm{true}} = r
$$

The measured signals add independent zero-mean Gaussian white noise and optional constant biases:

$$
\tilde{\mathbf{a}} = \begin{bmatrix} a_{x,\mathrm{true}} \\ a_{y,\mathrm{true}} \end{bmatrix} + \mathbf{b}_a + \mathbf{n}_a, \qquad \tilde{\omega}_z = \omega_{z,\mathrm{true}} + b_g + n_g
$$

where $\mathbf{n}_a \sim \mathcal{N}(\mathbf{0}, \sigma_a^2 \mathbf{I}_2)$ [$\mathrm{m/s^2}$] and $n_g \sim \mathcal{N}(0, \sigma_g^2)$ [$\mathrm{rad/s}$]. Noise is drawn from a private, explicitly seeded Mersenne Twister stream (`config.imu.seed`), so runs are reproducible without modifying the global MATLAB RNG state.

### Dead-Reckoning Extended Kalman Filter (`KalmanFilter2D`)
The EKF estimates the 6-state vector $\hat{\mathbf{x}} = [\hat{x}, \hat{y}, \hat{\psi}, \hat{u}, \hat{v}, \hat{r}]^\top$ and its covariance $\mathbf{P} \in \mathbb{R}^{6 \times 6}$ using only the noisy IMU measurements $[\tilde{a}_x, \tilde{a}_y, \tilde{\omega}_z]^\top$ as strapdown inputs. The discrete-time prediction with time step $\Delta t$ is:

$$
\hat{\mathbf{x}}_{k+1} = \hat{\mathbf{x}}_k + \Delta t \begin{bmatrix} \hat{u}\cos\hat{\psi} - \hat{v}\sin\hat{\psi} \\ \hat{u}\sin\hat{\psi} + \hat{v}\cos\hat{\psi} \\ \tilde{\omega}_z \\ \tilde{a}_x + \hat{v}\tilde{\omega}_z \\ \tilde{a}_y - \hat{u}\tilde{\omega}_z \\ 0 \end{bmatrix}
$$

The estimated heading is wrapped to $[-\pi, \pi]$ via $\mathrm{atan2}(\sin\hat{\psi}, \cos\hat{\psi})$ (equivalent to `wrapToPi` without the Mapping Toolbox). The analytical state-transition Jacobian is $\mathbf{F} = \mathbf{I}_6 + \Delta t\,\mathbf{A}$, with

$$
\mathbf{A} = \begin{bmatrix}
0 & 0 & -(\hat{u}\sin\hat{\psi} + \hat{v}\cos\hat{\psi}) & \cos\hat{\psi} & -\sin\hat{\psi} & 0 \\
0 & 0 & \hat{u}\cos\hat{\psi} - \hat{v}\sin\hat{\psi} & \sin\hat{\psi} & \cos\hat{\psi} & 0 \\
0 & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 & \tilde{\omega}_z & 0 \\
0 & 0 & 0 & -\tilde{\omega}_z & 0 & 0 \\
0 & 0 & 0 & 0 & 0 & 0
\end{bmatrix}
$$

Covariance prediction is

$$
\mathbf{P}_{k+1} = \mathbf{F}\mathbf{P}_k\mathbf{F}^\top + \mathbf{Q}
$$

where $\mathbf{Q}$ may be supplied as a $6 \times 6$ state process covariance or as a $3 \times 3$ IMU-input covariance mapped through an explicit matrix $\mathbf{G}$: $\mathbf{P}_{k+1} = \mathbf{F}\mathbf{P}_k\mathbf{F}^\top + \mathbf{G}\mathbf{Q}_{\mathrm{imu}}\mathbf{G}^\top$. An optional scalar gyro update on the yaw-rate state $r$ uses $\mathbf{H} = [0, 0, 0, 0, 0, 1]$ and the Joseph-form covariance update (Maybeck, 1979; Groves, 2013):

$$
\mathbf{P}^{+} = (\mathbf{I}_6 - \mathbf{K}\mathbf{H})\mathbf{P}^{-}(\mathbf{I}_6 - \mathbf{K}\mathbf{H})^\top + \mathbf{K} R_{\mathrm{gyro}} \mathbf{K}^\top
$$

which preserves symmetry and positive semi-definiteness numerically.

**Divergence without external aiding:** when `config.beacons.enabled = false`, no position, GPS, or wheel-odometry measurement updates the EKF, so accelerometer and gyro biases enter through double integration. Constant accelerometer bias produces position error growing quadratically in time, gyro bias produces heading error growing linearly and lateral position error growing quadratically, and white noise produces a random-walk drift whose variance grows with time. The covariance trace $\mathrm{tr}(\mathbf{P})$ grows monotonically under prediction, yet bias-induced errors are not observable from IMU data alone. Feeding $\hat{\mathbf{x}}$ back to the guidance and control laws makes the robot steer according to its drifting belief: it follows the estimated trajectory while the true plant diverges from the spline. Setting `config.ekf.enabled = false` restores nominal ground-truth feedback for comparison.

### Beacon Range-Bearing Sensor Model (`RangeBearingSensor2D`)
The beacon sensor models $M \ge 1$ fixed beacons at global coordinates $\mathbf{b}_i = [x_{b,i},\, y_{b,i}]^\top$ [m] (default $M = 4$). From the true robot pose $[x,\, y,\, \psi]^\top$, each visible beacon produces a noisy range $r_i$ [m] and body-frame bearing $\alpha_i$ [rad] (Groves, 2013; Farrell, 2008):

$$
r_i = \sqrt{(x_{b,i} - x)^2 + (y_{b,i} - y)^2} + n_{r,i}
$$

$$
\alpha_i = \mathrm{atan2}(y_{b,i} - y,\, x_{b,i} - x) - \psi + n_{\alpha,i}
$$

where the measured bearing is wrapped to $[-\pi, \pi]$ via $\mathrm{atan2}(\sin(\cdot), \cos(\cdot))$, $n_{r,i} \sim \mathcal{N}(0, \sigma_r^2)$ with $\sigma_r$ = `config.beacons.range_noise_std` [m], and $n_{\alpha,i} \sim \mathcal{N}(0, \sigma_\alpha^2)$ with $\sigma_\alpha$ = `config.beacons.bearing_noise_std` [rad]. Noise is drawn from a private, explicitly seeded Mersenne Twister stream (`config.beacons.seed`). Beacons with measured range greater than `config.beacons.max_range` are marked invisible (`visibleMask = false`) and returned as `NaN`; sampling occurs every `config.beacons.update_period` [s] (default `0.2 s`, i.e. `5 Hz` at `dt = 0.005 s`).

### Weighted NLLS Multilateration & Covariance Propagation (`MultilaterationEstimator`)
Given the visible beacons and measurements, the estimator solves a weighted nonlinear least-squares (NLLS) problem (Marquardt, 1963; Beck et al., 2008). For full range-bearing mode with $M \ge 2$ beacons, the pose $\mathbf{p} = [x,\, y,\, \psi]^\top$ is estimated jointly (3-DOF) so bearing noise is coupled with heading uncertainty. For range-only mode ($M \ge 3$, empty bearings) or a single range-bearing beacon ($M = 1$), only $\mathbf{p} = [x,\, y]^\top$ is estimated (2-DOF) with $\psi$ fixed at `initGuess(3)`. Let the stacked measurement model be $\mathbf{z} = \mathbf{h}(\mathbf{p}) + \mathbf{w}$ with residual $\mathbf{e} = \mathbf{z} - \mathbf{h}(\mathbf{p})$ (bearings wrapped to $[-\pi, \pi]$) and diagonal sensor covariance $\mathbf{R}_z = \mathrm{blkdiag}(\mathbf{R}_i)$ where $\mathbf{R}_i = \mathrm{diag}(\sigma_r^2, \sigma_\alpha^2)$ for range-bearing mode or $\mathbf{R}_i = \sigma_r^2$ for range-only mode. Each damped Gauss-Newton / Levenberg-Marquardt iteration solves

$$
\left(\mathbf{J}_h^\top \mathbf{W} \mathbf{J}_h + \lambda\,\mathrm{diag}(\mathbf{J}_h^\top \mathbf{W} \mathbf{J}_h)\right)\Delta\mathbf{p} = \mathbf{J}_h^\top \mathbf{W}\mathbf{e}, \qquad \mathbf{W} = \mathbf{R}_z^{-1}
$$

with adaptive damping $\lambda$, $\mathbf{J}_h = \partial \mathbf{h}/\partial \mathbf{p}$ evaluated at the current iterate, and heading wrapped after each step. For beacon $i$ with $\Delta x_i = x_{b,i} - x$ and $\Delta y_i = y_{b,i} - y$, the range and bearing Jacobian rows are

$$
\frac{\partial r_i}{\partial (x, y)} = \begin{bmatrix} -\Delta x_i / \rho_i & -\Delta y_i / \rho_i \end{bmatrix}, \qquad \frac{\partial \alpha_i}{\partial (x, y, \psi)} = \begin{bmatrix} \Delta y_i / \rho_i^2 & -\Delta x_i / \rho_i^2 & -1 \end{bmatrix}, \qquad \rho_i = \sqrt{\Delta x_i^2 + \Delta y_i^2}
$$

At the converged estimate $\hat{\mathbf{p}}$, first-order error propagation gives the full parameter covariance (with `pinv` fallback if the normal matrix is ill-conditioned):

$$
\mathbf{\Sigma}_{est} = \left(\mathbf{J}_h^\top \mathbf{R}_z^{-1} \mathbf{J}_h\right)^{-1}
$$

The 2×2 global position covariance is extracted as $\mathbf{R}_{pos} = \mathbf{\Sigma}_{est}(1{:}2, 1{:}2)$, alongside the optional 1×1 heading variance $\mathbf{\Sigma}_{est}(3,3)$ when heading is estimated. Dilution-of-precision diagnostics are exposed as `pdop` $= \sqrt{\mathrm{tr}(\mathbf{R}_{pos})}$ [m] and `gdop` $= \sqrt{\mathrm{tr}(\mathbf{\Sigma}_{est})}$ (mixed units when heading is estimated). Collinear or clustered beacons make $\mathbf{J}_h^\top \mathbf{R}_z^{-1}\mathbf{J}_h$ poorly conditioned and enlarge $\mathbf{R}_{pos}$.

### EKF Global Position Update (`KalmanFilter2D.updatePosition`)
When a multilateration fix is available, the EKF applies the global position measurement $\mathbf{z}_{pos} = \mathbf{p}_{ml} = [x,\, y]^\top + \mathbf{v}_{pos}$ with the **propagated** covariance $\mathbf{R}_{pos}$ from the estimator:

$$
\mathbf{H} = \begin{bmatrix} 1 & 0 & 0 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 & 0 & 0 \end{bmatrix}, \qquad \mathbf{y} = \mathbf{z}_{pos} - \mathbf{H}\hat{\mathbf{x}}, \qquad \mathbf{S} = \mathbf{H}\mathbf{P}\mathbf{H}^\top + \mathbf{R}_{pos}
$$

$$
\mathbf{K} = \mathbf{P}\mathbf{H}^\top \mathbf{S}^{-1}, \qquad \hat{\mathbf{x}}^{+} = \hat{\mathbf{x}}^{-} + \mathbf{K}\mathbf{y}, \qquad \mathbf{P}^{+} = (\mathbf{I}_6 - \mathbf{K}\mathbf{H})\mathbf{P}^{-}(\mathbf{I}_6 - \mathbf{K}\mathbf{H})^\top + \mathbf{K}\mathbf{R}_{pos}\mathbf{K}^\top
$$

The heading component of $\hat{\mathbf{x}}$ is wrapped to $[-\pi, \pi]$ and $\mathbf{P}$ is explicitly symmetrized via $\mathbf{P} \leftarrow \tfrac{1}{2}(\mathbf{P} + \mathbf{P}^\top)$. The Joseph form preserves symmetry and positive semi-definiteness numerically. With beacon aiding enabled, the IMU-only prediction still runs every step while periodic global position updates bound the position error instead of allowing dead-reckoning drift.

### Kinetic Energy & Physical Invariants

$$
K = \frac{1}{2} m (u^2 + v^2) + \frac{1}{2} I_z r^2
$$

- Equal thrust ($F_L = F_R$): zero yaw rate and sway.
- Opposite thrust ($F_L = -F_R$): pure rotation with zero translation from rest.
- Unforced undamped ($F = 0, c = 0$): Coriolis work cancels, conserving $K$.
- Damped unforced ($F = 0, c > 0$): $\dot{K} = -(c_u u^2 + c_v v^2 + c_r r^2) \le 0$.

### Citations
- Fossen, T. I. (2011). *Handbook of Marine Craft Hydrodynamics and Motion Control*. Wiley.
- Fossen, T. I. (2021). *Handbook of Marine Craft Hydrodynamics and Motion Control* (2nd ed.). Wiley.
- Coulter, R. C. (1992). *Implementation of the Pure Pursuit Path Tracking Algorithm*. Technical Report CMU-RI-TR-92-01, Carnegie Mellon University.
- de Boor, C. (2001). *A Practical Guide to Splines* (rev. ed.). Springer.
- Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011). *Introduction to Autonomous Mobile Robots* (2nd ed.). MIT Press.
- Åström, K. J., & Murray, R. M. (2008). *Feedback Systems: An Introduction for Scientists and Engineers*. Princeton University Press.
- Groves, P. D. (2013). *Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems* (2nd ed.). Artech House.
- Maybeck, P. S. (1979). *Stochastic Models, Estimation, and Control, Vol. 1*. Academic Press.
- Farrell, J. A. (2008). *Aided Navigation: GPS with High Rate Sensors*. McGraw-Hill.
- Marquardt, D. W. (1963). An Algorithm for Least-Squares Estimation of Nonlinear Parameters. *Journal of the Society for Industrial and Applied Mathematics*, 11(2), 431–441.
- Beck, A., Stoica, P., & Li, J. (2008). Exact and Approximate Solutions of Source Localization Problems. *IEEE Transactions on Signal Processing*, 56(5), 1770–1778.

---

## Architecture & File Map

```mermaid
flowchart LR
    WP["Waypoints<br/>[x_w, y_w] [m]"] --> PATH["SplinePath2D<br/>C² Arc-Length Spline"]
    PATH -->|"p_closest, s_star, e_y,<br/>p_la, kappa"| GUID["GuidanceController<br/>LOS + Curvature Scaling"]
    GUID -->|"[T_cmd; theta_cmd]"| CTRL["ThrustThetaController<br/>wrapAngleToPi + PID"]
    CTRL -->|"[Fx_cmd; tau_z_cmd]"| ALLOC["ControlAllocator<br/>Mixer + Saturation"]
    ALLOC -->|"[F_L; F_R]"| ROBOT["InWheelRobot2D<br/>RK4 Planar Dynamics"]
    ROBOT -->|"x_true"| IMU["IMUSensor2D<br/>Noisy Strapdown IMU"]
    ROBOT -->|"x_true"| BEAC["RangeBearingSensor2D<br/>Fixed Beacon Array"]
    IMU -->|"a_meas, omega_z_meas"| EKF["KalmanFilter2D<br/>6-State EKF"]
    BEAC -->|"ranges, bearings,<br/>visibleMask"| ML["MultilaterationEstimator<br/>NLLS + Covariance"]
    ML -->|"p_ml, R_pos"| EKF
    EKF -->|"x_hat (enabled) / x_true (disabled)"| GUID
    EKF -->|"x_hat (enabled) / x_true (disabled)"| CTRL
    GUID -.->|"e_y, s, p_la"| LOG["Simulator History<br/>& 12 Dedicated Figures"]
    ALLOC -.->|"invert([F_L; F_R])"| LOG
    ROBOT -.->|"x_true & KE"| LOG
    IMU -.->|"raw IMU"| LOG
    BEAC -.->|"beacon measurements"| LOG
    ML -.->|"p_ml, R_pos, innovation"| LOG
    EKF -.->|"x_hat, P"| LOG
```

```text
pid_test_project/
├── main.m                        # Root entry point (dynamic addpath, wiring, guided run)
├── README.md                     # Project documentation (this file)
├── mdl/
│   └── init_robot_params.m       # Config: robot, control, path, guidance, sim, imu, ekf, beacons, flags
└── src/
    ├── SplinePath2D.m            # Two-pass C² arc-length cubic spline, projection & look-ahead
    ├── GuidanceController.m      # LOS / look-ahead guidance, curvature slowdown & goal taper
    ├── ThrustThetaController.m   # Wrapped-angle heading PID & speed PID with anti-windup
    ├── ControlAllocator.m        # Differential-drive mixer matrix, saturation & inverse
    ├── InWheelRobot2D.m          # 6-state planar rigid-body dynamics (RK4) & kinetic energy
    ├── IMUSensor2D.m             # Noisy body-frame accelerometer & gyro sensor model
    ├── RangeBearingSensor2D.m    # Noisy range/bearing fixed beacon array model
    ├── MultilaterationEstimator.m# Weighted NLLS fix + analytical covariance propagation
    ├── KalmanFilter2D.m          # 6-state EKF with IMU prediction & Joseph position/gyro updates
    ├── Simulator.m               # Orchestrator, closed loop, beacon updates, logging & 12 figs
    ├── SplinePath2DTest.m        # Unit tests for interpolation, invariants, curvature & errors
    ├── GuidanceTest.m            # Unit tests for LOS, curvature scaling, goal stop & closed loop
    ├── AllocatorTest.m           # Unit tests for mixer round-trip & saturation clamping
    ├── ControllerTest.m          # Unit tests for angle wrapping, PID & anti-windup
    ├── Robot2DTest.m             # Unit tests for physical invariants & legacy simulation
    ├── IMUTest.m                 # Unit tests for exact accelerations, bias, seeding & errors
    ├── RangeBearingSensor2DTest.m# Unit tests for beacon ranges, bearings, masking & errors
    ├── MultilaterationEstimatorTest.m # Unit tests for NLLS fixes, covariance & closed loop
    └── KalmanFilter2DTest.m      # Unit tests for EKF drift, PSD covariance & closed loop
```

---

## Configuration Parameters

Defined in `mdl/init_robot_params.m`:

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.robot.m` | `(1,1) double` | `15.0` | kg | Robot mass |
| `config.robot.I_z` | `(1,1) double` | `0.75` | kg·m² | Yaw moment of inertia |
| `config.robot.L` | `(1,1) double` | `0.50` | m | Wheel track width |
| `config.robot.c_u` | `(1,1) double` | `4.0` | N·s/m | Surge linear damping |
| `config.robot.c_v` | `(1,1) double` | `375.0` | N·s/m | Sway viscous friction damping (high lateral tire grip, $\tau_v = m/c_v = 0.04\text{ s}$) |
| `config.robot.c_r` | `(1,1) double` | `1.5` | N·m·s/rad | Yaw rotational damping |
| `config.robot.F_min` | `(1,1) double` | `-40.0` | N | Minimum wheel thrust per motor |
| `config.robot.F_max` | `(1,1) double` | `40.0` | N | Maximum wheel thrust per motor |
| `config.robot.x0` | `(6,1) double` | `zeros(6,1)` | m, rad, m/s, rad/s | Initial state `[x; y; psi; u; v; r]` |
| `config.control.Kp_psi` | `(1,1) double` | `18.0` | N·m/rad | Heading proportional gain |
| `config.control.Ki_psi` | `(1,1) double` | `0.5` | N·m/(rad·s) | Heading integral gain |
| `config.control.Kd_psi` | `(1,1) double` | `6.0` | N·m·s/rad | Heading derivative gain |
| `config.control.Kp_u` | `(1,1) double` | `15.0` | N·s/m | Speed P gain (`computeFromSpeed`) |
| `config.control.Ki_u` | `(1,1) double` | `2.0` | N/m | Speed I gain (`computeFromSpeed`) |
| `config.control.Kd_u` | `(1,1) double` | `0.5` | N·s²/m | Speed D gain (`computeFromSpeed`) |
| `config.control.Fx_limit` | `(1,1) double` | `80.0` | N | Symmetric `F_x` command clamp |
| `config.control.tau_limit` | `(1,1) double` | `18.0` | N·m | Symmetric yaw torque clamp |
| `config.control.integral_limit_psi` | `(1,1) double` | `2.0` | rad·s | Heading integral clamp |
| `config.control.integral_limit_u` | `(1,1) double` | `10.0` | m | Speed integral clamp |
| `config.control.enableAntiWindup` | `(1,1) logical` | `true` | — | Enables integral & conditional anti-windup |
| `config.path.waypoints` | `Nx2` (or `2xN`) `double` | 7-point S-curve | m | Ordered `[x_w, y_w]` waypoints |
| `config.path.ds` | `(1,1) double` | `0.05` | m | Uniform spline sampling resolution |
| `config.path.T_nom` | `(1,1) double` | `16.0` | N | Nominal cruise thrust |
| `config.guidance.L_d` | `(1,1) double` | `1.5` | m | Look-ahead distance |
| `config.guidance.T_nom` | `(1,1) double` | `16.0` | N | Nominal cruise thrust (mirrors `config.path.T_nom`) |
| `config.guidance.r_goal` | `(1,1) double` | `0.50` | m | Goal tolerance & thrust slowdown radius |
| `config.guidance.k_kappa` | `(1,1) double` | `2.0` | m | Curvature-based thrust slowdown gain |
| `config.guidance.k_ey` | `(1,1) double` | `0.25` | 1/m | Optional cross-track thrust scaling gain |
| `config.guidance.useCrossTrackScaling` | `(1,1) logical` | `false` | — | Enables cross-track error slowdown factor |
| `config.guidance.debug` | `(1,1) logical` | `false` | — | Per-step guidance logging |
| `config.sim.dt` | `(1,1) double` | `0.005` | s | RK4 integration time step ($\le 0.2\,\tau_v$ for lateral grip stability) |
| `config.sim.t_end` | `(1,1) double` | `20.0` | s | Maximum simulation duration |
| `config.sim.times` | `1xN double` | `[0, 5, 10, 15]` | s | Legacy schedule switch timestamps |
| `config.sim.T_ref` | `1xN double` | `[20, 20, 15, 0]` | N | Legacy schedule thrust sequence |
| `config.sim.theta_ref` | `1xN double` | `[0, pi/2, -3*pi/4, -3*pi/4]` | rad | Legacy schedule heading sequence |
| `config.imu.accel_noise_std` | `(1,1) double` | `0.15` | m/s² | Accelerometer white-noise standard deviation $\sigma_a$ |
| `config.imu.gyro_noise_std` | `(1,1) double` | `0.01` | rad/s | Gyro white-noise standard deviation $\sigma_g$ |
| `config.imu.accel_bias` | `(2,1) double` | `[0.02; -0.015]` | m/s² | Constant body-frame accelerometer bias $\mathbf{b}_a$ |
| `config.imu.gyro_bias` | `(1,1) double` | `0.002` | rad/s | Constant gyro bias $b_g$ |
| `config.imu.seed` | integer scalar | `42` | — | Deterministic RNG seed for noise stream |
| `config.imu.debug` | `(1,1) logical` | `false` | — | Per-sample IMU logging |
| `config.ekf.x0_hat` | `(6,1) double` | `config.robot.x0` | m, rad, m/s, rad/s | Initial EKF state estimate $\hat{\mathbf{x}}_0$ |
| `config.ekf.P0` | `(6,6) double` | `diag([1e-4, 1e-4, 1e-5, 1e-4, 1e-4, 1e-5])` | mixed SI² | Positive-definite initial error covariance |
| `config.ekf.Q` | `(6,6)` or `(3,3) double` | `diag([1e-9, 1e-9, 1e-8, 1e-6, 1e-6, 1e-4])` | mixed SI² | State process covariance or IMU-mapped input covariance |
| `config.ekf.R_gyro` | `(1,1) double` | `1e-4` | (rad/s)² | Scalar gyro yaw-rate measurement variance; `NaN`/`Inf` disables update |
| `config.ekf.enabled` | `(1,1) logical` | `true` | — | `true`: feedback `x_hat`; `false`: nominal `x_true` |
| `config.ekf.debug` | `(1,1) logical` | `false` | — | Per-step EKF logging |
| `config.beacons.enabled` | `(1,1) logical` | `true` | — | `true`: beacon-aided global updates; `false`: IMU-only dead reckoning |
| `config.beacons.positions` | `Mx2 double` | `[-2,-3; 10,12; 22,-4; 28,10]` | m | Fixed beacon coordinates $[x_b, y_b]$ ($M \ge 2$ recommended) |
| `config.beacons.range_noise_std` | `(1,1) double` | `0.15` | m | Beacon range white-noise standard deviation $\sigma_r$ |
| `config.beacons.bearing_noise_std` | `(1,1) double` | `deg2rad(2.0)` | rad | Beacon body-bearing white-noise standard deviation $\sigma_\alpha$ |
| `config.beacons.update_period` | `(1,1) double` | `0.2` | s | Global multilateration/EKF update period (`5 Hz`) |
| `config.beacons.max_range` | `(1,1) double` | `Inf` | m | Beacon visibility range limit (`Inf` = all visible) |
| `config.beacons.seed` | integer scalar | `101` | — | Deterministic RNG seed for beacon noise stream |
| `config.beacons.debug` | `(1,1) logical` | `false` | — | Per-measurement beacon logging |
| `config.debug` | `(1,1) logical` | `true` | — | High-level progress logging |
| `config.terminal.plot` | `(1,1) logical` | `true` | — | Enables 12 dedicated post-simulation diagnostic figures |

---

## Quickstart

### 1. Run the Guided Closed-Loop Simulation
From MATLAB (R2023b+ or MATLAB Online) inside `pid_test_project/`:

```matlab
main
```

Because `main.m` runs as a script starting with `close all; clear; clc;`, all objects and logged telemetry (`config`, `path`, `guidance`, `controller`, `allocator`, `robot`, `imu`, `ekf`, `beacons`, `mlEstimator`, `sim`, and `results`) remain in the base workspace after execution.

Builds the 7-waypoint S-curve spline (`~28.8 m` arc length), runs closed-loop LOS guidance through the PID controller, mixer, and RK4 robot plant with noisy-IMU EKF prediction and periodic beacon-aided global position updates, stops early upon entering `r_goal` (or runs to `t_end`), and opens **12 dedicated standalone diagnostic figures** (no subplot grids, gated behind `config.terminal.plot`):

1. **Fig 1 — 2D XY Path Following & Orientation Vectors:** discrete waypoints, smooth spline curve, actual trajectory, goal zone circle, Start/End markers, and fixed-length heading ($\psi$, orange) and course ($\chi$, cyan) `quiver` arrows with `axis equal`.
2. **Fig 2 — Angle Tracking:** consistently aligned/unwrapped path tangent $\theta_p(t)$, LOS command $\theta_{\text{cmd}}(t)$, robot heading $\psi(t)$, and course angle $\chi(t)$ [deg] vs. time.
3. **Fig 3 — Sideslip Angle & Curvature Coupling:** dual-axis plot of sideslip $\beta(t)$ [deg] and signed path curvature $\kappa(t)$ [1/m] vs. time.
4. **Fig 4 — Cross-Track & Heading Errors:** dual-axis plot of $e_y(t)$ [m] and wrapped $e_\psi(t)$ [deg] vs. time with a zero reference line.
5. **Fig 5 — Body-Frame Velocities:** surge $u(t)$ and sway $v(t)$ [m/s] (left axis) with yaw rate $r(t)$ [rad/s] (right axis).
6. **Fig 6 — Individual Wheel Thrusts & Saturation Limits:** $F_L(t), F_R(t)$ [N], saturation bounds $F_{\min}, F_{\max}$, and dotted total thrust command $T_{\text{cmd}}(t)$ [N].
7. **Fig 7 — Kinetic Energy Breakdown:** translational, rotational, and total kinetic energy [J] vs. time.
8. **Fig 8 — True vs. Estimated Trajectory & Path Degradation:** spline path, waypoints, goal zone, true robot trajectory $\mathbf{x}_{\mathrm{true}}(t)$, and EKF-believed trajectory $\hat{\mathbf{x}}(t)$ on equal axes; shows the true robot diverging from the spline while the estimator believes it is still tracking it.
9. **Fig 9 — Estimation Errors & 3-Sigma Covariance Bounds:** position errors $x - \hat{x}$ and $y - \hat{y}$ [m], Euclidean position drift $\|\mathbf{p} - \hat{\mathbf{p}}\|$ [m], and $\pm 3\sqrt{\mathrm{diag}(\mathbf{P})}$ covariance envelopes.
10. **Fig 10 — Heading Estimation & IMU Measurements:** true vs. estimated heading $\psi$ and $\hat{\psi}$ [deg] with raw gyro yaw-rate [rad/s] and accelerometer [m/s²] signals.
11. **Fig 11 — Beacon Geometry & Multilateration Fixes:** spline path, fixed beacon markers labeled `B1`..`BM`, true trajectory $\mathbf{x}_{\mathrm{true}}$, EKF estimate $\hat{\mathbf{x}}$, raw multilateration fixes $\mathbf{p}_{ml}$ as scatter markers, and sampled 2-$\sigma$ covariance ellipses derived from the propagated $\mathbf{R}_{pos}$ on equal axes (`axis equal`).
12. **Fig 12 — Propagated Multilateration Error vs. EKF Position Uncertainty:** time series of actual multilateration error $\|\mathbf{p}_{ml} - \mathbf{p}_{\mathrm{true}}\|$ [m], propagated 1-$\sigma$ and 2-$\sigma$ bounds $\sqrt{\mathrm{tr}(\mathbf{R}_{pos})}$ [m] and $2\sqrt{\mathrm{tr}(\mathbf{R}_{pos})}$ [m], and EKF position error $\|\hat{\mathbf{p}} - \mathbf{p}_{\mathrm{true}}\|$ [m] vs. time [s], showing bounded global localization relative to IMU-only drift.

In legacy command-schedule mode (no `SplinePath2D`/`GuidanceController`), Figures 1, 2, 5, 6, 7, and (when an EKF is configured) 8–10 are generated automatically; Figures 11–12 are added when beacon updates are active.

### 2. Run the Full Unit Test Suite

```matlab
addpath(genpath(pwd));
results = runtests({'SplinePath2DTest', 'GuidanceTest', 'AllocatorTest', ...
    'ControllerTest', 'Robot2DTest', 'IMUTest', 'RangeBearingSensor2DTest', ...
    'MultilaterationEstimatorTest', 'KalmanFilter2DTest'});
disp(table(results));
```

---

## Validation & Expected Results

### Guided S-Curve Path Following (Nominal Config with `config.ekf.enabled = false`)
Analytical pre-flight simulation with identical not-a-knot cubic spline, LOS guidance, PID, mixer, and RK4 equations (`dt = 0.005 s`, `c_v = 375.0 N·s/m`, `tau_v = 0.04 s`, `L_d = 1.5 m`, `T_nom = 16.0 N`, `k_kappa = 2.0 m`, `r_goal = 0.50 m`):
- **Path geometry:** total arc length `~28.80 m`, peak curvature `|kappa| ≈ 0.48 1/m`, $C^2$ curvature continuity at interior waypoint knots (`max |Delta kappa| < 1e-6 1/m`), unit-speed error `max ||dp/ds| - 1| < 1e-4`.
- **Goal arrival:** reached at `t ≈ 12.86 s` (`d_goal ≤ 0.50 m`), well before `t_end = 20.0 s`.
- **Tracking accuracy & lateral grip:** `max |e_y| ≈ 0.20 m`, `RMS(e_y) ≈ 0.10 m`, `max |beta| ≈ 2.44 deg` (reduced from `~32.9 deg` at `c_v = 25.0 N·s/m`), `max |v| ≈ 0.11 m/s`.
- **Actuator limits:** zero saturation steps (`0`), thrusts strictly inside `[-40, +40] N`.

### Closed-Loop Dead-Reckoning vs. Beacon-Aided Behavior
- **IMU-only baseline (`config.beacons.enabled = false`, `config.ekf.enabled = true`):** no external position or odometry correction is applied. Accelerometer and gyro biases accumulate through strapdown integration, so the Euclidean position error $\|\mathbf{p} - \hat{\mathbf{p}}\|$ grows over time and `trace(P)` increases monotonically. Because guidance and heading control consume $\hat{\mathbf{x}}$, the robot steers relative to its drifting estimate: Figure 8 shows the true trajectory departing from the spline while the EKF trajectory remains on the believed path, Figure 9 shows estimation error versus $\pm 3\sigma$ covariance envelopes, and Figure 10 shows true/estimated heading with raw IMU signals. The simulation remains finite and bounded; it may terminate at `t_end` rather than early `r_goal` arrival because the estimated or true position no longer reaches the goal zone together.
- **Beacon-aided (`config.beacons.enabled = true`, default):** every `config.beacons.update_period` (default `0.2 s`), visible beacon ranges and body bearings are sampled, multilateration computes $\mathbf{p}_{ml}$ and its propagated $\mathbf{R}_{pos}$, and the EKF applies `updatePosition` with that covariance. Global position errors remain bounded instead of drifting, `trace(P)` decreases at each position update and grows between updates, and the expected trend is a strictly smaller final and RMS position estimation error than the IMU-only baseline, as asserted by the closed-loop unit test. Figure 11 visualizes beacon geometry, fixes, and covariance ellipses; Figure 12 compares the actual multilateration error against its propagated uncertainty bound and the resulting EKF position error.

### Unit Test Coverage
- **`SplinePath2DTest`:** exact waypoint interpolation (`Nx2` and `2xN`), collinear straight-line invariants (`kappa = 0`, constant heading), CCW/CW circular arc curvature (`±1/R` within `5e-3`), closest-point projection & cross-track error sign, look-ahead clamping, and validation errors (`InsufficientWaypoints`, `DuplicateWaypoints`, `InvalidLookahead`).
- **`GuidanceTest`:** LOS bearing alignment on/off path, zero cross-track error on-path, exact curvature slowdown formula, thrust taper inside `r_goal` down to `0 N` at goal, optional cross-track scaling, error handling (`MissingConfig`, `InvalidLookahead`, `InvalidValue`, `InvalidGuidanceConfig`), and full end-to-end guided simulation (nominal truth feedback).
- **`IMUTest`:** zero-noise/zero-bias exact analytical body accelerations including the $u r$ centripetal coupling, bias injection, deterministic seeded noise and stream reset, and validation error identifiers.
- **`RangeBearingSensor2DTest`:** zero-noise exact ranges and wrapped body-frame bearings, bearing wrapping across $\pm\pi$, `max_range` visibility masking and `NaN` entries, deterministic seeded noise and `reset`, and validation error identifiers.
- **`MultilaterationEstimatorTest`:** zero-noise exact position recovery within `1e-6 m` for $M = 2, 3, 4$, range-only mode and insufficient-beacon error, covariance trace scaling quadratically with noise standard deviation (doubling $\sigma_r$ quadruples `trace(R_pos)`), larger covariance for collinear/clustered poor geometry, validation errors, and closed-loop beacon-aided error strictly below IMU-only dead reckoning.
- **`KalmanFilter2DTest`:** zero-noise EKF short-run agreement with ground truth, dead-reckoning position drift and monotonic covariance trace growth under noise/bias, symmetry and positive semi-definiteness of `P`, heading wrapping and gyro update, `updatePosition` trace shrinkage with Joseph-form symmetry/PSD and validation errors, closed-loop estimated-state feedback completion, and invalid dimension/covariance error handling.
- **`AllocatorTest`, `ControllerTest`, `Robot2DTest`:** mixer round-trip & saturation, angle wrapping & anti-windup, equal/opposite wheel thrust invariants, kinetic energy conservation/dissipation, and legacy schedule simulation.

