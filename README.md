# 2D Planar Differential-Drive Robot Documentation

[Quickstart](#quickstart) · [Theory and citations](#theory--citations) · [Architecture](#architecture--file-map) · [Configuration](#configuration-parameters) · [Validation](#validation--expected-results)

## Overview

![Guidance Thought Process Animation](obstacle_avoidance_guidance.gif)

This project models, guides, allocates, controls, and simulates a **2D planar differential-drive robot with in-wheel motors**. A snapshot-based A* planner produces a polyline from a configurable start position to an end pose. A look-ahead / Line-of-Sight (LOS) guidance controller (`GuidanceController`) computes thrust magnitude $`T_{\text{cmd}}`$ [N] and desired heading $`\theta_{\text{cmd}}`$ [rad] commands, which feed a wrapped-angle PID controller with anti-windup (`ThrustThetaController`), a differential-drive control allocator (`ControlAllocator`), and 4th-order Runge-Kutta (RK4) rigid-body dynamics (`InWheelRobot2D`).

The closed loop also includes a noisy strapdown 2D IMU sensor model (`IMUSensor2D`), a configurable fixed beacon array (`RangeBearingSensor2D`), a weighted nonlinear least-squares multilateration estimator (`MultilaterationEstimator`), and a 6-state Extended Kalman Filter (`KalmanFilter2D`). IMU prediction runs at every time step, producing IMU-only dead reckoning that naturally drifts. When `config.beacons.enabled = true`, the EKF is periodically corrected by a global 2D position fix $`\mathbf{p}_{ml}`$ computed from noisy beacon ranges and body-frame bearings, with an analytically propagated position covariance $`\mathbf{R}_{pos}`$ (not a hardcoded constant) applied through the Joseph-form update `KalmanFilter2D.updatePosition`. Setting `config.beacons.enabled = false` isolates the drifting IMU-only dead-reckoning baseline so both modes can be compared directly. `GuidanceController` and `ThrustThetaController` consume the estimated state $`\hat{\mathbf{x}}`$ when `config.ekf.enabled = true` (or the true state $`\mathbf{x}_{\mathrm{true}}`$ when disabled for nominal comparison), closing the loop on the estimate.

The closed loop supports static and moving circular obstacles (`ObstacleField2D`). Guidance uses only snapshots of obstacle centers and radii. The default artificial potential field (APF) controller provides reactive avoidance between plans. Select `config.obstacles.method = 'vo'` to use velocity obstacles instead. Both modes log the guidance vectors for the live guidance animation alongside obstacle centers, true minimum clearance, and collision flags.

The codebase follows MATLAB R2023b+ OOP engineering standards: strict `arguments` validation, explicit valid defaults on all constrained `classdef` properties, custom error identifiers, SI physical units, decoupled configuration, optional diagnostic plots, and `matlab.unittest.TestCase` verification—using **only base MATLAB** (no Curve Fitting, Mapping, or Optimization Toolboxes required).

---

## Theory & Citations

### Coordinate Convention & State Vector

Following right-handed planar body-frame notation (Fossen, 2011, 2021):

- **Inertial frame $`\{n\}`$:** $`X`$ forward, $`Y`$ left, $`Z`$ up; yaw angle $`\psi`$ [rad] is positive counter-clockwise (CCW).
- **Body frame $`\{b\}`$:** surge velocity $`u`$ [m/s] forward, sway velocity $`v`$ [m/s] left, yaw rate $`r`$ [rad/s] positive CCW.
- **State vector:** $`\mathbf{x} = [x,\, y,\, \psi,\, u,\, v,\, r]^\top \in \mathbb{R}^6`$.

### Planar Kinematics & Rigid-Body Dynamics

The continuous-time equations of motion driven by left and right wheel thrusts $`F_L, F_R`$ [N] (Siegwart et al., 2011; Fossen, 2011) are:

**Kinematics:**

```math
\dot{x} = u \cos\psi - v \sin\psi, \qquad \dot{y} = u \sin\psi + v \cos\psi, \qquad \dot{\psi} = r
```

**Body-Frame Kinetics:**

```math
m(\dot{u} - v r) = (F_L + F_R) - c_u u
```

```math
m(\dot{v} + u r) = -c_v v
```

```math
I_z \dot{r} = \frac{L}{2}(F_R - F_L) - c_r r
```

where $`m > 0`$ is mass [kg], $`I_z > 0`$ is yaw inertia [kg·m²], $`L > 0`$ is wheel track width [m], $`c_u, c_v \ge 0`$ are linear damping coefficients [N·s/m], and $`c_r \ge 0`$ is yaw damping [N·m·s/rad].

### Snapshot-Based A* Planning

Set the start position and end pose in `config.planner.start_pos` and `config.planner.end_pose` in `mdl/init_robot_params.m`. The planner and reactive guidance consume snapshots of obstacle centers and radii. Online replanning starts from the current feedback position, which is the EKF position when enabled.

| Setting in `config.planner` | Default | Description |
| --- | --- | --- |
| `enabled` | `true` | Use A* in `main`. Turn it off to run the legacy spline. |
| `mode` | `'online'` | Use `'offline'` for a single initial plan. Online mode also responds to an obstructed remaining route and replans on the configured schedule. |
| `start_pos` | `[0; 0]` m | Initial robot position |
| `end_pose` | `[24; 4; 0]` | Goal position in meters and heading in radians |
| `grid_bounds` | `[-4; 28; -4; 12]` m | Minimum and maximum coordinates along each axis |
| `resolution` | `0.40` m | Square grid cell width |
| `replan_period` | `0.50` s | Online periodic replan interval |
| `smooth_path` | `true` | Prune grid waypoints with clear line-of-sight shortcuts |
| `goal_pos_tol` | `0.35` m | Stop once the feedback distance to the goal is strictly below this threshold |
| `require_goal_yaw` | `false` | Also require the requested heading before stopping |
| `goal_yaw_tol` | `deg2rad(5)` | Goal heading tolerance |
| `inflate_margin` | `0.60` m | Planner inflation beyond obstacle and robot radii |

A cell is occupied if its square intersects an inflated obstacle disk. The octile heuristic uses grid index differences $\Delta i$ and $\Delta j$ and cell width $\rho$.

$$
\begin{aligned}
R_{\mathrm{plan},i} &= r_i + r_{\mathrm{robot}} + \delta_{\mathrm{inflate}}, \\
h &= \rho\left(\max(|\Delta i|,|\Delta j|) + (\sqrt{2}-1)\min(|\Delta i|,|\Delta j|)\right).
\end{aligned}
$$

The search forbids a diagonal move if either adjacent orthogonal cell is occupied. Smoothing keeps straight segments clear of occupied cells and inflated disks. Blocked endpoints snap to the nearest free cell, and reachable exact endpoints are retained when their grid connectors are clear. A failed initial plan raises `AStarPlanner2D:NoPathFound` in the simulator. After a failed online replan, the simulator suppresses positive thrust while waiting for the next successful plan.

Guidance projects the feedback position onto the active polyline and evaluates a look-ahead point at station $s^\star = \min(s_{\mathrm{closest}} + L_d, s_{\mathrm{total}})$. It slows near the goal and commands zero thrust once the feedback distance to the requested goal is strictly below `goal_pos_tol`. With `require_goal_yaw = true`, the simulator waits at zero thrust for the wrapped yaw error to fall within `goal_yaw_tol`. A snapped planner endpoint leaves the goal distance measured to the originally requested position.

The live animation updates the route in place. The obstacle trajectory plot shows the last active route, the configured start, and the end heading arrow. `results.planner.attempts` records each timestamp, trigger, planning time, expanded node count, success flag, and route snapshot. `results.planner.summary` reports initial and final active route lengths, distance traveled, replan totals and mean time, final true and feedback pose errors, minimum true clearance, and the number of simulation samples in collision. Run `main` with each mode to compare the summaries.

### Two-Pass Arc-Length Cubic Spline (`SplinePath2D`)

Given ordered waypoints $`\{[x_i, y_i]^\top\}_{i=1}^{N}`$ with strictly positive segment lengths, `SplinePath2D` constructs a $`C^2`$ not-a-knot cubic spline (de Boor, 2001) in two passes using base-MATLAB `spline`, `unmkpp`, `mkpp`, and `ppval`:

1. **Chord-length pass:** Build preliminary splines $`x(t), y(t)`$ parameterized by cumulative chord length $`t_i = \sum_{j=1}^{i-1} \|\mathbf{p}_{j+1} - \mathbf{p}_j\|_2`$.
2. **Arc-length pass:** Densely sample each segment (retaining every exact original waypoint coordinate), integrate cumulative true arc length

   ```math
   s(t) = \int_0^t \sqrt{\left(\frac{dx}{d\tau}\right)^2 + \left(\frac{dy}{d\tau}\right)^2}\,d\tau
   ```

   and refit $`x(s), y(s)`$ directly against $`s \in [0, s_{\text{total}}]`$.

This guarantees exact interpolation through every waypoint while keeping $`\|\mathbf{p}'(s)\|_2 \approx 1`$. First and second derivatives $`x'(s), y'(s), x''(s), y''(s)`$ are evaluated analytically from differentiated piecewise-polynomial coefficients.

**Unit tangent, path heading, and signed curvature:**

```math
\mathbf{t}(s) = \frac{[x'(s);\, y'(s)]}{\sqrt{x'(s)^2 + y'(s)^2}}, \qquad \theta_p(s) = \mathrm{atan2}(y'(s),\, x'(s))
```

```math
\kappa(s) = \frac{x'(s)y''(s) - y'(s)x''(s)}{\left(x'(s)^2 + y'(s)^2\right)^{3/2}}
```

With the right-handed CCW convention, $`\kappa(s) > 0`$ indicates a left (CCW) turn and $`\kappa(s) < 0`$ indicates a right (CW) turn.

**Closest-point projection & signed cross-track error:**

For robot position $`\mathbf{p} = [x;\, y]`$, the closest arc-length parameter $`s^\star = \arg\min_{s \in [0, s_{\text{total}}]} \|\mathbf{p} - \mathbf{p}(s)\|_2^2`$ is found by vectorized grid search (windowed around the previous hint `s_hint` with automatic global fallback) followed by bounded `fminbnd` refinement. Rotating into the path-tangent frame with left-hand unit normal $`\mathbf{n}(s^\star) = [-\sin\theta_p(s^\star);\, \cos\theta_p(s^\star)]`$ yields the signed cross-track error (Fossen, 2011, 2021):

```math
e_y = (\mathbf{p} - \mathbf{p}(s^\star))^\top \mathbf{n}(s^\star) = -(x - x(s^\star))\sin\theta_p(s^\star) + (y - y(s^\star))\cos\theta_p(s^\star)
```

Hence $`e_y > 0`$ when the robot lies to the **left** of the path, and $`e_y < 0`$ when to the **right**.

### Line-of-Sight / Look-Ahead Guidance Law (`GuidanceController`)

Following Fossen (2011, 2021) look-ahead LOS guidance and Coulter (1992) pure pursuit, the target point lies a fixed arc-length look-ahead distance $`L_d > 0`$ ahead of the projected point:

```math
\begin{aligned}
s_{\text{la}} &= \min\!\left(s^\star + L_d,\, s_{\text{total}}\right), \\
\mathbf{p}_{\text{la}} &= \begin{bmatrix} x_{\text{la}} \\ y_{\text{la}} \end{bmatrix} = \mathbf{p}(s_{\text{la}})
\end{aligned}
```

**Desired heading command:**

```math
\theta_{\text{cmd}} = \mathrm{atan2}(y_{\text{la}} - y,\, x_{\text{la}} - x)
```

(falling back cleanly to the path tangent $`\theta_p(s_{\text{la}})`$ if $`\|\mathbf{p}_{\text{la}} - \mathbf{p}\|_2 \le 10^{-9}\text{ m}`$).

**Curvature-aware thrust command with goal ramp-down:**

Let $`\kappa_{\text{eff}} = \max(|\kappa(s^\star)|,\, |\kappa(s_{\text{la}})|)`$ and $`d_{\text{goal}} = \|\mathbf{p}(s_{\text{total}}) - \mathbf{p}\|_2`$. Then:

```math
T_{\text{cmd}} = T_{\text{nom}} \cdot \underbrace{\frac{1}{1 + k_\kappa \kappa_{\text{eff}}}}_{f_\kappa} \cdot f_{e_y} \cdot f_{\text{goal}}
```

where:

- $`f_{e_y} = \frac{1}{1 + k_{e_y}|e_y|}`$ if `useCrossTrackScaling` is enabled, otherwise $`1`$.
- $`f_{\text{goal}} = \mathrm{clip}(d_{\text{goal}} / r_{\text{goal}},\, 0,\, 1)`$ when near the end of the path ($`s_{\text{total}} - s^\star \le \max(2 r_{\text{goal}}, L_d)`$ and $`d_{\text{goal}} < r_{\text{goal}}`$), smoothly ramping thrust to zero at the final waypoint.
- `goalReached` becomes `true` once $`d_{\text{goal}} \le r_{\text{goal}}`$ near the end of the path, allowing `Simulator` to exit early cleanly.

### Wrapped-Angle Heading PID Control Law & Anti-Windup

To avoid $`358^\circ`$ unwinding across $`\pm\pi`$, heading error is wrapped via base-MATLAB `atan2`:

```math
e_\psi = \mathrm{atan2}\!\left(\sin(\theta_{\text{cmd}} - \psi),\, \cos(\theta_{\text{cmd}} - \psi)\right) \in [-\pi, \pi]
```

Yaw torque follows the PID law with integral clamping, conditional anti-windup under saturation, first-step derivative kick suppression, and wrapped error differences (Åström & Murray, 2008).

### Differential-Drive Control Allocation (Mixer) Matrix

Given desired wrench $`[F_x;\, \tau_z]`$ (Siegwart et al., 2011):

```math
\begin{aligned}
\begin{bmatrix} F_L \\ F_R \end{bmatrix} &= \mathbf{B}^{-1} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix} = \begin{bmatrix} \frac{1}{2} & -\frac{1}{L} \\ \frac{1}{2} & \frac{1}{L} \end{bmatrix} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix}, \\
F_{w,\text{sat}} &= \mathrm{clip}(F_w,\, F_{\min},\, F_{\max})
\end{aligned}
```

Actual post-saturation wrench is recovered via $`\mathbf{B} = \begin{bmatrix} 1 & 1 \\ -L/2 & L/2 \end{bmatrix}`$, satisfying $`\mathbf{B}\mathbf{B}^{-1} = \mathbf{I}_2`$.

### Noisy 2D IMU Sensor Model (`IMUSensor2D`)

The IMU samples the true body-frame specific force and yaw rate from the plant state derivative $`\dot{\mathbf{x}}_{\mathrm{true}} = [\dot{x}, \dot{y}, \dot{\psi}, \dot{u}, \dot{v}, \dot{r}]^\top`$ (Groves, 2013; Farrell, 2008):

```math
a_{x,\mathrm{true}} = \dot{u} - v r, \qquad a_{y,\mathrm{true}} = \dot{v} + u r, \qquad \omega_{z,\mathrm{true}} = r
```

The measured signals add independent zero-mean Gaussian white noise and optional constant biases:

```math
\begin{aligned}
\tilde{\mathbf{a}} &= \begin{bmatrix} a_{x,\mathrm{true}} \\ a_{y,\mathrm{true}} \end{bmatrix} + \mathbf{b}_a + \mathbf{n}_a, \\
\tilde{\omega}_z &= \omega_{z,\mathrm{true}} + b_g + n_g
\end{aligned}
```

where $`\mathbf{n}_a \sim \mathcal{N}(\mathbf{0}, \sigma_a^2 \mathbf{I}_2)`$ [$`\mathrm{m/s^2}`$] and $`n_g \sim \mathcal{N}(0, \sigma_g^2)`$ [$`\mathrm{rad/s}`$]. Noise is drawn from a private, explicitly seeded Mersenne Twister stream (`config.imu.seed`), so runs are reproducible without modifying the global MATLAB RNG state.

### Dead-Reckoning Extended Kalman Filter (`KalmanFilter2D`)

The EKF estimates the 6-state vector $`\hat{\mathbf{x}} = [\hat{x}, \hat{y}, \hat{\psi}, \hat{u}, \hat{v}, \hat{r}]^\top`$ and its covariance $`\mathbf{P} \in \mathbb{R}^{6 \times 6}`$ using only the noisy IMU measurements $`[\tilde{a}_x, \tilde{a}_y, \tilde{\omega}_z]^\top`$ as strapdown inputs. The discrete-time prediction with time step $`\Delta t`$ is:

```math
\hat{\mathbf{x}}_{k+1} = \hat{\mathbf{x}}_k + \Delta t \begin{bmatrix} \hat{u}\cos\hat{\psi} - \hat{v}\sin\hat{\psi} \\ \hat{u}\sin\hat{\psi} + \hat{v}\cos\hat{\psi} \\ \tilde{\omega}_z \\ \tilde{a}_x + \hat{v}\tilde{\omega}_z \\ \tilde{a}_y - \hat{u}\tilde{\omega}_z \\ 0 \end{bmatrix}
```

The estimated heading is wrapped to $`[-\pi, \pi]`$ via $`\mathrm{atan2}(\sin\hat{\psi}, \cos\hat{\psi})`$ (equivalent to `wrapToPi` without the Mapping Toolbox). The analytical state-transition Jacobian is $`\mathbf{F} = \mathbf{I}_6 + \Delta t\,\mathbf{A}`$, with

```math
\mathbf{A} = \begin{bmatrix}
0 & 0 & -(\hat{u}\sin\hat{\psi} + \hat{v}\cos\hat{\psi}) & \cos\hat{\psi} & -\sin\hat{\psi} & 0 \\
0 & 0 & \hat{u}\cos\hat{\psi} - \hat{v}\sin\hat{\psi} & \sin\hat{\psi} & \cos\hat{\psi} & 0 \\
0 & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 & \tilde{\omega}_z & 0 \\
0 & 0 & 0 & -\tilde{\omega}_z & 0 & 0 \\
0 & 0 & 0 & 0 & 0 & 0
\end{bmatrix}
```

Covariance prediction is

```math
\mathbf{P}_{k+1} = \mathbf{F}\mathbf{P}_k\mathbf{F}^\top + \mathbf{Q}
```

where $`\mathbf{Q}`$ may be supplied as a $`6 \times 6`$ state process covariance or as a $`3 \times 3`$ IMU-input covariance mapped through an explicit matrix $`\mathbf{G}`$: $`\mathbf{P}_{k+1} = \mathbf{F}\mathbf{P}_k\mathbf{F}^\top + \mathbf{G}\mathbf{Q}_{\mathrm{imu}}\mathbf{G}^\top`$. An optional scalar gyro update on the yaw-rate state $`r`$ uses $`\mathbf{H} = [0, 0, 0, 0, 0, 1]`$ and the Joseph-form covariance update (Maybeck, 1979; Groves, 2013):

```math
\mathbf{P}^{+} = (\mathbf{I}_6 - \mathbf{K}\mathbf{H})\mathbf{P}^{-}(\mathbf{I}_6 - \mathbf{K}\mathbf{H})^\top + \mathbf{K} R_{\mathrm{gyro}} \mathbf{K}^\top
```

which preserves symmetry and positive semi-definiteness numerically.

**Divergence without external aiding:** when `config.beacons.enabled = false`, no position, GPS, or wheel-odometry measurement updates the EKF, so accelerometer and gyro biases enter through double integration. Constant accelerometer bias produces position error growing quadratically in time, gyro bias produces heading error growing linearly and lateral position error growing quadratically, and white noise produces a random-walk drift whose variance grows with time. The covariance trace $`\mathrm{tr}(\mathbf{P})`$ grows monotonically under prediction, yet bias-induced errors are not observable from IMU data alone. Feeding $`\hat{\mathbf{x}}`$ back to the guidance and control laws makes the robot steer according to its drifting belief: it follows the estimated trajectory while the true plant diverges from the spline. Setting `config.ekf.enabled = false` restores nominal ground-truth feedback for comparison.

### Beacon Range-Bearing Sensor Model (`RangeBearingSensor2D`)

The beacon sensor models $`M \ge 1`$ fixed beacons at global coordinates $`\mathbf{b}_i = [x_{b,i},\, y_{b,i}]^\top`$ [m] (default $`M = 4`$). From the true robot pose $`[x,\, y,\, \psi]^\top`$, each visible beacon produces a noisy range $`r_i`$ [m] and body-frame bearing $`\alpha_i`$ [rad] (Groves, 2013; Farrell, 2008):

```math
r_i = \sqrt{(x_{b,i} - x)^2 + (y_{b,i} - y)^2} + n_{r,i}
```

```math
\alpha_i = \mathrm{atan2}(y_{b,i} - y,\, x_{b,i} - x) - \psi + n_{\alpha,i}
```

where the measured bearing is wrapped to $`[-\pi, \pi]`$ via $`\mathrm{atan2}(\sin(\cdot), \cos(\cdot))`$, $`n_{r,i} \sim \mathcal{N}(0, \sigma_r^2)`$ with $`\sigma_r`$ = `config.beacons.range_noise_std` [m], and $`n_{\alpha,i} \sim \mathcal{N}(0, \sigma_\alpha^2)`$ with $`\sigma_\alpha`$ = `config.beacons.bearing_noise_std` [rad]. Noise is drawn from a private, explicitly seeded Mersenne Twister stream (`config.beacons.seed`). Beacons with measured range greater than `config.beacons.max_range` are marked invisible (`visibleMask = false`) and returned as `NaN`; sampling occurs every `config.beacons.update_period` [s] (default `0.2 s`, i.e. `5 Hz` at `dt = 0.005 s`).

### Weighted NLLS Multilateration & Covariance Propagation (`MultilaterationEstimator`)

Given the visible beacons and measurements, the estimator solves a weighted nonlinear least-squares (NLLS) problem (Marquardt, 1963; Beck et al., 2008). For full range-bearing mode with $`M \ge 2`$ beacons, the pose $`\mathbf{p} = [x,\, y,\, \psi]^\top`$ is estimated jointly (3-DOF) so bearing noise is coupled with heading uncertainty. For range-only mode ($`M \ge 3`$, empty bearings) or a single range-bearing beacon ($`M = 1`$), only $`\mathbf{p} = [x,\, y]^\top`$ is estimated (2-DOF) with $`\psi`$ fixed at `initGuess(3)`. Let the stacked measurement model be $`\mathbf{z} = \mathbf{h}(\mathbf{p}) + \mathbf{w}`$ with residual $`\mathbf{e} = \mathbf{z} - \mathbf{h}(\mathbf{p})`$ (bearings wrapped to $`[-\pi, \pi]`$) and diagonal sensor covariance $`\mathbf{R}_z = \mathrm{blkdiag}(\mathbf{R}_i)`$ where $`\mathbf{R}_i = \mathrm{diag}(\sigma_r^2, \sigma_\alpha^2)`$ for range-bearing mode or $`\mathbf{R}_i = \sigma_r^2`$ for range-only mode. Each damped Gauss-Newton / Levenberg-Marquardt iteration solves

```math
\begin{aligned}
\left(\mathbf{J}_h^\top \mathbf{W} \mathbf{J}_h + \lambda\,\mathrm{diag}(\mathbf{J}_h^\top \mathbf{W} \mathbf{J}_h)\right)\Delta\mathbf{p} &= \mathbf{J}_h^\top \mathbf{W}\mathbf{e}, \\
\mathbf{W} &= \mathbf{R}_z^{-1}
\end{aligned}
```

with adaptive damping $`\lambda`$, $`\mathbf{J}_h = \partial \mathbf{h}/\partial \mathbf{p}`$ evaluated at the current iterate, and heading wrapped after each step. For beacon $`i`$ with $`\Delta x_i = x_{b,i} - x`$ and $`\Delta y_i = y_{b,i} - y`$, the range and bearing Jacobian rows are

```math
\begin{aligned}
\frac{\partial r_i}{\partial (x, y)} &= \begin{bmatrix} -\Delta x_i / \rho_i & -\Delta y_i / \rho_i \end{bmatrix}, \\
\frac{\partial \alpha_i}{\partial (x, y, \psi)} &= \begin{bmatrix} \Delta y_i / \rho_i^2 & -\Delta x_i / \rho_i^2 & -1 \end{bmatrix}, \\
\rho_i &= \sqrt{\Delta x_i^2 + \Delta y_i^2}
\end{aligned}
```

At the converged estimate $`\hat{\mathbf{p}}`$, first-order error propagation gives the full parameter covariance (with `pinv` fallback if the normal matrix is ill-conditioned):

```math
\mathbf{\Sigma}_{est} = \left(\mathbf{J}_h^\top \mathbf{R}_z^{-1} \mathbf{J}_h\right)^{-1}
```

The 2×2 global position covariance is extracted as $`\mathbf{R}_{pos} = \mathbf{\Sigma}_{est}(1{:}2, 1{:}2)`$, alongside the optional 1×1 heading variance $`\mathbf{\Sigma}_{est}(3,3)`$ when heading is estimated. Dilution-of-precision diagnostics are exposed as `pdop` $`= \sqrt{\mathrm{tr}(\mathbf{R}_{pos})}`$ [m] and `gdop` $`= \sqrt{\mathrm{tr}(\mathbf{\Sigma}_{est})}`$ (mixed units when heading is estimated). Collinear or clustered beacons make $`\mathbf{J}_h^\top \mathbf{R}_z^{-1}\mathbf{J}_h`$ poorly conditioned and enlarge $`\mathbf{R}_{pos}`$.

### EKF Global Position Update (`KalmanFilter2D.updatePosition`)

When a multilateration fix is available, the EKF applies the global position measurement $`\mathbf{z}_{pos} = \mathbf{p}_{ml} = [x,\, y]^\top + \mathbf{v}_{pos}`$ with the **propagated** covariance $`\mathbf{R}_{pos}`$ from the estimator:

```math
\begin{aligned}
\mathbf{H} &= \begin{bmatrix} 1 & 0 & 0 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 & 0 & 0 \end{bmatrix}, \\
\mathbf{y} &= \mathbf{z}_{pos} - \mathbf{H}\hat{\mathbf{x}}, \\
\mathbf{S} &= \mathbf{H}\mathbf{P}\mathbf{H}^\top + \mathbf{R}_{pos}
\end{aligned}
```

```math
\begin{aligned}
\mathbf{K} &= \mathbf{P}\mathbf{H}^\top \mathbf{S}^{-1}, \\
\hat{\mathbf{x}}^{+} &= \hat{\mathbf{x}}^{-} + \mathbf{K}\mathbf{y}, \\
\mathbf{P}^{+} &= (\mathbf{I}_6 - \mathbf{K}\mathbf{H})\mathbf{P}^{-}(\mathbf{I}_6 - \mathbf{K}\mathbf{H})^\top + \mathbf{K}\mathbf{R}_{pos}\mathbf{K}^\top
\end{aligned}
```

The heading component of $`\hat{\mathbf{x}}`$ is wrapped to $`[-\pi, \pi]`$ and $`\mathbf{P}`$ is explicitly symmetrized via $`\mathbf{P} \leftarrow \tfrac{1}{2}(\mathbf{P} + \mathbf{P}^\top)`$. The Joseph form preserves symmetry and positive semi-definiteness numerically. With beacon aiding enabled, the IMU-only prediction still runs every step while periodic global position updates bound the position error instead of allowing dead-reckoning drift.

### Circular Obstacles, Factory-Like Repetitive Motion & Guidance Thought-Process Diagnostics

Each configured obstacle $`i \in \{1,\dots,M\}`$ is a circle with center $`\mathbf{c}_i(t)`$ [m], radius $`r_i > 0`$ [m], constant speed magnitude $`v_i \ge 0`$ [m/s] ($`v_i = 0`$ for a static obstacle), fixed line-of-motion direction $`\mathbf{d}_i`$ normalized internally as $`\mathbf{u}_i = \mathbf{d}_i / \|\mathbf{d}_i\|_2`$, and travel half-span $`h_i > 0`$ [m]. The default list contains one static obstacle on the spline plus two faster factory-agent obstacles (AGV/forklift-like agents) cycling across the S-curve at $`1.4\text{ m/s}`$ and $`1.2\text{ m/s}`$ with $`h_i = 2.0\text{ m}`$, so each visibly completes multiple back-and-forth cycles during a run. Let $`s_i(t)`$ [m] be the signed offset from the initial center $`\mathbf{c}_{i,0}`$ along $`\mathbf{u}_i`$ and let $`\sigma_i(t) \in \{+1, -1\}`$ be the current motion sign (initialized from `initial_sign`). The internal motion law is piecewise-constant back-and-forth motion along a fixed line:

```math
\mathbf{c}_i(t) = \mathbf{c}_{i,0} + s_i(t)\,\mathbf{u}_i, \qquad \frac{ds_i}{dt} = \sigma_i(t)\,v_i
```

Whenever $`s_i(t)`$ reaches $`+h_i`$ or $`-h_i`$, the sign $`\sigma_i`$ reverses, producing exact constant-speed motion along the segment $`[\mathbf{c}_{i,0} - h_i\mathbf{u}_i,\; \mathbf{c}_{i,0} + h_i\mathbf{u}_i]`$. Static obstacles ($`v_i = 0`$) remain at $`\mathbf{c}_{i,0}`$ exactly. The motion state $`(s_i, \sigma_i)`$ is stored privately inside `ObstacleField2D`; the guidance layer receives only `getSnapshot()` containing the instantaneous centers $`\mathbf{c}_i(t)`$ and radii $`r_i`$, with no velocity, direction, or travel-span fields. True minimum clearance and collision status are evaluated as

```math
\begin{aligned}
d_{\mathrm{min}}(t) &= \min_i \left(\|\mathbf{p}_{\mathrm{true}}(t) - \mathbf{c}_i(t)\|_2 - r_i - r_{\mathrm{robot}}\right), \\
\mathrm{collision}(t) &= \left[d_{\mathrm{min}}(t) < 0\right]
\end{aligned}
```

### Obstacle Avoidance (`GuidanceController`)

Both modes use the current feedback position $\hat{\mathbf{p}}$ and snapshots of obstacle centers and radii $\{\mathbf{c}_i,r_i\}$. They estimate obstacle velocity by finite-differencing successive centers over $\Delta t$:

```math
\hat{\mathbf{v}}_i^{(k)} = \frac{\mathbf{c}_i^{(k)} - \mathbf{c}_i^{(k-1)}}{\Delta t}
```

For each obstacle define the inflated effective radius, clearance, and unit radial direction:

```math
\begin{aligned}
R_{\mathrm{eff},i} &= r_i + r_{\mathrm{robot}} + \delta_{\mathrm{safety}}, \\
d_{\mathrm{clear},i} &= \|\hat{\mathbf{p}} - \mathbf{c}_i\|_2 - R_{\mathrm{eff},i}, \\
\mathbf{n}_i &= \frac{\hat{\mathbf{p}} - \mathbf{c}_i}{\|\hat{\mathbf{p}} - \mathbf{c}_i\|_2}
\end{aligned}
```

#### Velocity obstacles (`'vo'`)

Set `config.obstacles.method = 'vo'` or `'apf'` (the default) in `mdl/init_robot_params.m` to compare the modes with the same path, obstacles, and estimator. VO assumes constant velocity over the look-ahead horizon $H$. The obstacle velocity estimate starts at zero and uses the simulation time step, or `config.obstacles.vo_dt_fd` if a caller omits it.

The nominal velocity is $v_{\mathrm{cruise}}\mathbf{u}_{\mathrm{los}}$. Set the nominal straight-line speed with `config.guidance.v_cruise` (default 4 m/s, computed as nominal thrust divided by surge damping in the project configuration). VO samples headings around LOS and multiplies the cruise speed by each configured speed fraction. The nominal thrust retains the curvature, cross-track, and goal factors.

For each candidate and obstacle, let $\mathbf{r}_i = \mathbf{c}_i - \hat{\mathbf{p}}$ and $\mathbf{v}_i = \mathbf{v}_{\mathrm{cand}} - \hat{\mathbf{v}}_i$. The analytical closest approach over the horizon is

$$
\begin{aligned}
t_{\mathrm{CPA},i} &= \min\!\left(H,\max\!\left(0,\frac{\mathbf{r}_i^\mathsf{T}\mathbf{v}_i}{\|\mathbf{v}_i\|_2^2}\right)\right), \\
d_{\mathrm{CPA},i} &= \|\mathbf{r}_i - t_{\mathrm{CPA},i}\mathbf{v}_i\|_2.
\end{aligned}
$$

With zero relative velocity, use $t_{\mathrm{CPA},i}=0$. VO checks a planning disk with radius $R_{\mathrm{plan},i} = R_{\mathrm{eff},i} + b_{\mathrm{plan}}$, where $b_{\mathrm{plan}}$ is the planner buffer. A candidate from outside this disk is blocked when $d_{\mathrm{CPA},i}\le R_{\mathrm{plan},i}$. At or inside the planning boundary, the candidate must increase radial separation. From the exact center any nonzero relative motion increases separation. VO also checks the candidate heading at the current forward speed when yielding. A second check projects the present robot and obstacle velocities for up to 0.5 s before testing the candidate over the rest of the horizon to allow for steering lag.

For collision-free candidates, VO chooses the velocity that minimizes

$$
J(\mathbf{v}) = w_{\mathrm{heading}}\|\mathbf{v}-\mathbf{v}_{\mathrm{nom}}\|_2^2
 + w_{\mathrm{speed}}(v_{\mathrm{cruise}}-\|\mathbf{v}\|_2)^2
 + J_{\mathrm{consistency}}.
$$

While the nominal velocity is blocked, the consistency term is $0.25v_{\mathrm{cruise}}^2\|\mathbf{u}_{\mathrm{cand}}-\mathbf{u}_{\mathrm{prev}}\|_2^2$ for moving candidates. The chosen speed fraction $s^\star$ scales nominal thrust, with an additional $\max(0,\cos e_\psi)$ factor when avoidance is active. If every sampled candidate is blocked, VO cuts drive thrust and commands a turn away from the nominal threat when one is present.

VO uses the live guidance animation fields for the outward direction of the strongest nominal threat (`f_rep_total`), the chosen directional deviation (`f_tan_total = u_blend - u_los`), and the signed inflated clearance (`d_clear`). Its `activeMask` includes obstacles that block the nominal prediction or are within the configured influence distance. The clearance plot compares the true physical clearance against `safety_margin`. The planner buffer is used in the collision-cone checks.

#### Artificial potential fields (`'apf'`)

APF uses the reactive avoidance principle of Khatib (1986) and the Vector Field Histogram of Borenstein & Koren (1991).

Let $`\mathbf{u}_{\mathrm{los}} = [\cos\theta_{\mathrm{nom}};\, \sin\theta_{\mathrm{nom}}]`$ be the nominal LOS unit vector. Only obstacles with $`d_{\mathrm{clear},i} < d_{\mathrm{inf}}`$ (`config.obstacles.influence_dist = 3.5 m`) contribute, each weighted by a quartic $`C^1`$ smoothstep that vanishes at $`d_{\mathrm{inf}}`$ and concentrates steering authority near $`R_{\mathrm{eff}}`$:

```math
\begin{aligned}
q_i &= \mathrm{clip}\!\left(1 - \frac{d_{\mathrm{clear},i}}{d_{\mathrm{inf}}},\, 0,\, 1\right), \\
w_i &= q_i^4\left(5 - 4q_i\right)
\end{aligned}
```

A law-agnostic closing-speed boost multiplies the weight when an obstacle approaches the robot along the outward normal, using only finite-differenced snapshot centers (when $`\Delta t`$ is supplied and a previous snapshot exists; otherwise $`b_i = 1`$):

```math
\begin{aligned}
v_{\mathrm{close},i} &= \max\!\left(0,\, (\hat{\mathbf{v}}_i^{(k)})^\top \mathbf{n}_i\right), \\
b_i &= \min\!\left(b_{\max},\, 1 + k_{\mathrm{close}}\,v_{\mathrm{close},i}\right), \\
\tilde{w}_i &= b_i w_i
\end{aligned}
```

The tangential detour direction is $`\mathbf{t}_i = \sigma_i[-\mathbf{n}_{i,y};\, \mathbf{n}_{i,x}]`$, where the discrete side $`\sigma_i \in \{+1,-1\}`$ is selected from $`\mathrm{sign}([-\mathbf{n}_{i,y};\, \mathbf{n}_{i,x}]^\top \mathbf{u}_{\mathrm{los}})`$ on first detection and held fixed while the obstacle remains inside $`d_{\mathrm{inf}}`$ to prevent head-on oscillation and deadlock. The blended desired direction and heading command are

```math
\begin{aligned}
\mathbf{v}_{\mathrm{des}} &= \mathbf{u}_{\mathrm{los}} + k_{\mathrm{rep}} \sum_{i=1}^{M} \tilde{w}_i \left(f_{\mathrm{front},i}\,\mathbf{t}_i + \rho_i\,\mathbf{n}_i\right), \\
\theta_{\mathrm{cmd}} &= \mathrm{atan2}\!\left(v_{\mathrm{des},y},\, v_{\mathrm{des},x}\right)
\end{aligned}
```

with tangential fade $`f_{\mathrm{front},i} = \tfrac{1}{2}(1 - \mathbf{n}_i^\top \mathbf{u}_{\mathrm{los}})`$ that decays once the obstacle is behind the robot, inward radial term

```math
\rho_i = \left(0.25 + 0.25\,\mathrm{clip}\!\left(\frac{-d_{\mathrm{clear},i}}{\max(R_{\mathrm{eff},i}, 0.1)},\, 0,\, 1\right)\right)\left(\rho_{\mathrm{behind}} + (1 - \rho_{\mathrm{behind}})f_{\mathrm{front},i}\right)
```

with behind-LOS radial attenuation $`\rho_{\mathrm{behind}} = 0.20`$ and gain $`k_{\mathrm{rep}}`$ (`config.obstacles.k_rep = 2.5`). Thrust is tapered modestly for steering authority, then strongly reduced inside the emergency clearance band and multiplied by $`\max(0,\cos e_\psi)`$ inside the pivot-before-drive band:

```math
\begin{aligned}
d_{\mathrm{clear,min}} &= \min_{i:\,\mathrm{active}} d_{\mathrm{clear},i}, \\
s_{\mathrm{obs}} &= \max\!\left(0,\, 1 - 0.35\min\!\left(1,\, \max_i \tilde{w}_i\right)\right)
\end{aligned}
```

```math
s_{\mathrm{emerg}} = \begin{cases}
\max\!\left(0.05,\, 1 - 0.95\,\mathrm{clip}\!\left(\dfrac{d_{\mathrm{emerg}} - d_{\mathrm{clear,min}}}{d_{\mathrm{emerg}}},\,0,\,1\right)\right), & d_{\mathrm{clear,min}} < d_{\mathrm{emerg}}, \\
1, & \text{otherwise},
\end{cases}
```

```math
s_{\mathrm{pivot}} = \begin{cases}
\max\!\left(0,\, \cos e_\psi\right), & d_{\mathrm{clear,min}} < d_{\mathrm{pivot}}, \\
1, & \text{otherwise},
\end{cases}
```

```math
\begin{aligned}
e_\psi &= \mathrm{atan2}\!\left(\sin(\theta_{\mathrm{cmd}} - \psi),\, \cos(\theta_{\mathrm{cmd}} - \psi)\right), \\
T_{\mathrm{cmd}} &= T_{\mathrm{cmd,nom}}\,s_{\mathrm{obs}}\,s_{\mathrm{emerg}}\,s_{\mathrm{pivot}}
\end{aligned}
```

where $`T_{\mathrm{cmd,nom}}`$ already includes the curvature, optional cross-track, and goal-ramp scales, $`d_{\mathrm{emerg}} = 0.50\text{ m}`$, $`d_{\mathrm{pivot}} = 0.30\text{ m}`$, $`k_{\mathrm{close}} = 1.0\text{ s/m}`$, and $`b_{\max} = 3.0`$. Because $`w_i \to 0`$ smoothly at $`d_{\mathrm{inf}}`$, the nominal LOS guidance law is recovered exactly once the obstacle is cleared, allowing the robot to rejoin the spline naturally.

For transparent visualization and testing, `GuidanceController.compute` returns the exact internal thought-process vectors in its diagnostics struct: the nominal LOS unit vector $`\mathbf{u}_{\mathrm{los}}`$, the summed repulsive push $`\mathbf{f}_{\mathrm{rep,total}}`$, the summed tangential detour $`\mathbf{f}_{\mathrm{tan,total}}`$, the resulting blended command direction $`\mathbf{u}_{\mathrm{blend}}`$, the active mask, and the signed clearances to every inflated obstacle:

```math
\begin{aligned}
\mathbf{f}_{\mathrm{rep,total}} &= k_{\mathrm{rep}} \sum_{i=1}^{M} \mathbf{1}_{[d_{\mathrm{clear},i} < d_{\mathrm{inf}}]}\,\tilde{w}_i\,\rho_i\,\mathbf{n}_i, \\
\mathbf{f}_{\mathrm{tan,total}} &= k_{\mathrm{rep}} \sum_{i=1}^{M} \mathbf{1}_{[d_{\mathrm{clear},i} < d_{\mathrm{inf}}]}\,\tilde{w}_i\,f_{\mathrm{front},i}\,\mathbf{t}_i
\end{aligned}
```

```math
\begin{aligned}
\mathbf{u}_{\mathrm{blend}} &= \begin{bmatrix}\cos\theta_{\mathrm{cmd}} \\ \sin\theta_{\mathrm{cmd}}\end{bmatrix}, \\
\mathbf{v}_{\mathrm{des}} &= \mathbf{u}_{\mathrm{los}} + \mathbf{f}_{\mathrm{rep,total}} + \mathbf{f}_{\mathrm{tan,total}}
\end{aligned}
```

```math
\begin{aligned}
\mathrm{activeMask}_i &= \left[d_{\mathrm{clear},i} < d_{\mathrm{inf}}\right], \\
d_{\mathrm{clear},i} &= \|\hat{\mathbf{p}} - \mathbf{c}_i\|_2 - R_{\mathrm{eff},i}
\end{aligned}
```

`Simulator` logs these arrays at every simulation step (`guidanceULos`, `guidanceFRep`, `guidanceFTan`, `guidanceUBlend`, `guidanceActiveMask`, `guidanceDClear`, plus `guidancePosition` for the exact feedback position $`\hat{\mathbf{p}}`$) so the live guidance animation replays the exact closed-loop decisions without re-running dynamics.

### Kinetic Energy & Physical Invariants

```math
K = \frac{1}{2} m (u^2 + v^2) + \frac{1}{2} I_z r^2
```

- Equal thrust ($`F_L = F_R`$): zero yaw rate and sway.
- Opposite thrust ($`F_L = -F_R`$): pure rotation with zero translation from rest.
- Unforced undamped ($`F = 0, c = 0`$): Coriolis work cancels, conserving $`K`$.
- Damped unforced ($`F = 0, c > 0`$): $`\dot{K} = -(c_u u^2 + c_v v^2 + c_r r^2) \le 0`$.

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
- Khatib, O. (1986). Real-Time Obstacle Avoidance for Manipulators and Mobile Robots. *The International Journal of Robotics Research*, 5(1), 90–98.
- Borenstein, J., & Koren, Y. (1991). The Vector Field Histogram—Fast Obstacle Avoidance for Mobile Robots. *IEEE Transactions on Robotics and Automation*, 7(3), 278–288.

---

## Architecture & File Map

```mermaid
flowchart TD
    WP["Start and end pose"] --> ASTAR["AStarPlanner2D"]
    ASTAR --> PATH["PolylinePath2D"]
    PATH --> GUID["GuidanceController"]
    OBS["ObstacleField2D"] -->|Centers and radii| ASTAR
    OBS -->|Centers and radii| GUID
    GUID -->|Thrust and heading| CTRL["ThrustThetaController"]
    CTRL -->|Force and torque| ALLOC["ControlAllocator"]
    ALLOC -->|Wheel thrusts| ROBOT["InWheelRobot2D"]
    ROBOT --> IMU["IMUSensor2D"]
    ROBOT --> BEAC["RangeBearingSensor2D"]
    BEAC --> ML["MultilaterationEstimator"]
    IMU -->|Prediction| EKF["KalmanFilter2D"]
    ML -->|Position correction| EKF
    EKF -->|Estimated state| GUID
    EKF -->|Estimated position| ASTAR
    EKF --> CTRL
```

With the EKF disabled, guidance and the heading controller use the true state.
`Simulator` records state, sensor and estimator outputs, wheel thrust, obstacle
clearance, and guidance vectors for the diagnostic plots and live animation.

- [`main.m`](main.m) — Root entry point (dynamic addpath, wiring, guided run)
- [`init_robot_params.m`](mdl/init_robot_params.m) — Robot, planner, guidance, simulation, sensors, obstacle, and visualization settings

### Simulation classes

- [`AStarPlanner2D.m`](src/AStarPlanner2D.m) — Occupancy grid, A* search, and line-of-sight shortcuts
- [`PolylinePath2D.m`](src/PolylinePath2D.m) — Arc-length projection and look-ahead along planned routes
- [`SplinePath2D.m`](src/SplinePath2D.m) — Two-pass C² arc-length cubic spline, projection & look-ahead
- [`GuidanceController.m`](src/GuidanceController.m) — LOS guidance, curvature slowdown, reactive avoidance & thought-vector diagnostics
- [`ThrustThetaController.m`](src/ThrustThetaController.m) — Wrapped-angle heading PID & speed PID with anti-windup
- [`ControlAllocator.m`](src/ControlAllocator.m) — Differential-drive mixer matrix, saturation & inverse
- [`InWheelRobot2D.m`](src/InWheelRobot2D.m) — 6-state planar rigid-body dynamics (RK4) & kinetic energy
- [`IMUSensor2D.m`](src/IMUSensor2D.m) — Noisy body-frame accelerometer & gyro sensor model
- [`RangeBearingSensor2D.m`](src/RangeBearingSensor2D.m) — Noisy range/bearing fixed beacon array model
- [`MultilaterationEstimator.m`](src/MultilaterationEstimator.m) — Weighted NLLS fix + analytical covariance propagation
- [`KalmanFilter2D.m`](src/KalmanFilter2D.m) — 6-state EKF with IMU prediction & Joseph position/gyro updates
- [`ObstacleField2D.m`](src/ObstacleField2D.m) — Static/factory repetitive circular obstacles, internal motion, snapshot & clearance
- [`Simulator.m`](src/Simulator.m) — Orchestrator, closed loop, logging, grouped diagnostics & live guidance animation

### Unit tests

- [`SplinePath2DTest.m`](src/SplinePath2DTest.m) — Unit tests for interpolation, invariants, curvature & errors
- [`GuidanceTest.m`](src/GuidanceTest.m) — Unit tests for LOS, curvature scaling, goal stop & closed loop
- [`AllocatorTest.m`](src/AllocatorTest.m) — Unit tests for mixer round-trip & saturation clamping
- [`ControllerTest.m`](src/ControllerTest.m) — Unit tests for angle wrapping, PID & anti-windup
- [`Robot2DTest.m`](src/Robot2DTest.m) — Unit tests for physical invariants & legacy simulation
- [`IMUTest.m`](src/IMUTest.m) — Unit tests for exact accelerations, bias, seeding & errors
- [`RangeBearingSensor2DTest.m`](src/RangeBearingSensor2DTest.m) — Unit tests for beacon ranges, bearings, masking & errors
- [`MultilaterationEstimatorTest.m`](src/MultilaterationEstimatorTest.m) — Unit tests for NLLS fixes, covariance & closed loop
- [`KalmanFilter2DTest.m`](src/KalmanFilter2DTest.m) — Unit tests for EKF drift, PSD covariance & closed loop
- [`ObstacleField2DTest.m`](src/ObstacleField2DTest.m) — Unit tests for static/repetitive obstacles, thought-vector diagnostics & avoidance

---

## Configuration Parameters

The defaults are defined in [`mdl/init_robot_params.m`](mdl/init_robot_params.m).

### Robot

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.robot.m` | `(1,1) double` | `15.0` | kg | Robot mass |
| `config.robot.I_z` | `(1,1) double` | `0.75` | kg·m² | Yaw moment of inertia |
| `config.robot.L` | `(1,1) double` | `0.50` | m | Wheel track width |
| `config.robot.c_u` | `(1,1) double` | `4.0` | N·s/m | Surge linear damping |
| `config.robot.c_v` | `(1,1) double` | `375.0` | N·s/m | Sway viscous friction damping (high lateral tire grip, $`\tau_v = m/c_v = 0.04\text{ s}`$) |
| `config.robot.c_r` | `(1,1) double` | `1.5` | N·m·s/rad | Yaw rotational damping |
| `config.robot.F_min` | `(1,1) double` | `-40.0` | N | Minimum wheel thrust per motor |
| `config.robot.F_max` | `(1,1) double` | `40.0` | N | Maximum wheel thrust per motor |
| `config.robot.x0` | `(6,1) double` | `zeros(6,1)` | m, rad, m/s, rad/s | Initial state `[x; y; psi; u; v; r]` |

### Controller

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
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

### Path

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.path.waypoints` | `Nx2` (or `2xN`) `double` | 7-point S-curve | m | Ordered `[x_w, y_w]` waypoints |
| `config.path.ds` | `(1,1) double` | `0.05` | m | Uniform spline sampling resolution |
| `config.path.T_nom` | `(1,1) double` | `16.0` | N | Nominal cruise thrust |

### Guidance

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.guidance.L_d` | `(1,1) double` | `1.5` | m | Look-ahead distance |
| `config.guidance.T_nom` | `(1,1) double` | `16.0` | N | Nominal cruise thrust (mirrors `config.path.T_nom`) |
| `config.guidance.r_goal` | `(1,1) double` | `0.50` | m | Goal tolerance & thrust slowdown radius |
| `config.guidance.k_kappa` | `(1,1) double` | `2.0` | m | Curvature-based thrust slowdown gain |
| `config.guidance.k_ey` | `(1,1) double` | `0.25` | 1/m | Optional cross-track thrust scaling gain |
| `config.guidance.useCrossTrackScaling` | `(1,1) logical` | `false` | — | Enables cross-track error slowdown factor |
| `config.guidance.debug` | `(1,1) logical` | `false` | — | Per-step guidance logging |

### Simulation

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.sim.dt` | `(1,1) double` | `0.005` | s | RK4 integration time step ($`\le 0.2\,\tau_v`$ for lateral grip stability) |
| `config.sim.t_end` | `(1,1) double` | `20.0` | s | Maximum simulation duration |
| `config.sim.times` | `1xN double` | `[0, 5, 10, 15]` | s | Legacy schedule switch timestamps |
| `config.sim.T_ref` | `1xN double` | `[20, 20, 15, 0]` | N | Legacy schedule thrust sequence |
| `config.sim.theta_ref` | `1xN double` | `[0, pi/2, -3*pi/4, -3*pi/4]` | rad | Legacy schedule heading sequence |

### IMU

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.imu.accel_noise_std` | `(1,1) double` | `0.15` | m/s² | Accelerometer white-noise standard deviation $`\sigma_a`$ |
| `config.imu.gyro_noise_std` | `(1,1) double` | `0.01` | rad/s | Gyro white-noise standard deviation $`\sigma_g`$ |
| `config.imu.accel_bias` | `(2,1) double` | `[0.02; -0.015]` | m/s² | Constant body-frame accelerometer bias $`\mathbf{b}_a`$ |
| `config.imu.gyro_bias` | `(1,1) double` | `0.002` | rad/s | Constant gyro bias $`b_g`$ |
| `config.imu.seed` | integer scalar | `42` | — | Deterministic RNG seed for noise stream |
| `config.imu.debug` | `(1,1) logical` | `false` | — | Per-sample IMU logging |

### EKF

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.ekf.x0_hat` | `(6,1) double` | `config.robot.x0` | m, rad, m/s, rad/s | Initial EKF state estimate $`\hat{\mathbf{x}}_0`$ |
| `config.ekf.P0` | `(6,6) double` | `diag([1e-4, 1e-4, 1e-5, 1e-4, 1e-4, 1e-5])` | mixed SI² | Positive-definite initial error covariance |
| `config.ekf.Q` | `(6,6)` or `(3,3) double` | `diag([1e-9, 1e-9, 1e-8, 1e-6, 1e-6, 1e-4])` | mixed SI² | State process covariance or IMU-mapped input covariance |
| `config.ekf.R_gyro` | `(1,1) double` | `1e-4` | (rad/s)² | Scalar gyro yaw-rate measurement variance; `NaN`/`Inf` disables update |
| `config.ekf.enabled` | `(1,1) logical` | `true` | — | `true`: feedback `x_hat`; `false`: nominal `x_true` |
| `config.ekf.debug` | `(1,1) logical` | `false` | — | Per-step EKF logging |

### Beacons

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.beacons.enabled` | `(1,1) logical` | `true` | — | `true`: beacon-aided global updates; `false`: IMU-only dead reckoning |
| `config.beacons.positions` | `Mx2 double` | `[-2,-3; 10,12; 22,-4; 28,10]` | m | Fixed beacon coordinates $`[x_b, y_b]`$ ($`M \ge 2`$ recommended) |
| `config.beacons.range_noise_std` | `(1,1) double` | `0.15` | m | Beacon range white-noise standard deviation $`\sigma_r`$ |
| `config.beacons.bearing_noise_std` | `(1,1) double` | `deg2rad(2.0)` | rad | Beacon body-bearing white-noise standard deviation $`\sigma_\alpha`$ |
| `config.beacons.update_period` | `(1,1) double` | `0.2` | s | Global multilateration/EKF update period (`5 Hz`) |
| `config.beacons.max_range` | `(1,1) double` | `Inf` | m | Beacon visibility range limit (`Inf` = all visible) |
| `config.beacons.seed` | integer scalar | `101` | — | Deterministic RNG seed for beacon noise stream |
| `config.beacons.debug` | `(1,1) logical` | `false` | — | Per-measurement beacon logging |

### Obstacles

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.obstacles.enabled` | `(1,1) logical` | `true` | — | Enables static/factory-repetitive obstacle avoidance |
| `config.obstacles.method` | char or scalar string | `'apf'` | — | Selects artificial potential fields or velocity obstacles (`'vo'`) |
| `config.obstacles.vo_time_horizon` | positive scalar double | `5.0` | s | Closest-approach prediction horizon |
| `config.obstacles.vo_num_angles` | positive integer | `37` | — | Heading samples across the full circle with LOS always included |
| `config.obstacles.vo_speed_scales` | double row vector in [0, 1] | `[0, 0.35, 0.65, 1]` | — | Candidate fractions of cruise speed |
| `config.obstacles.vo_w_heading` | nonnegative scalar double | `1.0` | — | Squared nominal velocity deviation weight |
| `config.obstacles.vo_w_speed` | nonnegative scalar double | `0.15` | — | Squared speed reduction weight |
| `config.obstacles.vo_planner_buffer` | nonnegative scalar double | `0.30` | m | Extra collision-cone radius used internally by VO |
| `config.obstacles.vo_dt_fd` | positive scalar double, optional | omitted | s | Finite-difference time step when the caller omits `dt` |
| `config.obstacles.robot_radius` | `(1,1) double` | `0.35` | m | Robot collision radius in obstacle clearance checks |
| `config.obstacles.safety_margin` | `(1,1) double` | `0.60` | m | Additional safety margin outside actual obstacle boundary (absorbs EKF error and yaw lag) |
| `config.obstacles.influence_dist` | `(1,1) double` | `3.5` | m | Reactive steering range beyond inflated radius $`R_{\mathrm{eff}}`$ |
| `config.obstacles.k_rep` | `(1,1) double` | `2.5` | — | Repulsive/radial and tangential detour gain (dominates LOS near $`R_{\mathrm{eff}}`$) |
| `config.obstacles.emergency_clearance` | `(1,1) double` | `0.50` | m | Clearance below which thrust is strongly tapered (turn before driving into obstacle) |
| `config.obstacles.pivot_clearance` | `(1,1) double` | `0.30` | m | Clearance below which thrust is multiplied by $`\max(0,\cos e_\psi)`$ (pivot before drive) |
| `config.obstacles.closing_speed_gain` | `(1,1) double` | `1.0` | s/m | Repulsive weight boost per unit finite-difference closing speed |
| `config.obstacles.max_closing_boost` | `(1,1) double` | `3.0` | — | Upper cap on closing-speed boost multiplier |
| `config.obstacles.radial_behind_factor` | `(1,1) double` | `0.20` | — | Residual radial repulsion factor for obstacles behind the LOS |
| `config.obstacles.debug` | `(1,1) logical` | `false` | — | Per-obstacle initialization logging |
| `config.obstacles.list` | struct array | 3 obstacles | m, m/s, m | Each entry: `center` (`2x1` [m]), `radius` (`> 0` [m]), `speed` (`>= 0` [m/s], `0` = static), `direction` (`2x1` fixed line vector, normalized internally), `travel_half_span` (`> 0` [m]), optional `initial_sign` (`+1` or `-1`, default `+1`) |
| `config.obstacles.list(1)` | struct | center `[8.0; 2.5]`, radius `0.5`, speed `0.0`, half-span `1.0` | m | Static obstacle directly on the S-curve at waypoint `[8.0; 2.5]` |
| `config.obstacles.list(2)` | struct | center `[13.0; 6.5]`, radius `0.45`, speed `1.4`, direction `[0.0; 1.0]`, half-span `2.0`, `initial_sign = +1` | m, m/s | Fast factory-agent obstacle crossing laterally near the mid S-curve (period `5.71 s`) |
| `config.obstacles.list(3)` | struct | center `[22.0; 3.0]`, radius `0.45`, speed `1.2`, direction `[0.0; 1.0]`, half-span `2.0`, `initial_sign = -1` | m, m/s | Fast factory-agent obstacle crossing laterally near the final leg (period `6.67 s`) |

### Animation

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.animation.enabled` | `(1,1) logical` | `true` | — | Enables the live guidance thought-process animation during `sim.run()` |
| `config.animation.frame_stride` | `(1,1) double` | `10` | steps | Render every N-th simulation step (`dt = 0.005 s` gives frames every `0.05 s` of sim time) |
| `config.animation.pause_dt` | `(1,1) double` | `0.02` | s | Per-frame pause pacing the animation |
| `config.animation.save_gif` | `(1,1) logical` | `false` | — | Export animation frames to an animated GIF via base-MATLAB `getframe`/`rgb2ind`/`imwrite` |
| `config.animation.gif_filename` | char row / string | `'obstacle_avoidance_guidance.gif'` | — | Output path for the optional animated GIF |
| `config.animation.trail_length` | `(1,1) double` | `150` | steps | Number of past simulation steps kept as fading robot/obstacle trails |

### Debug and plotting

| Field | Type / Size | Default | Units | Description |
| --- | --- | --- | --- | --- |
| `config.debug` | `(1,1) logical` | `true` | — | High-level progress logging |
| `config.terminal.plot` | `(1,1) logical` | `true` | — | Enables post-run diagnostics and the live guidance animation (when `config.animation.enabled = true`) |

---

## Quickstart

### 1. Run the Guided Closed-Loop Simulation

Open the repository root in MATLAB R2023b+ or MATLAB Online and run:

```matlab
main
```

Because `main.m` runs as a script starting with `close all; clear; clc;`, all objects and logged telemetry (`config`, `path`, `guidance`, `controller`, `allocator`, `robot`, `imu`, `ekf`, `beacons`, `mlEstimator`, `obstacles`, `sim`, and `results`) remain in the base workspace after execution.

The script runs the guided A* simulation and stops when the goal distance is below `config.planner.goal_pos_tol` or at `t_end`. With `config.terminal.plot = true`, the full configuration opens seven post-run diagnostic windows. All figures start at 832 × 560 pixels, and MATLAB assigns numbers as the windows open.

| Window | Contents |
| --- | --- |
| 2D XY Path Following & Orientation Vectors | Active path, start and goal pose, and actual trajectory with heading and course arrows |
| Tracking & Clearance | 2×2 grid with angle tracking, sideslip and path curvature, cross-track and heading errors, and minimum obstacle clearance with collision and safety thresholds |
| Robot Dynamics | Body-frame velocities, wheel thrusts and saturation limits, and kinetic energy |
| True vs. Estimated Trajectory & Path Degradation | True and estimated paths on equal spatial axes |
| State Estimation | Position errors and covariance bounds, heading and raw IMU signals, and multilateration errors and bounds when fixes are available |
| Beacon Geometry & Multilateration Fixes | Beacon locations, trajectory, fixes, and covariance ellipses on equal spatial axes |
| 2D XY Obstacle Avoidance Trajectory | Robot path, obstacle travel segments and safety rings, and the closest-approach or collision marker |

**Guidance Thought Process Animation** shows live guidance during `sim.run()` in a single pre-allocated 2D `axis equal` view with fixed limits covering the active route, start position, end-pose arrow, and obstacle travel corridors (faint dashed lines). Handles are created once and updated in-place via `XData`/`YData`/`UData`/`VData` (no per-frame `cla`) every `frame_stride` steps: filled physical obstacle circles $`r_i`$, dotted inflated rings $`R_{\mathrm{eff},i}`$, active-only influence rings $`d_{\mathrm{inf}}`$, amber/red active highlighting versus slate-gray inactive styling, true robot body $`\mathbf{x}_{\mathrm{true}}`$, estimate marker $`\hat{\mathbf{x}}`$, fading robot and obstacle trails, look-ahead marker $`\mathbf{p}_{la}`$ with dashed line from $`\hat{\mathbf{p}}`$, and thought-process arrows from $`\hat{\mathbf{p}}`$: blue $`\mathbf{u}_{\mathrm{los}}`$, red $`\mathbf{f}_{\mathrm{rep,total}}`$, magenta $`\mathbf{f}_{\mathrm{tan,total}}`$, and thick green $`\mathbf{u}_{\mathrm{blend}}`$. A short heading tick shows the true chassis orientation. With beacons enabled, the view also shows labeled beacon triangles and holds a translucent marker at the latest valid multilateration fix. A top-left HUD reports time $`t`$ [s], minimum true clearance [m], active obstacle count, $`T_{\mathrm{cmd}}`$ [N], and mode (`NOMINAL LOS` or `AVOIDING`). Set `config.animation.save_gif = true` to export frames to `config.animation.gif_filename` using base-MATLAB `getframe` → `rgb2ind` → `imwrite(..., 'gif', 'WriteMode', 'append')`. Tune playback with `frame_stride`, `pause_dt`, and `trail_length`.

[View an example guidance animation](obstacle_avoidance_guidance.gif) (GIF).

Legacy command-schedule mode shows the trajectory, angle tracking, and dynamics. The minimum-clearance panel and obstacle map appear when obstacles are logged. The estimated trajectory and state estimation windows require an EKF. The multilateration error panel and beacon map require valid beacon fixes. Live guidance animation requires A* guidance or guided spline tracking with obstacles, `config.terminal.plot = true`, and `config.animation.enabled = true`.

### 2. Run the Full Unit Test Suite

```matlab
addpath(genpath(pwd));
results = runtests({'SplinePath2DTest', 'GuidanceTest', 'AllocatorTest', ...
    'ControllerTest', 'Robot2DTest', 'IMUTest', 'RangeBearingSensor2DTest', ...
    'MultilaterationEstimatorTest', 'KalmanFilter2DTest', 'ObstacleField2DTest', ...
    'AStarPlanner2DTest'});
disp(table(results));
```

---

## Validation & Expected Results

### Guided S-Curve Path Following (Nominal Config with `config.ekf.enabled = false`)

Analytical pre-flight simulation with identical not-a-knot cubic spline, LOS guidance, PID, mixer, and RK4 equations (`dt = 0.005 s`, `c_v = 375.0 N·s/m`, `tau_v = 0.04 s`, `L_d = 1.5 m`, `T_nom = 16.0 N`, `k_kappa = 2.0 m`, `r_goal = 0.50 m`):

- **Path geometry:** total arc length `~28.80 m`, peak curvature `|kappa| ≈ 0.48 1/m`, $`C^2`$ curvature continuity at interior waypoint knots (`max |Delta kappa| < 1e-6 1/m`), unit-speed error `max ||dp/ds| - 1| < 1e-4`.
- **Goal arrival:** reached at `t ≈ 12.86 s` (`d_goal ≤ 0.50 m`), well before `t_end = 20.0 s`.
- **Tracking accuracy & lateral grip:** `max |e_y| ≈ 0.20 m`, `RMS(e_y) ≈ 0.10 m`, `max |beta| ≈ 2.44 deg` (reduced from `~32.9 deg` at `c_v = 25.0 N·s/m`), `max |v| ≈ 0.11 m/s`.
- **Actuator limits:** zero saturation steps (`0`), thrusts strictly inside `[-40, +40] N`.

### Closed-Loop Dead-Reckoning vs. Beacon-Aided Behavior

- **IMU-only baseline (`config.beacons.enabled = false`, `config.ekf.enabled = true`):** no external position or odometry correction is applied. Accelerometer and gyro biases accumulate through strapdown integration, so the Euclidean position error $`\|\mathbf{p} - \hat{\mathbf{p}}\|`$ grows over time and `trace(P)` increases monotonically. Because guidance and heading control consume $`\hat{\mathbf{x}}`$, the robot steers relative to its drifting estimate. The estimated trajectory window compares the two paths. The State Estimation panels show position error and covariance envelopes, heading estimates, and raw IMU signals. The simulation remains finite and bounded. It may terminate at `t_end` rather than early `r_goal` arrival because the estimated or true position no longer reaches the goal zone together.
- **Beacon-aided (`config.beacons.enabled = true`, default):** every `config.beacons.update_period` (default `0.2 s`), visible beacon ranges and body bearings are sampled, multilateration computes $`\mathbf{p}_{ml}`$ and its propagated $`\mathbf{R}_{pos}`$, and the EKF applies `updatePosition` with that covariance. Global position errors remain bounded instead of drifting, `trace(P)` decreases at each position update and grows between updates, and the expected trend is a strictly smaller final and RMS position estimation error than the IMU-only baseline, as asserted by the closed-loop unit test. The beacon geometry window shows the fixes and covariance ellipses. The State Estimation window compares multilateration errors, propagated bounds, and EKF position error.

### Obstacle Avoidance Behavior (Default Obstacles Enabled)

- **Default obstacle set:** 1 static circle of radius `0.5 m` directly on the spline at waypoint `[8.0; 2.5]`, plus 2 faster factory-agent circles of radius `0.45 m` crossing the S-curve laterally at `1.4 m/s` (center `[13.0; 6.5]`, direction `[0; 1]`, half-span `2.0 m`, `initial_sign = +1`) and `1.2 m/s` (center `[22.0; 3.0]`, direction `[0; 1]`, half-span `2.0 m`, `initial_sign = -1`). Their back-and-forth periods are `5.71 s` and `6.67 s`, so both agents visibly cycle multiple times during the run. Motion is exact piecewise-constant back-and-forth travel along each fixed direction line with instantaneous sign reversal at $`\pm h_i`$.
- **Legacy spline APF benchmark (`planner.enabled = false`):** the robot detects each inflated obstacle boundary $`R_{\mathrm{eff},i} = r_i + 0.35 + 0.60 = r_i + 0.95\text{ m}`$ inside the `3.5 m` influence range, applies quartic repulsion with closing-speed boost and emergency pivot-before-drive tapering, selects a consistent tangential detour side, smoothly leaves and rejoins the spline, and reaches the goal before `t_end = 20.0 s` with **zero collisions** and positive true minimum clearance. With the updated defaults (`safety_margin = 0.60 m`, `influence_dist = 3.5 m`, `k_rep = 2.5`, emergency/pivot bands `0.50/0.30 m`, closing boost `1.0 s/m` capped at `3.0`), the closed-loop simulation finishes with the minimum-clearance panel reporting positive minimum clearance and `collisions=0` over the entire run. The nominal no-sensor truth baseline finishes near `t ≈ 18.6 s` with minimum true clearance near `0.9 m`, while the beacon-aided EKF run in APF mode remains collision-free and reaches the goal before `20 s`. Setting `config.obstacles.enabled = false` isolates the nominal no-obstacle tracking response (`max |e_y| ≈ 0.20 m`).
- **Law-agnostic interface:** `GuidanceController.compute` accepts only a snapshot containing `centers` (`2xM`) and `radii` (`1xM`) plus optional `dt` for finite-difference velocity estimation; passing no snapshot or an empty snapshot reproduces the exact nominal LOS commands, preserving backward compatibility. No obstacle motion law, velocity, direction, or travel span is passed in.
- **Thought-process vectors:** every guidance call returns `u_los` (`2x1` unit), `f_rep_total` (`2x1`), `f_tan_total` (`2x1`), `u_blend` (`2x1` unit, equal to $`[\cos\theta_{\mathrm{cmd}}; \sin\theta_{\mathrm{cmd}}]`$), `activeMask` (`1xM` logical, uses the selected mode's activation criterion), and `d_clear` (`1xM` [m]); `Simulator` logs them at every step as `guidanceULos`, `guidanceFRep`, `guidanceFTan`, `guidanceUBlend`, `guidanceActiveMask`, `guidanceDClear`, and `guidancePosition`.
- **APF static straight-path test:** with a single stationary obstacle directly on a straight path from `[0; 0]` to `[10; 0]`, guidance selects a locked tangential side and produces a clear lateral detour (`max |y| > 0.5 m`) with strictly positive minimum clearance, reaches the goal, and logs `obstacleCenters` of size `2x1xN`.

### Unit Test Coverage

- **`AStarPlanner2DTest`:** straight routes, detours, blocked grids, snapped endpoints, validation, polyline look-ahead, terminal pose alignment, and event-triggered replanning.
- **`SplinePath2DTest`:** exact waypoint interpolation (`Nx2` and `2xN`), collinear straight-line invariants (`kappa = 0`, constant heading), CCW/CW circular arc curvature (`±1/R` within `5e-3`), closest-point projection & cross-track error sign, look-ahead clamping, and validation errors (`InsufficientWaypoints`, `DuplicateWaypoints`, `InvalidLookahead`).
- **`GuidanceTest`:** LOS bearing alignment on/off path, zero cross-track error on-path, exact curvature slowdown formula, thrust taper inside `r_goal` down to `0 N` at goal, optional cross-track scaling, error handling (`MissingConfig`, `InvalidLookahead`, `InvalidValue`, `InvalidGuidanceConfig`), and full end-to-end guided simulation (nominal truth feedback).
- **`IMUTest`:** zero-noise/zero-bias exact analytical body accelerations including the $`u r`$ centripetal coupling, bias injection, deterministic seeded noise and stream reset, and validation error identifiers.
- **`RangeBearingSensor2DTest`:** zero-noise exact ranges and wrapped body-frame bearings, bearing wrapping across $`\pm\pi`$, `max_range` visibility masking and `NaN` entries, deterministic seeded noise and `reset`, and validation error identifiers.
- **`MultilaterationEstimatorTest`:** zero-noise exact position recovery within `1e-6 m` for $`M = 2, 3, 4`$, range-only mode and insufficient-beacon error, covariance trace scaling quadratically with noise standard deviation (doubling $`\sigma_r`$ quadruples `trace(R_pos)`), larger covariance for collinear/clustered poor geometry, validation errors, and closed-loop beacon-aided error strictly below IMU-only dead reckoning.
- **`KalmanFilter2DTest`:** zero-noise EKF short-run agreement with ground truth, dead-reckoning position drift and monotonic covariance trace growth under noise/bias, symmetry and positive semi-definiteness of `P`, heading wrapping and gyro update, `updatePosition` trace shrinkage with Joseph-form symmetry/PSD and validation errors, closed-loop estimated-state feedback completion, and invalid dimension/covariance error handling.
- **`ObstacleField2DTest`:** exact static obstacle invariance at its initial center, constant-speed back-and-forth motion along a normalized fixed line with strict sign reversal at $`\pm h_i`$ (`travel_half_span`, including negative `initial_sign` and omitted-sign `+1` default), snapshot exposing only `centers` and `radii`, validation errors for missing/malformed configuration fields, disabled field behavior (`Inf` clearance, no collision), guidance thought-process diagnostics (`u_los`/`u_blend` unit norms, `u_blend = [cos(theta_cmd); sin(theta_cmd)]`, `activeMask` true inside `influence_dist`, finite `d_clear`, zero forces when inactive or with no obstacles), validation of optional obstacle parameters and `dt`, law-agnostic closing-speed boost from finite-differenced snapshot centers (stronger repulsion/tangential terms when closing than receding), emergency deceleration and pivot-before-drive zero-thrust behavior inside tight clearances, static obstacle avoidance on a straight path with positive clearance and goal arrival, closed-loop factory-agent obstacle avoidance with zero collisions (`min true clearance > 0`), active/inactive masks, logged center history of size `2xMxN` plus thought-vector history of size `2xN` (`nObs x N` for `activeMask`/`d_clear`), and APF with beacon-aided EKF, and VO method validation, snapshot-only velocity estimation, blocked-candidate fallback, and collision-free head-on and fast-crossing goal arrival.
- **`AllocatorTest`, `ControllerTest`, `Robot2DTest`:** mixer round-trip & saturation, angle wrapping & anti-windup, equal/opposite wheel thrust invariants, kinetic energy conservation/dissipation, and legacy schedule simulation.

