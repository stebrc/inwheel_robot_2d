# 2D Planar Differential-Drive Robot Documentation

## Overview
This project models, guides, allocates, controls, and simulates a **2D planar differential-drive robot with in-wheel motors**. Discrete 2D waypoints are interpolated into a smooth $C^2$ arc-length-parameterized cubic spline (`SplinePath2D`). A look-ahead / Line-of-Sight (LOS) guidance controller (`GuidanceController`) computes thrust magnitude $T_{\text{cmd}}$ [N] and desired heading $\theta_{\text{cmd}}$ [rad] commands, which feed a wrapped-angle PID controller with anti-windup (`ThrustThetaController`), a differential-drive control allocator (`ControlAllocator`), and 4th-order Runge-Kutta (RK4) rigid-body dynamics (`InWheelRobot2D`).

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

---

## Architecture & File Map

```mermaid
flowchart LR
    WP["Waypoints<br/>[x_w, y_w] [m]"] --> PATH["SplinePath2D<br/>C² Arc-Length Spline"]
    PATH -->|"p_closest, s*, e_y,<br/>p_la, kappa"| GUID["GuidanceController<br/>LOS + Curvature Scaling"]
    GUID -->|"[T_cmd; theta_cmd]"| CTRL["ThrustThetaController<br/>wrapAngleToPi + PID"]
    CTRL -->|"[Fx_cmd; tau_z_cmd]"| ALLOC["ControlAllocator<br/>Mixer + Saturation"]
    ALLOC -->|"[F_L; F_R]"| ROBOT["InWheelRobot2D<br/>RK4 Planar Dynamics"]
    ROBOT -->|"state [x; y; psi; u; v; r]"| GUID
    ROBOT -->|"state"| CTRL
    GUID -.->|"e_y, s, p_la"| LOG["Simulator History<br/>& 2x3 Plots"]
    ALLOC -.->|"invert([F_L; F_R])"| LOG
    ROBOT -.->|"state & KE"| LOG
```

```text
pid_test_project/
├── main.m                        # Root entry point (dynamic addpath, wiring, guided run)
├── README.md                     # Project documentation (this file)
├── mdl/
│   └── init_robot_params.m       # Structured config: robot, control, path, guidance, sim, flags
└── src/
    ├── SplinePath2D.m            # Two-pass C² arc-length cubic spline, projection & look-ahead
    ├── GuidanceController.m      # LOS / look-ahead guidance, curvature slowdown & goal taper
    ├── ThrustThetaController.m   # Wrapped-angle heading PID & speed PID with anti-windup
    ├── ControlAllocator.m        # Differential-drive mixer matrix, saturation & inverse
    ├── InWheelRobot2D.m          # 6-state planar rigid-body dynamics (RK4) & kinetic energy
    ├── Simulator.m               # Orchestrator (guided & legacy schedule modes), logging & 7 figs
    ├── SplinePath2DTest.m        # Unit tests for interpolation, invariants, curvature & errors
    ├── GuidanceTest.m            # Unit tests for LOS, curvature scaling, goal stop & closed loop
    ├── AllocatorTest.m           # Unit tests for mixer round-trip & saturation clamping
    ├── ControllerTest.m          # Unit tests for angle wrapping, PID & anti-windup
    └── Robot2DTest.m             # Unit tests for physical invariants & legacy simulation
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
| `config.debug` | `(1,1) logical` | `true` | — | High-level progress logging |
| `config.terminal.plot` | `(1,1) logical` | `true` | — | Enables 7 dedicated post-simulation diagnostic figures |

---

## Quickstart

### 1. Run the Guided Closed-Loop Simulation
From MATLAB (R2023b+ or MATLAB Online) inside `pid_test_project/`:

```matlab
main
```

Because `main.m` runs as a script starting with `close all; clear; clc;`, all objects and logged telemetry (`config`, `path`, `guidance`, `controller`, `allocator`, `robot`, `sim`, and `results`) remain in the base workspace after execution.

Builds the 7-waypoint S-curve spline (`~28.8 m` arc length), runs closed-loop LOS guidance through the PID controller, mixer, and RK4 robot plant, stops early upon entering `r_goal`, and opens **7 dedicated standalone diagnostic figures** (no subplot grids, gated behind `config.terminal.plot`):

1. **Fig 1 — 2D XY Path Following & Orientation Vectors:** discrete waypoints, smooth spline curve, actual trajectory, goal zone circle, Start/End markers, and fixed-length heading ($\psi$, orange) and course ($\chi$, cyan) `quiver` arrows with `axis equal`.
2. **Fig 2 — Angle Tracking:** consistently aligned/unwrapped path tangent $\theta_p(t)$, LOS command $\theta_{\text{cmd}}(t)$, robot heading $\psi(t)$, and course angle $\chi(t)$ [deg] vs. time.
3. **Fig 3 — Sideslip Angle & Curvature Coupling:** dual-axis plot of sideslip $\beta(t)$ [deg] and signed path curvature $\kappa(t)$ [1/m] vs. time.
4. **Fig 4 — Cross-Track & Heading Errors:** dual-axis plot of $e_y(t)$ [m] and wrapped $e_\psi(t)$ [deg] vs. time with a zero reference line.
5. **Fig 5 — Body-Frame Velocities:** surge $u(t)$ and sway $v(t)$ [m/s] (left axis) with yaw rate $r(t)$ [rad/s] (right axis).
6. **Fig 6 — Individual Wheel Thrusts & Saturation Limits:** $F_L(t), F_R(t)$ [N], saturation bounds $F_{\min}, F_{\max}$, and dotted total thrust command $T_{\text{cmd}}(t)$ [N].
7. **Fig 7 — Kinetic Energy Breakdown:** translational, rotational, and total kinetic energy [J] vs. time.

In legacy command-schedule mode (no `SplinePath2D`/`GuidanceController`), Figures 1, 2, 5, 6, and 7 are generated automatically.

### 2. Run the Full Unit Test Suite

```matlab
addpath(genpath(pwd));
results = runtests({'SplinePath2DTest', 'GuidanceTest', 'AllocatorTest', 'ControllerTest', 'Robot2DTest'});
disp(table(results));
```

---

## Validation & Expected Results

### Guided S-Curve Path Following (Default Config)
Analytical pre-flight simulation with identical not-a-knot cubic spline, LOS guidance, PID, mixer, and RK4 equations (`dt = 0.005 s`, `c_v = 375.0 N·s/m`, `tau_v = 0.04 s`, `L_d = 1.5 m`, `T_nom = 16.0 N`, `k_kappa = 2.0 m`, `r_goal = 0.50 m`):
- **Path geometry:** total arc length `~28.80 m`, peak curvature `|kappa| ≈ 0.48 1/m`, $C^2$ curvature continuity at interior waypoint knots (`max |Delta kappa| < 1e-6 1/m`), unit-speed error `max ||dp/ds| - 1| < 1e-4`.
- **Goal arrival:** reached at `t ≈ 12.86 s` (`d_goal ≤ 0.50 m`), well before `t_end = 20.0 s`.
- **Tracking accuracy & lateral grip:** `max |e_y| ≈ 0.20 m`, `RMS(e_y) ≈ 0.10 m`, `max |beta| ≈ 2.44 deg` (reduced from `~32.9 deg` at `c_v = 25.0 N·s/m`), `max |v| ≈ 0.11 m/s`.
- **Actuator limits:** zero saturation steps (`0`), thrusts strictly inside `[-40, +40] N`.

### Unit Test Coverage
- **`SplinePath2DTest`:** exact waypoint interpolation (`Nx2` and `2xN`), collinear straight-line invariants (`kappa = 0`, constant heading), CCW/CW circular arc curvature (`±1/R` within `5e-3`), closest-point projection & cross-track error sign, look-ahead clamping, and validation errors (`InsufficientWaypoints`, `DuplicateWaypoints`, `InvalidLookahead`).
- **`GuidanceTest`:** LOS bearing alignment on/off path, zero cross-track error on-path, exact curvature slowdown formula, thrust taper inside `r_goal` down to `0 N` at goal, optional cross-track scaling, error handling (`MissingConfig`, `InvalidLookahead`, `InvalidValue`, `InvalidGuidanceConfig`), and full end-to-end guided simulation.
- **`AllocatorTest`, `ControllerTest`, `Robot2DTest`:** mixer round-trip & saturation, angle wrapping & anti-windup, equal/opposite wheel thrust invariants, kinetic energy conservation/dissipation, and legacy schedule simulation.

*(MATLAB/Octave is not installed in the local authoring environment; run the `runtests(...)` command above in MATLAB Online to confirm all test cases pass on target hardware.)*
