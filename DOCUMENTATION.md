# 2D Planar Differential-Drive Robot Documentation

## Overview
This project models, allocates, controls, and simulates a **2D planar differential-drive robot with in-wheel motors**. High-level thrust magnitude $T_{\text{cmd}}$ [N] and desired heading angle $\theta_{\text{cmd}}$ [rad] commands are converted to a desired planar body wrench $[F_x;\, \tau_z]$ via a wrapped-angle PID controller with anti-windup, mapped to saturated left/right wheel thrusts $[F_L;\, F_R]$ [N] through a differential-drive control allocation (mixer) matrix, and integrated with classical 4th-order Runge-Kutta (RK4) dynamics.

The codebase adheres to MATLAB R2023b+ OOP engineering standards: strict `arguments` validation, explicit valid defaults on all constrained `classdef` properties, custom error identifiers, SI physical units, decoupled configuration, optional diagnostic plots, and `matlab.unittest.TestCase` verification.

---

## Theory & Citations

### Coordinate Convention & State Vector
Following right-handed planar body-frame notation (Fossen, 2011):
- **Inertial frame $\{n\}$:** $X$ forward, $Y$ left, $Z$ up; yaw angle $\psi$ [rad] is positive counter-clockwise (CCW).
- **Body frame $\{b\}$:** surge velocity $u$ [m/s] forward, sway velocity $v$ [m/s] left, yaw rate $r$ [rad/s] positive CCW.
- **State vector:** $\mathbf{x} = [x,\, y,\, \psi,\, u,\, v,\, r]^\top \in \mathbb{R}^6$.

### Planar Kinematics & Rigid-Body Dynamics
The continuous-time equations of motion driven by left and right wheel thrusts $F_L, F_R$ [N] (Siegwart et al., 2011; Fossen, 2011) are:

**Kinematics:**
$$\dot{x} = u \cos\psi - v \sin\psi$$
$$\dot{y} = u \sin\psi + v \cos\psi$$
$$\dot{\psi} = r$$

**Body-Frame Kinetics:**
$$m(\dot{u} - v r) = (F_L + F_R) - c_u u$$
$$m(\dot{v} + u r) = -c_v v$$
$$I_z \dot{r} = \frac{L}{2}(F_R - F_L) - c_r r$$

where:
- $m > 0$: Robot mass [kg]
- $I_z > 0$: Yaw moment of inertia [kg·m²]
- $L > 0$: Track width between left and right wheels [m]
- $c_u, c_v \ge 0$: Longitudinal (surge) and lateral (sway) linear damping/viscous friction coefficients [N·s/m]
- $c_r \ge 0$: Rotational (yaw) damping coefficient [N·m·s/rad]

Notice the Coriolis/centripetal cross-terms $-vr$ and $+ur$ arise from expressing translational acceleration in the rotating body frame.

### Differential-Drive Control Allocation (Mixer) Matrix
Given desired longitudinal force $F_x$ [N] (from thrust $T$) and yaw torque $\tau_z$ [N·m], the mixer computes individual wheel thrusts (Siegwart et al., 2011):

$$\begin{bmatrix} F_L \\ F_R \end{bmatrix} = \mathbf{B}^{-1} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix} = \begin{bmatrix} \frac{1}{2} & -\frac{1}{L} \\ \frac{1}{2} & \frac{1}{L} \end{bmatrix} \begin{bmatrix} F_x \\ \tau_z \end{bmatrix}$$

Equivalently:
$$F_L = \frac{1}{2}\!\left(F_x - \frac{\tau_z}{L/2}\right), \qquad F_R = \frac{1}{2}\!\left(F_x + \frac{\tau_z}{L/2}\right)$$

Each wheel is saturated to actuator limits $[F_{\min}, F_{\max}]$ [N]:
$$F_{w,\text{sat}} = \operatorname{clip}\!\left(F_w,\, F_{\min},\, F_{\max}\right)$$

The inverse (forward effectiveness) mapping recovers the actual applied wrench after saturation:

$$\begin{bmatrix} F_{x,\text{act}} \\ \tau_{z,\text{act}} \end{bmatrix} = \mathbf{B} \begin{bmatrix} F_{L,\text{sat}} \\ F_{R,\text{sat}} \end{bmatrix} = \begin{bmatrix} 1 & 1 \\ -L/2 & L/2 \end{bmatrix} \begin{bmatrix} F_{L,\text{sat}} \\ F_{R,\text{sat}} \end{bmatrix}$$

Notice $\mathbf{B}\mathbf{B}^{-1} = \mathbf{I}_2$, so unsaturated commands round-trip identically.

### Kinetic Energy & Physical Invariants
The total mechanical (kinetic) energy $K$ [J] of the planar robot is:

$$K = \underbrace{\frac{1}{2} m (u^2 + v^2)}_{K_{\text{trans}}} + \underbrace{\frac{1}{2} I_z r^2}_{K_{\text{rot}}}$$

Key physical invariants verified by the unit test suite:
1. **Pure equal thrust ($F_L = F_R$):** $\tau_z = 0 \implies r(t) = 0$, $v(t) = 0$, and motion is purely along the initial heading.
2. **Pure opposite thrust ($F_L = -F_R$):** $F_x = 0 \implies \dot{u} = \dot{v} = 0$ from rest, producing pure CCW/CW rotation with zero displacement.
3. **Unforced undamped energy conservation ($F_L = F_R = 0$, $c_u = c_v = c_r = 0$):** Coriolis work cancels exactly ($mu(vr) + mv(-ur) = 0$), so $dK/dt = 0$.
4. **Damped dissipation ($c_u, c_v, c_r > 0$, $F = 0$):** $\dot{K} = -(c_u u^2 + c_v v^2 + c_r r^2) \le 0$.

### Wrapped-Angle Heading PID Control Law & Anti-Windup
To prevent $358^\circ$ unwinding maneuvers across the $\pm\pi$ branch cut, the heading error is wrapped to $[-\pi, \pi]$ via:

$$e_\psi = \operatorname{wrapToPi}(\theta_{\text{cmd}} - \psi) = \operatorname{atan2}\!\left(\sin(\theta_{\text{cmd}} - \psi),\, \cos(\theta_{\text{cmd}} - \psi)\right)$$

Using base-MATLAB `atan2(sin, cos)` avoids requiring the Mapping Toolbox. The yaw torque command follows the standard PID law with anti-windup (Åström & Murray, 2008):

$$\tau_{z,\text{raw}}(t) = K_{p,\psi} e_\psi(t) + K_{i,\psi} \int_{0}^{t} e_\psi(\tau)\,d\tau + K_{d,\psi} \frac{de_\psi(t)}{dt}$$

The implementation suppresses first-step derivative kick, wraps discrete error differences $\Delta e_\psi$ across $\pm\pi$, clamps the integral state to $[-\text{integral\_limit\_psi}, +\text{integral\_limit\_psi}]$, saturates output to $[-\tau_{\text{limit}}, +\tau_{\text{limit}}]$, and freezes integration whenever the output is saturated in the same direction as the error. An optional surge-speed PID mode (`computeFromSpeed`) is also provided.

### Citations
- Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011). *Introduction to Autonomous Mobile Robots* (2nd ed.). MIT Press.
- Fossen, T. I. (2011). *Handbook of Marine Craft Hydrodynamics and Motion Control*. Wiley.
- Åström, K. J., & Murray, R. M. (2008). *Feedback Systems: An Introduction for Scientists and Engineers*. Princeton University Press.

---

## Architecture & File Map

```mermaid
flowchart LR
    CMD["Command Sequence<br/>(T_ref, theta_ref)"] --> CTRL["ThrustThetaController<br/>wrapAngleToPi + PID"]
    CTRL -->|"[Fx_cmd; tau_z_cmd]"| ALLOC["ControlAllocator<br/>Mixer + Saturation"]
    ALLOC -->|"[F_L; F_R]"| ROBOT["InWheelRobot2D<br/>RK4 Planar Dynamics"]
    ROBOT -->|"state [x; y; psi; u; v; r]"| CTRL
    ALLOC -.->|"invert([F_L; F_R])"| LOG["Simulator History<br/>& 2x3 Plots"]
    ROBOT -.->|"state & KE"| LOG
```

```text
pid_test_project/
├── main.m                        # Root entry point (dynamic addpath, wiring, run)
├── DOCUMENTATION.md              # Project documentation (this file)
├── mdl/
│   └── init_robot_params.m       # Structured config for robot, control, sim, debug, plots
└── src/
    ├── ControlAllocator.m        # Differential-drive mixer matrix, saturation & inverse
    ├── InWheelRobot2D.m          # 6-state planar rigid-body dynamics (RK4) & kinetic energy
    ├── ThrustThetaController.m   # Wrapped-angle heading PID & speed PID with anti-windup
    ├── Simulator.m               # Closed-loop orchestrator, logging & 2x3 diagnostics
    ├── AllocatorTest.m           # Unit tests for mixer round-trip & saturation clamping
    ├── ControllerTest.m          # Unit tests for angle wrapping, PID & anti-windup
    └── Robot2DTest.m             # Unit tests for physical invariants & end-to-end run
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
| `config.robot.c_v` | `(1,1) double` | `25.0` | N·s/m | Sway viscous friction damping |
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
| `config.sim.dt` | `(1,1) double` | `0.02` | s | RK4 integration time step |
| `config.sim.t_end` | `(1,1) double` | `20.0` | s | Total simulation duration |
| `config.sim.times` | `1xN double` | `[0, 5, 10, 15]` | s | Command switch timestamps |
| `config.sim.T_ref` | `1xN double` | `[20, 20, 15, 0]` | N | Commanded thrust magnitude sequence |
| `config.sim.theta_ref` | `1xN double` | `[0, pi/2, -3*pi/4, -3*pi/4]` | rad | Commanded heading angle sequence |
| `config.debug` | `(1,1) logical` | `true` | — | High-level progress logging |
| `config.terminal.plot` | `(1,1) logical` | `true` | — | Generates 2x3 diagnostic figure |

---

## Quickstart

### 1. Run the Default Closed-Loop Simulation
From MATLAB (R2023b+) inside `pid_test_project/`:

```matlab
main
```

Executes the 20 s four-segment maneuver (straight acceleration, $+90^\circ$ CCW turn, $+135^\circ$ wrap-around turn across $\pm\pi$ to $-135^\circ$, and coasting deceleration) and displays a 2x3 figure with:
1. 2D XY trajectory with heading `quiver` arrows and start/end markers
2. Wrapped heading $\psi(t)$ vs. $\theta_{\text{ref}}(t)$ [deg]
3. Individual wheel thrusts $F_L(t)$ and $F_R(t)$ vs. saturation limits $[F_{\min}, F_{\max}]$
4. Body velocities $u(t)$, $v(t)$ [m/s], and yaw rate $r(t)$ [rad/s]
5. Desired vs. actual post-saturation wrench ($F_x$, $\tau_z$)
6. Kinetic energy (total, translational, rotational) [J]

### 2. Run the Unit Test Suite

```matlab
addpath(genpath(pwd));
results = runtests({'AllocatorTest', 'ControllerTest', 'Robot2DTest'});
disp(table(results));
```

---

## Validation & Expected Results

### Default Closed-Loop Maneuver (`dt = 0.02 s`, `t_end = 20.0 s`)
- **Actuator saturation:** Engaged briefly (`16 / 1001` steps) during sharp turn initiation; wheel thrusts stay strictly within `[-40, +40] N`.
- **Wrap-around turn (`t = 10 s`):** Switching from $+\pi/2$ ($+90^\circ$) to $-3\pi/4$ ($-135^\circ$) yields a wrapped error of $+135^\circ$ CCW (shortest arc) rather than $-225^\circ$ CW.
- **Heading tracking error at segment ends:** `0.00°` (`t = 4.98 s`), `-0.78°` (`t = 9.98 s`), `-1.71°` (`t = 14.98 s`), and `-1.49°` (`t = 20.0 s`, within the `2.0°` test tolerance). The small residual overshoot reflects the integral state unwinding slowly at `Ki_psi = 0.5`.
- **Final pose:** approximately `(5.76 m, 7.56 m)` coasting down to `u ≈ 0.62 m/s` at `t = 20.0 s`.

### Physical Invariants Verified by Unit Tests
- **Mixer round-trip (`AllocatorTest`):** $\mathbf{B}\mathbf{B}^{-1} = \mathbf{I}_2$ to `1e-12`; saturation clamping correctly recovers reduced actual `[F_x; tau_z]` via `invert()`.
- **Angle wrapping (`ControllerTest`):** $+179^\circ \to -179^\circ$ produces $+2^\circ$ error; $-179^\circ \to +179^\circ$ produces $-2^\circ$ error; anti-windup prevents integral growth during torque saturation.
- **Equal & opposite wheel thrusts (`Robot2DTest`):** `F_L == F_R` keeps `y = psi = v = r = 0`; `F_L == -F_R` keeps `x = y = u = v = 0` with zero instantaneous surge/sway acceleration.
- **Kinetic energy conservation (`Robot2DTest`):** Unforced undamped robot with coupled Coriolis terms (`u = 2, v = -1, r = 4`, `K = 43.5 J`) conserves energy to relative error `~2.5e-8` over `5.0 s` with RK4 (`dt = 0.01 s`).
- **Kinetic energy dissipation (`Robot2DTest`):** Damped unforced response loses `> 94%` of initial kinetic energy (`32.72 J -> 1.85 J`) over `5.0 s`.
