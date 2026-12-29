function config = init_robot_params()
    % INIT_ROBOT_PARAMS Structured configuration for the 2D differential-drive
    % in-wheel-motor robot simulation.
    %
    % Coordinate convention (right-handed, Fossen 2011):
    %   Inertial frame: X forward, Y left, Z up, yaw psi positive CCW [rad]
    %   Body frame:     u surge (forward), v sway (left), r yaw rate (CCW)
    %   State vector:   [x; y; psi; u; v; r]
    %
    % References:
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.
    %   Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control. Wiley.
    %   Astrom, K. J., & Murray, R. M. (2008). Feedback Systems: An
    %       Introduction for Scientists and Engineers. Princeton University Press.

    % Robot Physical Parameters & Actuation Limits
    config.robot.m = 15.0;             % Robot mass [kg]
    config.robot.I_z = 0.75;           % Yaw moment of inertia [kg*m^2]
    config.robot.L = 0.50;             % Track width between wheels [m]
    config.robot.c_u = 4.0;            % Longitudinal (surge) damping [N*s/m]
    config.robot.c_v = 25.0;           % Lateral (sway) viscous friction [N*s/m]
    config.robot.c_r = 1.5;            % Rotational (yaw) damping [N*m*s/rad]
    config.robot.F_min = -40.0;        % Minimum wheel thrust per motor [N]
    config.robot.F_max = 40.0;         % Maximum wheel thrust per motor [N]
    config.robot.x0 = [0.0; 0.0; 0.0; 0.0; 0.0; 0.0]; % [x; y; psi; u; v; r]
    config.robot.debug = false;        % Per-step robot logging flag

    % Controller Parameters (Heading & Longitudinal Speed PID + Anti-Windup)
    % Note: Heading error is wrapped to [-pi, pi] using atan2(sin(e), cos(e))
    %       (equivalent to wrapToPi, without requiring Mapping Toolbox).
    config.control.Kp_psi = 18.0;            % Heading P gain [N*m/rad]
    config.control.Ki_psi = 0.5;             % Heading I gain [N*m/(rad*s)]
    config.control.Kd_psi = 6.0;             % Heading D gain [N*m*s/rad]
    config.control.Kp_u = 15.0;              % Speed P gain [N*s/m] (speed mode)
    config.control.Ki_u = 2.0;               % Speed I gain [N/m] (speed mode)
    config.control.Kd_u = 0.5;               % Speed D gain [N*s^2/m] (speed mode)
    config.control.Fx_limit = 80.0;          % Max longitudinal force command [N]
    config.control.tau_limit = 18.0;         % Max yaw torque command [N*m]
    config.control.integral_limit_psi = 2.0; % Heading integral clamp [rad*s]
    config.control.integral_limit_u = 10.0;  % Speed integral clamp [m]
    config.control.enableAntiWindup = true;  % Enable anti-windup clamping
    config.control.debug = false;            % Per-step controller logging flag

    % Simulation Settings & Command Sequence (T_ref [N], theta_ref [rad])
    % Exercises straight acceleration, +90 deg CCW turn, wrap-around across
    % +-pi to -135 deg, and coast/brake deceleration.
    config.sim.dt = 0.02;                                        % Time step [s]
    config.sim.t_end = 20.0;                                     % Duration [s]
    config.sim.times = [0.0, 5.0, 10.0, 15.0];                   % Switch times [s]
    config.sim.T_ref = [20.0, 20.0, 15.0, 0.0];                  % Thrust cmd [N]
    config.sim.theta_ref = [0.0, pi/2, -3*pi/4, -3*pi/4];        % Heading cmd [rad]

    % Global Debug and Visualization Flags
    config.debug = true;               % High-level simulation progress logging
    config.terminal.plot = true;       % Enable post-simulation diagnostic plots
end
