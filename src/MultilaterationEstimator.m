classdef MultilaterationEstimator < handle
    % MultilaterationEstimator Weighted nonlinear least-squares beacon pose fix.
    %
    % Solves for the global robot position p_ml = [x_ml; y_ml] from a set of
    % visible beacon range and body-frame bearing measurements using a damped
    % Gauss-Newton / Levenberg-Marquardt nonlinear least-squares (NLLS) solver.
    %
    % Measurement model for beacon i at b_i = [x_b,i; y_b,i]:
    %
    %   r_i     = hypot(x_b,i - x, y_b,i - y) + w_r,i
    %   alpha_i = atan2(y_b,i - y, x_b,i - x) - psi + w_a,i
    %
    % Supported modes:
    %   * Full range-bearing (M >= 2): joint 3-DOF estimate [x; y; psi] so
    %     bearing noise is properly coupled with heading uncertainty.
    %   * Full range-bearing (M == 1): 2-DOF [x; y] with heading fixed at
    %     initGuess(3).
    %   * Range-only (M >= 3, bearings empty): 2-DOF [x; y] with heading fixed
    %     at initGuess(3).
    %
    % Sensor covariance is diagonal, R_z = blkdiag(..., diag([sigma_r^2,
    % sigma_alpha^2]), ...), and first-order uncertainty propagation at the
    % converged estimate p_hat yields
    %
    %   Sigma_est = inv(J_h' * (R_z \ J_h))
    %
    % with J_h = dh/dp. The 2x2 global position covariance R_pos =
    % Sigma_est(1:2, 1:2) is fed to KalmanFilter2D.updatePosition so the EKF
    % uses the geometry-dependent propagated covariance rather than a constant
    % measurement variance.
    %
    % References:
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Farrell, J. A. (2008). Aided Navigation: GPS with High Rate Sensors.
    %       McGraw-Hill.
    %   Marquardt, D. W. (1963). An Algorithm for Least-Squares Estimation of
    %       Nonlinear Parameters. Journal of the Society for Industrial and
    %       Applied Mathematics, 11(2), 431-441.
    %   Beck, A., Stoica, P., & Li, J. (2008). Exact and Approximate Solutions
    %       of Source Localization Problems. IEEE Transactions on Signal
    %       Processing, 56(5), 1770-1778.

    properties (SetAccess = private)
        maxIterations (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 30
        maxLevenbergSteps (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 25
        stepTolerance (1,1) double {mustBeFinite, mustBePositive} = 1e-9
        damping (1,1) double {mustBeFinite, mustBeNonnegative} = 1e-3
        minRcond (1,1) double {mustBeFinite, mustBePositive} = 1e-12
        sigmaFloor (1,1) double {mustBeFinite, mustBePositive} = 1e-6
    end

    methods
        function obj = MultilaterationEstimator(config)
            % MultilaterationEstimator Constructor.
            % Optional config fields: max_iterations, max_levenberg_steps,
            %                         step_tolerance, damping, min_rcond,
            %                         sigma_floor.
            arguments
                obj
                config (1,1) struct = struct()
            end

            if isfield(config, 'max_iterations')
                obj.maxIterations = MultilaterationEstimator.validatePositiveInteger( ...
                    config.max_iterations, 'max_iterations');
            end
            if isfield(config, 'max_levenberg_steps')
                obj.maxLevenbergSteps = MultilaterationEstimator.validatePositiveInteger( ...
                    config.max_levenberg_steps, 'max_levenberg_steps');
            end
            if isfield(config, 'step_tolerance')
                obj.stepTolerance = MultilaterationEstimator.validatePositiveScalar( ...
                    config.step_tolerance, 'step_tolerance');
            end
            if isfield(config, 'damping')
                if ~(isnumeric(config.damping) && isreal(config.damping) && ...
                        isscalar(config.damping) && isfinite(config.damping) && ...
                        config.damping >= 0)
                    error('RobotProject:Multilateration:InvalidParameter', ...
                        'damping must be a finite non-negative scalar.');
                end
                obj.damping = double(config.damping);
            end
            if isfield(config, 'min_rcond')
                obj.minRcond = MultilaterationEstimator.validatePositiveScalar( ...
                    config.min_rcond, 'min_rcond');
            end
            if isfield(config, 'sigma_floor')
                obj.sigmaFloor = MultilaterationEstimator.validatePositiveScalar( ...
                    config.sigma_floor, 'sigma_floor');
            end
        end

        function result = estimate(obj, beaconPos, ranges, bearings, sigmaR, sigmaAlpha, initGuess)
            % estimate Computes NLLS global position fix and propagated covariance.
            % Inputs:
            %   beaconPos   (Mx2) visible beacon positions [x_b, y_b] [m]
            %   ranges      (Mx1) measured ranges [m]
            %   bearings    (Mx1 or []) measured body-frame bearings [rad];
            %               pass [] for range-only multilateration (M >= 3)
            %   sigmaR      (1x1) range noise standard deviation [m]
            %   sigmaAlpha  (1x1) bearing noise standard deviation [rad]
            %   initGuess   (3x1 or 6x1) initial [x; y; psi; ...] estimate
            % Output struct fields:
            %   p_ml        (2x1) global position fix [m]
            %   psi_ml      (1x1) heading estimate (or fixed initGuess heading) [rad]
            %   R_pos       (2x2) propagated global position covariance [m^2]
            %   psiVariance (1x1) heading variance [rad^2] (0 if not estimated)
            %   Sigma_est   (nxn) full propagated covariance (n = 2 or 3)
            %   converged   (logical) NLLS convergence flag
            %   residuals   (Kx1) final measurement residuals (range [m], bearing [rad])
            %   iterations  (1x1) number of NLLS iterations performed
            %   pdop, gdop  (1x1) position/full dilution-of-precision metrics
            %   numBeacons  (1x1) number of beacons used
            arguments
                obj
                beaconPos double
                ranges double
                bearings double
                sigmaR double
                sigmaAlpha double
                initGuess double
            end

            % --- Input validation ---
            if ~(isnumeric(beaconPos) && isreal(beaconPos) && ndims(beaconPos) == 2 && ...
                    size(beaconPos, 2) == 2 && size(beaconPos, 1) >= 1 && ...
                    all(isfinite(beaconPos(:))))
                error('RobotProject:Multilateration:InvalidPositions', ...
                    'beaconPos must be a finite real Mx2 matrix with M >= 1 [m].');
            end
            M = size(beaconPos, 1);

            if ~(isnumeric(ranges) && isreal(ranges) && isequal(size(ranges), [M, 1]) && ...
                    all(isfinite(ranges)))
                error('RobotProject:Multilateration:InvalidDimension', ...
                    'ranges must be a finite real Mx1 column vector matching beaconPos.');
            end
            if any(ranges < 0)
                error('RobotProject:Multilateration:InvalidMeasurement', ...
                    'ranges must be non-negative [m].');
            end

            hasBearing = ~isempty(bearings);
            if hasBearing
                if ~(isnumeric(bearings) && isreal(bearings) && ...
                        isequal(size(bearings), [M, 1]) && all(isfinite(bearings)))
                    error('RobotProject:Multilateration:InvalidDimension', ...
                        'bearings must be a finite real Mx1 column vector matching beaconPos.');
                end
            elseif M < 3
                error('RobotProject:Multilateration:InsufficientBeacons', ...
                    'Range-only multilateration requires at least 3 beacons (got %d).', M);
            end

            if ~(isnumeric(sigmaR) && isreal(sigmaR) && isscalar(sigmaR) && ...
                    isfinite(sigmaR) && sigmaR >= 0)
                error('RobotProject:Multilateration:InvalidParameter', ...
                    'sigmaR must be a finite non-negative scalar [m].');
            end
            if ~(isnumeric(sigmaAlpha) && isreal(sigmaAlpha) && isscalar(sigmaAlpha) && ...
                    isfinite(sigmaAlpha) && sigmaAlpha >= 0)
                error('RobotProject:Multilateration:InvalidParameter', ...
                    'sigmaAlpha must be a finite non-negative scalar [rad].');
            end

            if ~(isnumeric(initGuess) && isreal(initGuess) && ...
                    all(isfinite(initGuess)) && ...
                    (isequal(size(initGuess), [3, 1]) || isequal(size(initGuess), [6, 1])))
                error('RobotProject:Multilateration:InvalidInitialGuess', ...
                    'initGuess must be a finite real 3x1 or 6x1 column vector [x; y; psi; ...].');
            end

            % --- Problem setup ---
            % Heading is estimated jointly (3-DOF) for full range-bearing with
            % at least 2 beacons; otherwise only [x; y] (2-DOF) is estimated.
            estimateHeading = hasBearing && (M >= 2);
            nState = 2 + double(estimateHeading);
            nMeas = M * (1 + double(hasBearing));

            sigR = max(double(sigmaR), obj.sigmaFloor);
            sigA = max(double(sigmaAlpha), obj.sigmaFloor);

            weights = zeros(nMeas, 1);
            if hasBearing
                for i = 1:M
                    weights(2 * i - 1) = 1.0 / (sigR^2);
                    weights(2 * i) = 1.0 / (sigA^2);
                end
            else
                weights(:) = 1.0 / (sigR^2);
            end

            psiFixed = MultilaterationEstimator.wrapAngleToPi(double(initGuess(3)));
            if estimateHeading
                p = [double(initGuess(1)); double(initGuess(2)); psiFixed];
            else
                p = [double(initGuess(1)); double(initGuess(2))];
            end

            % --- Damped Gauss-Newton / Levenberg-Marquardt NLLS ---
            converged = false;
            iterations = 0;
            lambda = obj.damping;

            for iter = 1:obj.maxIterations
                iterations = iter;
                [res, J] = obj.evalResidualAndJacobian(p, beaconPos, ranges, ...
                    bearings, hasBearing, estimateHeading, psiFixed);
                cost = sum(weights .* (res.^2));
                N = J' * (weights .* J);
                g = J' * (weights .* res);
                diagScale = diag(max(diag(N), 1e-12));

                accepted = false;
                dp = zeros(nState, 1);
                for lmStep = 1:obj.maxLevenbergSteps
                    H = N + lambda * diagScale;
                    if rcond(H) > obj.minRcond
                        dp = H \ g;
                    else
                        dp = pinv(H) * g;
                    end
                    pCand = p + dp;
                    if estimateHeading
                        pCand(3) = MultilaterationEstimator.wrapAngleToPi(pCand(3));
                    end
                    resCand = obj.evalResidualAndJacobian(pCand, beaconPos, ranges, ...
                        bearings, hasBearing, estimateHeading, psiFixed);
                    costCand = sum(weights .* (resCand.^2));

                    if costCand < cost || norm(dp) < obj.stepTolerance
                        p = pCand;
                        cost = costCand;
                        lambda = max(lambda / 3.0, 1e-12);
                        accepted = true;
                        break;
                    else
                        lambda = min(lambda * 10.0, 1e12);
                    end
                end

                if ~accepted
                    break;
                end

                stepPos = norm(dp(1:2));
                stepPsi = 0.0;
                if estimateHeading
                    stepPsi = abs(dp(3));
                end
                if stepPos <= obj.stepTolerance && stepPsi <= obj.stepTolerance
                    converged = true;
                    break;
                end
            end

            % --- First-order covariance propagation at final estimate ---
            [res, J] = obj.evalResidualAndJacobian(p, beaconPos, ranges, ...
                bearings, hasBearing, estimateHeading, psiFixed);

            if hasBearing
                Rz = zeros(nMeas, nMeas);
                for i = 1:M
                    Rz(2 * i - 1, 2 * i - 1) = sigR^2;
                    Rz(2 * i, 2 * i) = sigA^2;
                end
            else
                Rz = (sigR^2) * eye(M);
            end

            % Sigma_est = inv(J_h' * (R_z \ J_h)) with pinv fallback
            Ncov = J' * (Rz \ J);
            Ncov = 0.5 * (Ncov + Ncov');
            if rcond(Ncov) > obj.minRcond
                SigmaEst = Ncov \ eye(nState);
            else
                SigmaEst = pinv(Ncov);
            end
            SigmaEst = 0.5 * (SigmaEst + SigmaEst');

            Rpos = SigmaEst(1:2, 1:2);
            Rpos = 0.5 * (Rpos + Rpos');
            if any(~isfinite(SigmaEst(:))) || any(~isfinite(res(:)))
                error('RobotProject:Multilateration:NumericalFailure', ...
                    'Multilateration produced non-finite covariance or residuals.');
            end

            psiMl = psiFixed;
            psiVariance = 0.0;
            if estimateHeading
                psiMl = MultilaterationEstimator.wrapAngleToPi(p(3));
                psiVariance = max(SigmaEst(3, 3), 0.0);
            end

            result = struct( ...
                'p_ml', p(1:2), ...
                'psi_ml', psiMl, ...
                'R_pos', Rpos, ...
                'psiVariance', psiVariance, ...
                'Sigma_est', SigmaEst, ...
                'converged', logical(converged), ...
                'residuals', res, ...
                'iterations', iterations, ...
                'pdop', sqrt(max(trace(Rpos), 0.0)), ...
                'gdop', sqrt(max(trace(SigmaEst), 0.0)), ...
                'numBeacons', M, ...
                'estimateHeading', logical(estimateHeading));
        end
    end

    methods (Static)
        function wrapped = wrapAngleToPi(angle)
            % wrapAngleToPi Wraps angle [rad] to [-pi, pi] without toolboxes.
            arguments
                angle double {mustBeFinite}
            end
            wrapped = atan2(sin(angle), cos(angle));
        end
    end

    methods (Access = private)
        function [res, J] = evalResidualAndJacobian(obj, p, beaconPos, ...
                ranges, bearings, hasBearing, estimateHeading, psiFixed)
            % evalResidualAndJacobian Evaluates h(p) residuals and dh/dp Jacobian.
            % Residual is z - h(p) with bearings wrapped to [-pi, pi].
            M = size(beaconPos, 1);
            nState = numel(p);
            nMeas = M * (1 + double(hasBearing));
            res = zeros(nMeas, 1);
            J = zeros(nMeas, nState);

            x = p(1);
            y = p(2);
            if estimateHeading
                psi = p(3);
            else
                psi = psiFixed;
            end

            row = 0;
            for i = 1:M
                dx = beaconPos(i, 1) - x;
                dy = beaconPos(i, 2) - y;
                r = hypot(dx, dy);
                rSafe = max(r, 1e-9);

                row = row + 1;
                res(row) = ranges(i) - r;
                J(row, 1) = -dx / rSafe;
                J(row, 2) = -dy / rSafe;

                if hasBearing
                    thetaRaw = atan2(dy, dx) - psi;
                    thetaPred = atan2(sin(thetaRaw), cos(thetaRaw));
                    diffRaw = bearings(i) - thetaPred;
                    row = row + 1;
                    res(row) = atan2(sin(diffRaw), cos(diffRaw));
                    if r > 1e-9
                        J(row, 1) = dy / (r^2);
                        J(row, 2) = -dx / (r^2);
                    end
                    if estimateHeading
                        J(row, 3) = -1.0;
                    end
                end
            end
        end
    end

    methods (Static, Access = private)
        function val = validatePositiveInteger(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ...
                    isfinite(raw) && raw > 0 && raw == fix(raw))
                error('RobotProject:Multilateration:InvalidParameter', ...
                    '%s must be a finite positive integer scalar.', name);
            end
            val = double(raw);
        end

        function val = validatePositiveScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ...
                    isfinite(raw) && raw > 0)
                error('RobotProject:Multilateration:InvalidParameter', ...
                    '%s must be a finite positive real scalar.', name);
            end
            val = double(raw);
        end
    end
end
