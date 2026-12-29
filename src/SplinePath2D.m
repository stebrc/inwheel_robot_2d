classdef SplinePath2D < handle
    % SplinePath2D Smooth C^2 2D cubic spline path parameterized by arc length.
    %
    % Constructs a planar C^2 cubic spline through input waypoints [x_w, y_w] [m]
    % using only base MATLAB (spline, unmkpp, mkpp, ppval, fminbnd — no Curve
    % Fitting Toolbox required).
    %
    % Two-pass arc-length parameterization:
    %   1. Fit preliminary splines x(t), y(t) against cumulative chord length t.
    %   2. Densely resample every segment (retaining exact original waypoint
    %      knots), integrate true arc length s = integral hypot(dx, dy), and
    %      refit x(s), y(s) against s. This preserves exact interpolation at
    %      every waypoint while keeping ||dp/ds|| very close to unity.
    %
    % Coordinate & sign conventions (right-handed, Fossen 2011/2021):
    %   Path heading:      theta_p = atan2(dy/ds, dx/ds) [rad], CCW positive
    %   Left unit normal:  n = [-sin(theta_p); cos(theta_p)]
    %   Cross-track error: e_y = dot(pos - p_closest, n) [m]
    %                      (e_y > 0 means robot is to the LEFT of the path)
    %   Signed curvature:  kappa = (x' y'' - y' x'') / (x'^2 + y'^2)^(3/2) [1/m]
    %                      (kappa > 0 means CCW / left turn)
    %
    % References:
    %   Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control. Wiley.
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.
    %   de Boor, C. (2001). A Practical Guide to Splines (rev. ed.). Springer.

    properties (SetAccess = private)
        waypoints (:,2) double {mustBeFinite, mustBeNonempty} = [0.0, 0.0; 1.0, 0.0] % [x_w, y_w] [m]
        ds (1,1) double {mustBeFinite, mustBePositive} = 0.05                        % Sampling resolution [m]
        totalLength (1,1) double {mustBeFinite, mustBePositive} = 1.0                % Total arc length [m]
        waypointArcLengths (:,1) double {mustBeFinite, mustBeNonempty} = [0.0; 1.0]  % Arc length at waypoints [m]
        sampledArcLengths (1,:) double {mustBeFinite, mustBeNonempty} = [0.0, 1.0]   % Sampled s grid [m]
        sampledPoints (2,:) double {mustBeFinite, mustBeNonempty} = [0.0, 1.0; 0.0, 0.0] % [x; y] at grid [m]
        sampledHeadings (1,:) double {mustBeFinite, mustBeNonempty} = [0.0, 0.0]     % theta_p at grid [rad]
        sampledCurvatures (1,:) double {mustBeFinite, mustBeNonempty} = [0.0, 0.0]   % kappa at grid [1/m]
        debug (1,1) logical = false                                                  % Debug logging flag
    end

    properties (Access = private)
        ppX struct = struct()
        ppY struct = struct()
        dppX struct = struct()
        dppY struct = struct()
        ddppX struct = struct()
        ddppY struct = struct()
    end

    methods
        function obj = SplinePath2D(waypoints, ds, debug)
            % SplinePath2D Constructor.
            % Accepts an Nx2 or 2xN numeric matrix of waypoints [x_w, y_w] [m]
            % (for 2x2 inputs, rows are interpreted as [x_w, y_w] waypoints).
            arguments
                waypoints double
                ds (1,1) double {mustBeFinite, mustBePositive} = 0.05
                debug (1,1) logical = false
            end

            wps = SplinePath2D.normalizeWaypoints(waypoints);
            nWps = size(wps, 1);

            % Validate strictly positive chord lengths between consecutive waypoints
            diffs = diff(wps, 1, 1);
            segLengths = hypot(diffs(:, 1), diffs(:, 2));
            if any(segLengths <= 1e-12)
                error('PIDProject:SplinePath:DuplicateWaypoints', ...
                    'Consecutive waypoints must be distinct (zero-length segment detected).');
            end

            % Pass 1: chord-length parameterization
            tChord = [0.0; cumsum(segLengths)];
            wx = wps(:, 1);
            wy = wps(:, 2);
            ppXRaw = spline(tChord, wx);
            ppYRaw = spline(tChord, wy);

            % Pass 2: dense arc-length integration retaining exact waypoint knots
            totalChord = tChord(end);
            targetSubStep = min(ds * 0.5, totalChord / 200.0);
            sDenseCell = cell(nWps - 1, 1);
            xDenseCell = cell(nWps - 1, 1);
            yDenseCell = cell(nWps - 1, 1);
            wpArc = zeros(nWps, 1);
            sAcc = 0.0;
            prevX = wx(1);
            prevY = wy(1);

            for segIdx = 1:(nWps - 1)
                nSub = max(16, ceil(segLengths(segIdx) / max(targetSubStep, 1e-6)));
                uSeg = linspace(tChord(segIdx), tChord(segIdx + 1), nSub + 1);
                uInner = uSeg(2:end);

                xSeg = ppval(ppXRaw, uInner);
                ySeg = ppval(ppYRaw, uInner);
                % Pin exact endpoint to original waypoint coordinate
                xSeg(end) = wx(segIdx + 1);
                ySeg(end) = wy(segIdx + 1);

                xAll = [prevX, xSeg];
                yAll = [prevY, ySeg];
                dArc = hypot(diff(xAll), diff(yAll));
                sSeg = sAcc + cumsum(dArc);

                sDenseCell{segIdx} = sSeg;
                xDenseCell{segIdx} = xSeg;
                yDenseCell{segIdx} = ySeg;

                sAcc = sSeg(end);
                wpArc(segIdx + 1) = sAcc;
                prevX = xSeg(end);
                prevY = ySeg(end);
            end

            sDense = [0.0, horzcat(sDenseCell{:})];
            xDense = [wx(1), horzcat(xDenseCell{:})];
            yDense = [wy(1), horzcat(yDenseCell{:})];

            % Refit C^2 cubic spline directly against true arc length s
            obj.ppX = spline(sDense, xDense);
            obj.ppY = spline(sDense, yDense);
            obj.dppX = SplinePath2D.differentiatePP(obj.ppX);
            obj.dppY = SplinePath2D.differentiatePP(obj.ppY);
            obj.ddppX = SplinePath2D.differentiatePP(obj.dppX);
            obj.ddppY = SplinePath2D.differentiatePP(obj.dppY);

            obj.waypoints = wps;
            obj.ds = ds;
            obj.totalLength = sAcc;
            obj.waypointArcLengths = wpArc;
            obj.debug = debug;

            % Precompute uniform samples at resolution ds for fast search/plotting
            nSamples = max(2, ceil(obj.totalLength / obj.ds) + 1);
            sGrid = linspace(0.0, obj.totalLength, nSamples);
            [pts, ~, headings, curvatures] = obj.evaluate(sGrid);
            obj.sampledArcLengths = sGrid;
            obj.sampledPoints = pts;
            obj.sampledHeadings = headings;
            obj.sampledCurvatures = curvatures;

            if obj.debug
                fprintf('[SplinePath2D] Built path: %d waypoints, length=%.3f m, ds=%.3f m, max|kappa|=%.3f 1/m\n', ...
                    nWps, obj.totalLength, obj.ds, max(abs(curvatures)));
            end
        end

        function [pos, tangent, theta_p, kappa] = evaluate(obj, s)
            % evaluate Evaluates position, unit tangent, heading, and curvature at s [m].
            % Supports scalar s (returns 2x1, 2x1, scalar, scalar) or vector s
            % (returns 2xM, 2xM, 1xM, 1xM). Values are clamped to [0, totalLength].
            arguments
                obj
                s double {mustBeFinite, mustBeNonempty}
            end

            if ~isvector(s) || ~isreal(s)
                error('PIDProject:SplinePath:InvalidArcLength', ...
                    'Arc-length parameter s must be a finite real scalar or vector [m].');
            end

            sRow = reshape(double(s), 1, []);
            sClamped = min(max(sRow, 0.0), obj.totalLength);

            x = ppval(obj.ppX, sClamped);
            y = ppval(obj.ppY, sClamped);
            dx = ppval(obj.dppX, sClamped);
            dy = ppval(obj.dppY, sClamped);
            ddx = ppval(obj.ddppX, sClamped);
            ddy = ppval(obj.ddppY, sClamped);

            speedSq = dx.^2 + dy.^2;
            speed = sqrt(speedSq);
            safeSpeed = max(speed, 1e-12);

            pos = [x; y];
            tangent = [dx ./ safeSpeed; dy ./ safeSpeed];
            theta_p = atan2(dy, dx);
            kappa = (dx .* ddy - dy .* ddx) ./ max(speed .* speedSq, 1e-18);

            if isscalar(s)
                theta_p = theta_p(1);
                kappa = kappa(1);
            end
        end

        function [p_closest, s_closest, e_y] = projectClosestPoint(obj, pos, s_hint)
            % projectClosestPoint Finds the closest point on the spline to pos [x; y] [m].
            % Returns p_closest (2x1) [m], arc length s_closest [m], and signed
            % cross-track error e_y [m] (positive when pos is LEFT of the path).
            arguments
                obj
                pos (2,1) double {mustBeFinite}
                s_hint (1,1) double = NaN
            end

            sGrid = obj.sampledArcLengths;
            pts = obj.sampledPoints;

            % Use local window around s_hint when valid; fall back to global search if far
            useGlobal = true;
            if isfinite(s_hint)
                sHintClamped = min(max(s_hint, 0.0), obj.totalLength);
                halfWindow = max(4.0, 20.0 * obj.ds);
                mask = (sGrid >= sHintClamped - halfWindow) & (sGrid <= sHintClamped + halfWindow);
                if any(mask)
                    localIdx = find(mask);
                    localD2 = (pts(1, localIdx) - pos(1)).^2 + (pts(2, localIdx) - pos(2)).^2;
                    [minLocalD2, relIdx] = min(localD2);
                    bestS = sGrid(localIdx(relIdx));
                    % Accept local minimum if close to path; otherwise run global check
                    if minLocalD2 <= (0.5 * halfWindow)^2
                        useGlobal = false;
                    end
                end
            end

            if useGlobal
                d2 = (pts(1, :) - pos(1)).^2 + (pts(2, :) - pos(2)).^2;
                [~, bestIdx] = min(d2);
                bestS = sGrid(bestIdx);
            end

            % Continuous local refinement via bounded golden-section/parabolic search
            sLo = max(0.0, bestS - 2.0 * obj.ds);
            sHi = min(obj.totalLength, bestS + 2.0 * obj.ds);
            if sHi > sLo
                distSqFun = @(sQuery) obj.squaredDistance(sQuery, pos);
                opts = optimset('TolX', 1e-8);
                [s_closest, d2Opt] = fminbnd(distSqFun, sLo, sHi, opts);

                % Check bracket endpoints explicitly in case minimum lies at a boundary
                d2Lo = distSqFun(sLo);
                d2Hi = distSqFun(sHi);
                if d2Lo < d2Opt
                    s_closest = sLo;
                    d2Opt = d2Lo;
                end
                if d2Hi < d2Opt
                    s_closest = sHi;
                end
            else
                s_closest = sLo;
            end

            [p_closest, ~, theta_p, ~] = obj.evaluate(s_closest);
            delta = pos - p_closest;
            % Left-hand unit normal n = [-sin(theta_p); cos(theta_p)]
            e_y = -delta(1) * sin(theta_p) + delta(2) * cos(theta_p);
        end

        function [p_la, s_la, theta_la, kappa_la] = getLookaheadPoint(obj, s_closest, L_d)
            % getLookaheadPoint Returns target point at min(s_closest + L_d, totalLength).
            arguments
                obj
                s_closest (1,1) double {mustBeFinite}
                L_d (1,1) double {mustBeFinite}
            end

            if L_d <= 0
                error('PIDProject:SplinePath:InvalidLookahead', ...
                    'Look-ahead distance L_d must be strictly positive [m].');
            end

            s_la = min(max(s_closest + L_d, 0.0), obj.totalLength);
            [p_la, ~, theta_la, kappa_la] = obj.evaluate(s_la);
        end

        function samples = getSampledPath(obj)
            % getSampledPath Returns struct with pre-evaluated path samples.
            arguments
                obj
            end

            samples = struct( ...
                's', obj.sampledArcLengths, ...
                'points', obj.sampledPoints, ...
                'headings', obj.sampledHeadings, ...
                'curvatures', obj.sampledCurvatures);
        end
    end

    methods (Access = private)
        function d2 = squaredDistance(obj, sQuery, pos)
            x = ppval(obj.ppX, sQuery);
            y = ppval(obj.ppY, sQuery);
            d2 = (x - pos(1)).^2 + (y - pos(2)).^2;
        end
    end

    methods (Static, Access = private)
        function wps = normalizeWaypoints(raw)
            if ~(isnumeric(raw) && isreal(raw) && ismatrix(raw))
                error('PIDProject:SplinePath:InvalidWaypoints', ...
                    'Waypoints must be a real numeric Nx2 or 2xN matrix [m].');
            end
            rawDouble = double(raw);
            if any(~isfinite(rawDouble), 'all')
                error('PIDProject:SplinePath:InvalidWaypoints', ...
                    'Waypoints must contain only finite coordinates [m].');
            end

            [nRows, nCols] = size(rawDouble);
            if nCols == 2 && nRows >= 2
                wps = rawDouble;
            elseif nRows == 2 && nCols >= 3
                wps = rawDouble.';
            else
                error('PIDProject:SplinePath:InsufficientWaypoints', ...
                    'At least 2 waypoints must be provided as an Nx2 or 2xN matrix [m].');
            end
        end

        function dpp = differentiatePP(pp)
            [breaks, coefs, nPieces, order, dim] = unmkpp(pp);
            if order <= 1
                dCoefs = zeros(nPieces, 1);
            else
                powers = (order - 1):-1:1;
                dCoefs = coefs(:, 1:(order - 1)) .* powers;
            end
            dpp = mkpp(breaks, dCoefs, dim);
        end
    end
end
