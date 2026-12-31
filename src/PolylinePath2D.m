classdef PolylinePath2D
    % PolylinePath2D Arc-length path queries for an ordered set of A* waypoints.

    properties (SetAccess = private)
        waypoints (:,2) double {mustBeFinite} = [0, 0]
        totalLength (1,1) double {mustBeFinite, mustBeNonnegative} = 0.0
        endPose (3,1) double {mustBeFinite} = zeros(3, 1)
        goalPosTol (1,1) double {mustBePositive, mustBeFinite} = 0.35
        goalYawTol (1,1) double {mustBePositive, mustBeFinite} = deg2rad(5)
    end

    properties (Access = private)
        arc (1,:) double {mustBeFinite} = 0.0
        directions (2,:) double {mustBeFinite} = zeros(2, 0)
    end

    methods
        function obj = PolylinePath2D(points, endPose, goalPosTol, goalYawTol)
            arguments
                points (2,:) double {mustBeReal, mustBeFinite, mustBeNonempty} = zeros(2, 1)
                endPose (3,1) double {mustBeReal, mustBeFinite} = zeros(3, 1)
                goalPosTol (1,1) double = 0.35
                goalYawTol (1,1) double = deg2rad(5)
            end
            if ~isreal(goalPosTol) || ~isfinite(goalPosTol) || goalPosTol <= 0 || ...
                    ~isreal(goalYawTol) || ~isfinite(goalYawTol) || goalYawTol <= 0 || goalYawTol > pi
                error('PIDProject:PolylinePath:InvalidGoalTolerance', 'Goal tolerances must be finite and positive, with yaw at most pi.');
            end
            points = points(:, [true, any(diff(points, 1, 2) ~= 0, 1)]);
            offsets = diff(points, 1, 2);
            lengths = vecnorm(offsets, 2, 1);
            obj.waypoints = points.';
            obj.arc = [0, cumsum(lengths)];
            obj.totalLength = obj.arc(end);
            obj.directions = offsets ./ lengths;
            obj.endPose = endPose;
            obj.goalPosTol = goalPosTol;
            obj.goalYawTol = goalYawTol;
        end

        function [p, tangent, theta, kappa] = evaluate(obj, s)
            arguments
                obj (1,1) PolylinePath2D
                s (1,1) double {mustBeReal, mustBeFinite}
            end
            s = max(0, min(obj.totalLength, s));
            kappa = 0;
            if isempty(obj.directions)
                p = obj.waypoints(1, :).';
                theta = obj.endPose(3);
                tangent = [cos(theta); sin(theta)];
                return;
            end
            segment = obj.segmentAt(s);
            tangent = obj.directions(:, segment);
            p = obj.waypoints(segment, :).' + (s - obj.arc(segment)) * tangent;
            theta = atan2(tangent(2), tangent(1));
        end

        function [p, s, eY] = projectClosestPoint(obj, position, sHint)
            arguments
                obj (1,1) PolylinePath2D
                position (2,1) double {mustBeReal, mustBeFinite}
                sHint (1,1) double {mustBeReal} = NaN
            end
            if isempty(obj.directions)
                s = 0.0;
                p = obj.waypoints(1, :).';
                normal = [-sin(obj.endPose(3)); cos(obj.endPose(3))];
            else
                starts = obj.waypoints(1:end-1, :).';
                lengths = diff(obj.arc);
                along = max(0, min(lengths, sum((position - starts) .* obj.directions, 1)));
                projected = starts + along .* obj.directions;
                distance = sum((projected - position).^2, 1);
                [closest, segment] = min(distance);
                if isfinite(sHint)
                    tied = find(distance <= closest + 1e-12);
                    [~, nearest] = min(abs(obj.arc(tied) + along(tied) - sHint));
                    segment = tied(nearest);
                end
                s = obj.arc(segment) + along(segment);
                p = projected(:, segment);
                normal = [-obj.directions(2, segment); obj.directions(1, segment)];
            end
            eY = dot(position - p, normal);
        end

        function [p, s, theta, kappa] = getLookaheadPoint(obj, sClosest, lookahead)
            arguments
                obj (1,1) PolylinePath2D
                sClosest (1,1) double {mustBeReal, mustBeFinite}
                lookahead (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
            end
            s = min(obj.totalLength, max(0, sClosest) + lookahead);
            [p, ~, theta, kappa] = obj.evaluate(s);
            if ~isempty(obj.directions)
                first = obj.segmentAt(sClosest);
                last = obj.segmentAt(s);
                if first < last
                    before = obj.directions(:, first:last-1);
                    after = obj.directions(:, first+1:last);
                    turn = atan2(before(1, :) .* after(2, :) - before(2, :) .* after(1, :), ...
                                 sum(before .* after, 1));
                    [~, largest] = max(abs(turn));
                    % Equivalent curvature across the look-ahead window.
                    kappa = turn(largest) / lookahead;
                end
            end
        end

        function points = remainingWaypoints(obj, position)
            arguments
                obj (1,1) PolylinePath2D
                position (2,1) double {mustBeReal, mustBeFinite}
            end
            [projected, s] = obj.projectClosestPoint(position);
            points = [projected, obj.waypoints(obj.arc > s, :).'];
        end

        function samples = getSampledPath(obj)
            arguments
                obj (1,1) PolylinePath2D
            end
            samples = struct('points', obj.waypoints.', 's', obj.arc);
        end
    end

    methods (Access = private)
        function index = segmentAt(obj, s)
            index = min(size(obj.directions, 2), find(obj.arc <= max(0, s), 1, 'last'));
        end
    end
end
