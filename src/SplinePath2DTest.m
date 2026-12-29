classdef SplinePath2DTest < matlab.unittest.TestCase
    % SplinePath2DTest Unit tests for SplinePath2D.
    % Covers waypoint interpolation accuracy (Nx2 and 2xN), straight-line
    % invariants (zero curvature, constant heading), circular arc curvature
    % sign and magnitude, closest-point projection & cross-track error sign,
    % look-ahead clamping, and error handling.

    properties
        SCurveWaypoints (:,2) double {mustBeFinite, mustBeNonempty} = [
            0.0,  0.0;
            4.0,  0.0;
            8.0,  2.5;
           12.0,  6.5;
           16.0,  5.0;
           20.0,  2.0;
           24.0,  4.0
        ]
    end

    methods (Test)
        function testWaypointInterpolationAccuracy(testCase)
            path = SplinePath2D(testCase.SCurveWaypoints, 0.05, false);

            for i = 1:size(testCase.SCurveWaypoints, 1)
                sWp = path.waypointArcLengths(i);
                [pos, tangent] = path.evaluate(sWp);
                expected = testCase.SCurveWaypoints(i, :).';

                testCase.verifyEqual(pos, expected, 'AbsTol', 1e-10);
                testCase.verifyEqual(norm(tangent), 1.0, 'AbsTol', 1e-12);
            end

            % Verify 2xN layout yields identical path
            pathTransposed = SplinePath2D(testCase.SCurveWaypoints.', 0.05, false);
            testCase.verifyEqual(pathTransposed.totalLength, path.totalLength, 'AbsTol', 1e-10);
            testCase.verifyEqual(pathTransposed.evaluate(0.5 * path.totalLength), ...
                path.evaluate(0.5 * path.totalLength), 'AbsTol', 1e-10);
        end

        function testStraightLineInvariant(testCase)
            % Collinear waypoints along +30 deg line
            ang = deg2rad(30.0);
            dists = [0.0; 2.0; 5.0; 10.0];
            wps = [dists * cos(ang), dists * sin(ang)];
            path = SplinePath2D(wps, 0.05, false);

            testCase.verifyEqual(path.totalLength, 10.0, 'AbsTol', 1e-10);

            sQuery = linspace(0.0, path.totalLength, 25);
            [pts, tangents, headings, kappas] = path.evaluate(sQuery);

            expectedPts = [sQuery * cos(ang); sQuery * sin(ang)];
            expectedTang = repmat([cos(ang); sin(ang)], 1, numel(sQuery));

            testCase.verifyEqual(pts, expectedPts, 'AbsTol', 1e-10);
            testCase.verifyEqual(tangents, expectedTang, 'AbsTol', 1e-10);
            testCase.verifyEqual(headings, repmat(ang, 1, numel(sQuery)), 'AbsTol', 1e-10);
            testCase.verifyEqual(kappas, zeros(1, numel(sQuery)), 'AbsTol', 1e-10);

            % Also verify minimum 2-waypoint straight segment
            path2 = SplinePath2D([0.0, 0.0; 0.0, 6.0], 0.1, false);
            testCase.verifyEqual(path2.totalLength, 6.0, 'AbsTol', 1e-10);
            [~, ~, theta2, kappa2] = path2.evaluate(3.0);
            testCase.verifyEqual(theta2, pi / 2, 'AbsTol', 1e-10);
            testCase.verifyEqual(kappa2, 0.0, 'AbsTol', 1e-10);
        end

        function testCircularArcCurvatureSignAndMagnitude(testCase)
            R = 5.0;
            angles = linspace(0.0, pi, 13).';

            % CCW semicircle -> positive curvature +1/R
            wpsCCW = [R * cos(angles), R * sin(angles)];
            pathCCW = SplinePath2D(wpsCCW, 0.05, false);
            sInterior = linspace(0.1 * pathCCW.totalLength, 0.9 * pathCCW.totalLength, 30);
            [~, ~, ~, kappaCCW] = pathCCW.evaluate(sInterior);
            testCase.verifyEqual(kappaCCW, repmat(1.0 / R, 1, numel(sInterior)), 'AbsTol', 5e-3);
            testCase.verifyEqual(pathCCW.totalLength, pi * R, 'RelTol', 1e-3);

            % CW semicircle -> negative curvature -1/R
            wpsCW = [R * cos(-angles), R * sin(-angles)];
            pathCW = SplinePath2D(wpsCW, 0.05, false);
            [~, ~, ~, kappaCW] = pathCW.evaluate(sInterior);
            testCase.verifyEqual(kappaCW, repmat(-1.0 / R, 1, numel(sInterior)), 'AbsTol', 5e-3);
        end

        function testProjectionAndCrossTrackErrorSign(testCase)
            % Straight line along +X from (0,0) to (10,0):
            %   pos with y > 0 is LEFT of path -> e_y > 0
            %   pos with y < 0 is RIGHT of path -> e_y < 0
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);

            [pOn, sOn, eyOn] = path.projectClosestPoint([4.2; 0.0]);
            testCase.verifyEqual(pOn, [4.2; 0.0], 'AbsTol', 1e-6);
            testCase.verifyEqual(sOn, 4.2, 'AbsTol', 1e-6);
            testCase.verifyEqual(eyOn, 0.0, 'AbsTol', 1e-6);

            [pLeft, sLeft, eyLeft] = path.projectClosestPoint([6.0; 1.25], 0.0);
            testCase.verifyEqual(pLeft, [6.0; 0.0], 'AbsTol', 1e-6);
            testCase.verifyEqual(sLeft, 6.0, 'AbsTol', 1e-6);
            testCase.verifyEqual(eyLeft, 1.25, 'AbsTol', 1e-6);

            [~, ~, eyRight] = path.projectClosestPoint([6.0; -0.8], 9.5);
            testCase.verifyEqual(eyRight, -0.8, 'AbsTol', 1e-6);
        end

        function testLookaheadPointAndClamping(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);

            [pMid, sMid] = path.getLookaheadPoint(3.0, 2.5);
            testCase.verifyEqual(sMid, 5.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(pMid, [5.5; 0.0], 'AbsTol', 1e-10);

            % Clamp at totalLength when s_closest + L_d > totalLength
            [pEnd, sEnd] = path.getLookaheadPoint(9.2, 2.5);
            testCase.verifyEqual(sEnd, 10.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(pEnd, [10.0; 0.0], 'AbsTol', 1e-10);
        end

        function testErrorHandling(testCase)
            % Fewer than 2 waypoints
            testCase.verifyError(@() SplinePath2D([0.0, 0.0]), ...
                'PIDProject:SplinePath:InsufficientWaypoints');
            testCase.verifyError(@() SplinePath2D(zeros(0, 2)), ...
                'PIDProject:SplinePath:InsufficientWaypoints');
            testCase.verifyError(@() SplinePath2D([1.0; 2.0]), ...
                'PIDProject:SplinePath:InsufficientWaypoints');

            % Duplicate consecutive waypoints
            testCase.verifyError(@() SplinePath2D([0.0, 0.0; 0.0, 0.0; 2.0, 1.0]), ...
                'PIDProject:SplinePath:DuplicateWaypoints');

            % Non-positive look-ahead distance
            path = SplinePath2D([0.0, 0.0; 5.0, 0.0], 0.05, false);
            testCase.verifyError(@() path.getLookaheadPoint(1.0, 0.0), ...
                'PIDProject:SplinePath:InvalidLookahead');
            testCase.verifyError(@() path.getLookaheadPoint(1.0, -1.5), ...
                'PIDProject:SplinePath:InvalidLookahead');

            % Non-positive sampling resolution ds
            testCase.verifyError(@() SplinePath2D([0.0, 0.0; 5.0, 0.0], 0.0), ?MException);
        end
    end
end
