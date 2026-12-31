classdef UnscentedFilterTest < matlab.unittest.TestCase
    % UNSCENTEDFILTERTEST Tests for the unscented transform and the UKF step.
    %   On a linear system the unscented transform is exact, so the UKF
    %   must reproduce the Kalman filter: prediction A*P*A' + Q and update
    %   with gain K = P*H'/(H*P*H' + R). The state is a constant-velocity
    %   model in km and km/s, as in the library.
    %
    %   Run: setupSpacefield; runtests("tests/estimation/UnscentedFilterTest.m")

    properties
        dt_s = 30
        x0 = [7000; 100; -50; 0.1; 7.5; 0.2]
        P0 = diag([1, 1, 1, 1e-6, 1e-6, 1e-6])
    end

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Static)
        function A = transitionMatrix(dt_s)
            A = [eye(3), dt_s * eye(3); zeros(3), eye(3)];
        end
    end

    methods (Test)
        function testMeanWeightsSumToOne(testCase)
            % Fails if the UKF mean weights do not sum to one.
            wMean = getWeightsUKF(6);
            testCase.verifyEqual(sum(wMean), 1, "AbsTol", 1e-10);
        end

        function testPredictedMeanIsExactForLinearDynamics(testCase)
            % Fails if the unscented prediction of the mean differs from A*x for linear dynamics.
            A = UnscentedFilterTest.transitionMatrix(testCase.dt_s);
            xPred = predictUT(testCase.dt_s, testCase.x0, testCase.P0, @(x) A * x);
            testCase.verifyEqual(xPred, A * testCase.x0, "RelTol", 1e-10);
        end
    end

    methods (Test)  % regression tests for fixed bugs
        function testSigmaPointsReproduceCovariance(testCase)
            % Fails if the sigma points do not reproduce a correlated
            % covariance (regression test: columns of the upper Cholesky
            % factor are used, which gives R*R' instead of P = R'*R).
            rng(1);
            L = tril(randn(6)) + 3 * eye(6);
            P = L * L';
            [~, ~, params] = getWeightsUKF(6);
            X = getSigmaPointsUKF(testCase.x0, P, params);
            dX = X(:, 2:end) - testCase.x0;
            Pfromsigma = dX * dX' / (2 * (6 + params.lambda));
            testCase.verifyEqual(Pfromsigma, P, "RelTol", 1e-10);
        end

        function testPredictedCovarianceIsExactForLinearDynamics(testCase)
            % Fails if the unscented covariance prediction differs from
            % A*P*A' + Q for linear dynamics (regression test: Q is added in
            % scaled coordinates, i.e. multiplied by about 7500^2 in position).
            A = UnscentedFilterTest.transitionMatrix(testCase.dt_s);
            [~, Ppred] = predictUT(testCase.dt_s, testCase.x0, testCase.P0, @(x) A * x);
            expected = A * testCase.P0 * A' + getProcessNoiseCovariance(testCase.dt_s);
            % alpha = 0.05 gives a centre weight of about -400, which amplifies
            % round-off: absolute tolerance (entries are O(1) km^2).
            testCase.verifyEqual(Ppred, expected, "AbsTol", 1e-9);
        end

        function testAngleInnovationIsWrapped(testCase)
            % Fails if an azimuth measurement just across 180 deg changes the
            % estimate differently from the same geometry rotated by 90 deg,
            % where no wrapping occurs.
            A = UnscentedFilterTest.transitionMatrix(testCase.dt_s);
            azimuth = @(x) atan2(x(2), x(1));
            quarterTurn = blkdiag([0 -1 0; 1 0 0; 0 0 1], [0 -1 0; 1 0 0; 0 0 1]);
            x0 = [-7000; 0.05; 100; 0; 0; 1];
            shift_rad = -2e-4;  % the measurement crosses to -pi
            R = 1e-8;
            y = azimuth(A * x0) - shift_rad - 2*pi;
            [xWrapped, PWrapped] = stepUKF(testCase.dt_s, x0, testCase.P0, y, @(x) A * x, azimuth, R, 1, getStandardScaleMatrix, true);
            xTurned = quarterTurn * x0;
            [xFree, PFree] = stepUKF(testCase.dt_s, xTurned, testCase.P0, azimuth(A * xTurned) - shift_rad, @(x) A * x, azimuth, R, 1, getStandardScaleMatrix, true);
            testCase.verifyEqual(quarterTurn * xWrapped, xFree, "AbsTol", 1e-6);
            testCase.verifyEqual(quarterTurn * PWrapped * quarterTurn', PFree, "AbsTol", 1e-6);
            testCase.verifyGreaterThan(norm(xWrapped - A * x0), 0.1, "the measurement does not change the estimate");
        end

        function testFilterUsesJ2ForUnseenTargets(testCase)
            % Fails if the prediction of a target without measurements leaves
            % out J2: after 30 min two-body motion is about 10 km off.
            C = initializeAstronomicalConstants();
            TRG.xMatEst = [convertKepToCart([7171; 1e-3; 1.2; 0.3; 0.2; 0.1], C.MU_E)'; zeros(60, 6)];
            TRG.P = repmat(testCase.P0, 1, 1, 61);
            for k = 2:61
                TRG = estimateTargetState(testCase.dt_s, k, 1, TRG, [], [], []);
            end
            acceleration = buildAccelerationModel(struct("Model", "J2"), C);
            [~, truth] = ode45(@(~, x) [x(4:6); acceleration(x)], [0 1800], TRG.xMatEst(1, :)', odeset("RelTol", 1e-12, "AbsTol", 1e-12));
            % The unscented mean differs from the propagated mean by the curvature of the orbit (metres for 1 km, 1 m/s).
            testCase.verifyLessThan(norm(TRG.xMatEst(61, 1:3) - truth(end, 1:3)), 0.1);
        end

        function testUpdateMatchesKalmanFilterWithMeasurementNoise(testCase)
            % Fails if a UKF step with a linear position measurement and
            % noise covariance R differs from the Kalman filter (known issue
            % stepUKF had no R input and left R out of Pyy).
            A = UnscentedFilterTest.transitionMatrix(testCase.dt_s);
            H = [eye(3), zeros(3)];
            R = 0.25 * eye(3);
            y = H * A * testCase.x0 + [0.3; -0.2; 0.1];
            [xNext, Pnext] = stepUKF(testCase.dt_s, testCase.x0, testCase.P0, y, ...
                @(x) A * x, @(x) H * x, R);
            Ppred = A * testCase.P0 * A' + getProcessNoiseCovariance(testCase.dt_s);
            K = Ppred * H' / (H * Ppred * H' + R);
            % Round-off as in the prediction test: about 3e-9 km and 5e-8 km^2.
            testCase.verifyEqual(xNext, A * testCase.x0 + K * (y - H * A * testCase.x0), "AbsTol", 1e-7);
            testCase.verifyEqual(Pnext, (eye(6) - K * H) * Ppred, "AbsTol", 1e-6);
        end
    end
end
