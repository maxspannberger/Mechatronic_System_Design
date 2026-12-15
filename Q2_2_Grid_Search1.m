%% Maximize the open-loop gain crossover with a deterministic grid search
% Run with MSD2026_Plant_tf.mat and Q2_2_Verify_Tuning1.m in the same folder.
% Set q22DesignMode = "Q2.5" before running to apply the tighter noise limit.
% Try prescribed PI zero and notch settings, then test gains up to the cap.
% The winning row uses the same order as Controller_design_tweaked_retuned.m.

if ~exist('q22DesignMode', 'var')
    q22DesignMode = "Q2.2";
end
plantFile = fullfile(fileparts(mfilename('fullpath')), 'MSD2026_Plant_tf.mat');
gridPlant = load(plantFile, 'G');
[gridGains, gridResult, C_grid] = runGridSearch(gridPlant.G, string(q22DesignMode));

function [gains, result, C] = runGridSearch(P, designMode)
    assert(isscalar(designMode) && any(designMode == ["Q2.2", "Q2.5"]), ...
        'Set q22DesignMode to "Q2.2" or "Q2.5".');
    peakSensitivityTarget = 1.988;
    if designMode == "Q2.5"
        peakSensitivityTarget = 1.499;
    end

    [wi, wn1, zz1, zp1, wn2, zz2, zp2] = ndgrid( ...
        [100, 200, 400], 3025:25:3150, [0.040, 0.055, 0.070, 0.085, 0.100], ...
        [1.25, 1.50, 1.75, 2.00], [13375, 13475, 13575], ...
        [0.015, 0.025, 0.040], [0.12, 0.18, 0.27, 0.42]);
    shapes = [wi(:), wn1(:), zz1(:), zp1(:), wn2(:), zz2(:), zp2(:)];

    modeEdges = [12000, 15000]/(2*pi);
    hz = unique([logspace(-3, 4.3, 1700), 320:0.6:1050, ...
        modeEdges(1):2:modeEdges(2), modeEdges(2)]);
    s = 2i*pi*hz;
    plantResponse = reshape(freqresp(P, 2*pi*hz), 1, []);
    modeBand = hz >= modeEdges(1) & hz <= modeEdges(2);
    gainScales = [0.99999, 0.98, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50];
    screenedGains = NaN(size(shapes, 1), numel(gainScales));
    estimatedCrossovers = screenedGains;
    upperCrossoverBounds = screenedGains;
    fprintf('%s: evaluating %d PI and notch shapes for open-loop gain crossover.\n', ...
        char(designMode), size(shapes, 1));

    for k = 1:size(shapes, 1)
        shape = shapes(k, :);
        unitLoop = plantResponse .* (1 + shape(1)./s) ...
            .* notchResponse(s, shape(2:4)) .* notchResponse(s, shape(5:7));
        [screenedGains(k, :), estimatedCrossovers(k, :), upperCrossoverBounds(k, :)] = ...
            screenShape(unitLoop, modeBand, hz, gainScales, peakSensitivityTarget);
    end

    % A verified sole crossing lies in its sampled bracket. Check every
    % passing candidate that can still improve the best verified crossover.
    candidates = find(isfinite(estimatedCrossovers));
    [~, order] = sortrows([upperCrossoverBounds(candidates), ...
        estimatedCrossovers(candidates)], [-1, -2]);
    gains = [];
    bestCrossover = -Inf;
    for candidate = candidates(order).'
        if upperCrossoverBounds(candidate) <= bestCrossover
            break
        end
        [shapeIndex, ~] = ind2sub(size(screenedGains), candidate);
        trialGains = [screenedGains(candidate), shapes(shapeIndex, :)];
        [verified, controller] = Q2_2_Verify_Tuning1(P, trialGains, designMode);
        if verified.Pass && verified.Crossover_Hz > bestCrossover
            gains = trialGains;
            result = verified;
            C = controller;
            bestCrossover = verified.Crossover_Hz;
        end
    end

    assert(~isempty(gains), 'The grid contained no verified feasible tuning.');
    fprintf('Verified grid winner [Kp, wi, wn1, zz1, zp1, wn2, zz2, zp2]\n');
    fprintf('[%.17g', gains(1));
    fprintf(', %.12g', gains(2:end));
    fprintf(']\n');
    disp(result);
end

function response = notchResponse(s, settings)
    q = s/settings(1);
    response = (q.^2 + 2*settings(2)*q + 1)./(q.^2 + 2*settings(3)*q + 1);
end

function [kp, crossover, upperBound] = screenShape(Q, modeBand, hz, gainScales, peakSensitivityTarget)
    % With L = Kp*Q, each sample imposes |1 + Kp*Q| >= 1/peakSensitivityTarget.
    % The first positive root gives the gain cap before entering that circle.
    realQ = real(Q);
    imagQ = imag(Q);
    magSquared = abs(Q).^2;
    radiusSquared = (1/peakSensitivityTarget)^2;
    discriminant = radiusSquared*magSquared - imagQ.^2;
    valid = realQ < 0 & discriminant > 0;
    sensitivityCaps = (1 - radiusSquared) ...
        ./(-realQ(valid) + sqrt(discriminant(valid)));

    % Scaling Kp leaves each phase crossing frequency unchanged.
    [left, fraction] = bracketCrossings(imagQ, 0);
    phaseCrossReal = realQ(left) + fraction.*(realQ(left+1) - realQ(left));
    phaseCrossMagnitude = max([0, -phaseCrossReal]);
    gainMarginCap = 10^(-6.05/20)/phaseCrossMagnitude;
    modeCap = 10^(-6/20)/max(abs(Q(modeBand)));
    kpCap = min([6, sensitivityCaps, gainMarginCap, modeCap]);

    kp = NaN(size(gainScales));
    crossover = kp;
    upperBound = kp;
    magQ = sqrt(magSquared);
    for k = 1:numel(gainScales)
        trialGain = gainScales(k)*kpCap;
        [left, fraction] = bracketCrossings(trialGain*magQ, 1);
        if numel(left) ~= 1
            continue
        end
        atCrossover = Q(left) + fraction*(Q(left+1) - Q(left));
        phaseMargin = mod(rad2deg(angle(atCrossover)), 360) - 180;
        if phaseMargin < 30.5
            continue
        end
        kp(k) = trialGain;
        upperBound(k) = hz(left+1);
        crossover(k) = hz(left) + fraction*(upperBound(k) - hz(left));
    end
end

function [left, fraction] = bracketCrossings(y, level)
    left = reshape(find((y(1:end-1) >= level) ~= (y(2:end) >= level)), 1, []);
    fraction = (level - y(left))./(y(left+1) - y(left));
end
