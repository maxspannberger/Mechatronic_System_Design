%% Reproduce the deterministic Q2.2 grid search
% Run with MSD2026_Plant_tf.mat and Q2_2_Verify_Tuning.m in the same folder.
% Try prescribed PI zero and notch settings, then determine Kp for each.
% The winning row uses the same order as Controller_design_tweaked_retuned.m.

plantFile = fullfile(fileparts(mfilename('fullpath')), 'MSD2026_Plant_tf.mat');
gridPlant = load(plantFile, 'G');
[gridGains, gridResult, C_grid] = runGridSearch(gridPlant.G);

function [gains, result, C] = runGridSearch(P)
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
    bestBandwidth = -Inf;
    gains = [];
    fprintf('Evaluating %d PI and notch shapes on the supplied plant.\n', size(shapes, 1));

    for k = 1:size(shapes, 1)
        shape = shapes(k, :);
        unitLoop = plantResponse .* (1 + shape(1)./s) ...
            .* notchResponse(s, shape(2:4)) .* notchResponse(s, shape(5:7));
        [kp, bandwidth] = screenShape(unitLoop, modeBand, hz);
        if bandwidth > bestBandwidth
            gains = [kp, shape];
            bestBandwidth = bandwidth;
        end
    end

    assert(~isempty(gains), 'The grid contained no feasible tuning.');
    gains(1) = round(gains(1), 2);
    [result, C] = Q2_2_Verify_Tuning(P, gains);
    assert(result.Pass, 'The rounded grid winner failed verification.');
    fprintf('Verified grid winner [Kp, wi, wn1, zz1, zp1, wn2, zz2, zp2]\n');
    fprintf('[%.12g', gains(1));
    fprintf(', %.12g', gains(2:end));
    fprintf(']\n');
    disp(result);
end

function response = notchResponse(s, settings)
    q = s/settings(1);
    response = (q.^2 + 2*settings(2)*q + 1)./(q.^2 + 2*settings(3)*q + 1);
end

function [kp, bandwidth] = screenShape(Q, modeBand, hz)
    % With L = Kp*Q, each sample imposes |1 + Kp*Q| >= 1/1.988.
    % The first positive root gives the gain cap before entering that circle.
    realQ = real(Q);
    imagQ = imag(Q);
    magSquared = abs(Q).^2;
    radiusSquared = (1/1.988)^2;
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

    bandwidth = -Inf;
    kp = NaN;
    threshold = 10^(-3/10);
    magQ = sqrt(magSquared);
    for scale = [0.99999, 0.98, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50]
        trialGain = scale*kpCap;
        [left, fraction] = bracketCrossings(trialGain*magQ, 1);
        if numel(left) ~= 1
            continue
        end
        atCrossover = Q(left) + fraction*(Q(left+1) - Q(left));
        phaseMargin = mod(rad2deg(angle(atCrossover)), 360) - 180;
        if phaseMargin < 30.5
            continue
        end
        loopMagnitudeSquared = trialGain^2*magSquared;
        trackingSquared = loopMagnitudeSquared ...
            ./(1 + 2*trialGain*realQ + loopMagnitudeSquared);
        first = find(trackingSquared(1:end-1) >= threshold ...
            & trackingSquared(2:end) < threshold, 1);
        if ~isempty(first)
            weight = (threshold - trackingSquared(first)) ...
                /(trackingSquared(first+1) - trackingSquared(first));
            bandwidth = hz(first) + weight*(hz(first+1) - hz(first));
            kp = trialGain;
            return
        end
    end
end

function [left, fraction] = bracketCrossings(y, level)
    left = reshape(find((y(1:end-1) >= level) ~= (y(2:end) >= level)), 1, []);
    fraction = (level - y(left))./(y(left+1) - y(left));
end
