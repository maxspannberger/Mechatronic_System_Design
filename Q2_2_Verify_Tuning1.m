function [result, C] = Q2_2_Verify_Tuning1(P, gains, designMode)
%Q2_2_VERIFY_TUNING1 Check a PI + two-notch controller on the delayed plant.
%   Gains are [Kp, wi, wn1, zz1, zp1, wn2, zz2, zp2], with angular
%   frequencies in rad/s. Crossover_Hz is the open-loop unity-gain crossing.
%   Bandwidth_Hz is the first falling closed-loop -3 dB crossing.
%   Use designMode = "Q2.5" for the additional peak noise gain limit.

    if nargin < 3
        designMode = "Q2.2";
    end
    designMode = string(designMode);
    assert(isscalar(designMode) && any(designMode == ["Q2.2", "Q2.5"]), ...
        'Select "Q2.2" or "Q2.5" for the tuning requirements.');

    s = tf('s');
    C = gains(1)*(1 + gains(2)/s);
    for k = [3, 6]
        wn = gains(k);
        C = C*(s^2 + 2*gains(k+1)*wn*s + wn^2) ...
            /(s^2 + 2*gains(k+2)*wn*s + wn^2);
    end
    L = P*C;
    margins = allmargin(L);

    modeEdges = [12000, 15000]/(2*pi);
    hz = unique([logspace(-3, log10(2e5), 40000), 100:0.015:1050, ...
        modeEdges(1):0.20:modeEdges(2), modeEdges(2)]);
    evaluate = @(f) reshape(freqresp(L, 2*pi*f), 1, []);
    response = evaluate(hz);
    tracking = @(f) abs(1 - 1./(1 + evaluate(f)));
    bandwidth = firstCrossing(tracking, hz, abs(response./(1 + response)));

    sensitivity = @(f) abs(1./(1 + evaluate(f)));
    [peakS, peakHz] = refinePeak(sensitivity, hz, abs(1./(1 + response)));
    inBand = hz >= modeEdges(1) & hz <= modeEdges(2);
    modePeak = refinePeak(@(f) abs(evaluate(f)), hz(inBand), abs(response(inBand)));

    stable = margins.Stable == 1;
    gainMargin = 20*log10(min([Inf; margins.GainMargin(:)], [], 'omitnan'));
    phaseMargin = min([NaN; margins.PhaseMargin(:)], [], 'omitnan');
    unityCrossings = margins.PMFrequency(isfinite(margins.PMFrequency));
    crossovers = numel(unityCrossings);
    crossoverHz = min([NaN; unityCrossings(:)/(2*pi)], [], 'omitnan');
    peakS_dB = 20*log10(peakS);
    modePeak_dB = 20*log10(modePeak);
    pass = stable && gainMargin >= 6 && phaseMargin >= 30 ...
        && peakS_dB <= 6 && crossovers == 1 && modePeak_dB <= -6;
    if designMode == "Q2.5"
        pass = pass && peakS < 1.5;
    end
    result = table(crossoverHz, bandwidth, gainMargin, phaseMargin, peakS, peakS_dB, peakHz, ...
        crossovers, modePeak_dB, stable, pass, 'VariableNames', ...
        {'Crossover_Hz', 'Bandwidth_Hz', 'GM_dB', 'PM_deg', 'PeakS', 'PeakS_dB', 'PeakS_Hz', ...
         'Crossovers', 'Mode2Peak_dB', 'Stable', 'Pass'});
end

function bandwidth = firstCrossing(magnitude, hz, samples)
    threshold = 10^(-3/20);
    residual = @(f) magnitude(f) - threshold;
    crossing = find(samples(1:end-1) >= threshold & samples(2:end) < threshold, 1);
    bandwidth = NaN;
    if isempty(crossing)
        crossing = numel(hz);
    else
        bandwidth = fzero(residual, hz(crossing:crossing+1));
    end

    % A narrow dip near a notch can sit just between frequency samples.
    % Refine earlier local minima within 0.06 dB of the threshold.
    middle = samples(2:end-1);
    minima = find(middle <= samples(1:end-2) & middle <= samples(3:end) ...
        & middle <= threshold*10^(0.06/20)) + 1;
    for k = reshape(minima(minima <= crossing), 1, [])
        [dipHz, dip] = fminbnd(magnitude, hz(k-1), hz(k+1));
        if dip < threshold && samples(k-1) >= threshold
            bandwidth = fzero(residual, [hz(k-1), dipHz]);
            return
        end
    end
end

function [peak, peakHz] = refinePeak(magnitude, hz, samples)
    [peak, index] = max(samples);
    peakHz = hz(index);
    if index > 1 && index < numel(hz)
        [refinedHz, minusPeak] = fminbnd(@(f) -magnitude(f), hz(index-1), hz(index+1));
        if -minusPeak > peak
            peak = -minusPeak;
            peakHz = refinedHz;
        end
    end
end
