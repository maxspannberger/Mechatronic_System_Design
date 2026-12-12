%% Q2.5 Practical limits and final design
% Run with MSD2026_Plant_tf.mat beside this script (Control System Toolbox).
% The gains are the PI + two-notch result selected by the Rodiani optimizer.
scriptFolder = fileparts(mfilename('fullpath'));
plantData = load(fullfile(scriptFolder, 'MSD2026_Plant_tf.mat'), 'G');
P = plantData.G;
s = tf('s');
notch = @(wn, zz, zp) (s^2 + 2*zz*wn*s + wn^2)/(s^2 + 2*zp*wn*s + wn^2);
C = (1.195 + 1653.88/s)*notch(3066, 0.0918, 0.965)*notch(13471, 0.0204, 0.247);

% Earlier fixed two-notch tuning from the assignment folder, for comparison.
Cbaseline = 2.2*(1 + 1000/s)*notch(3040, 0.10, 1.30)*notch(13471, 0.08, 0.65);
referenceLimit = 10;       % V
feedforwardLimit = 30;     % V
noiseLimit = 1.5;          % V/V, strict upper bound
gainMarginLimit = 6;       % dB
phaseMarginLimit = 30;     % degrees
modulusLimit_dB = 6;       % Q2.2 convention: 20*log10(peak |S|)

%% Q2.4 feedforward filter applied to the supplied delayed plant
% Invert the rational part of P. Retain the input delay in P for the tests.
P0 = P;
P0.InputDelay = 0;
[plantZeros, plantPoles, plantGain] = zpkdata(P0, 'v');
poleCount = numel(plantPoles) - numel(plantZeros) + 1;
filterFrequencyHz = 200;
wPole = 2*pi*filterFrequencyHz;
F = zpk(plantPoles, [plantZeros; -wPole*ones(poleCount, 1)], ...
    wPole^poleCount/plantGain);
assert(isstable(F) && isproper(F), 'The feedforward filter must be stable and proper.');

%% Measurement-noise gain and feedback margins
% For Figure 2, n is added to the measured output y. With r = d = 0,
% Y/N = S = 1/(1+P*C) in both structures because F takes only r as input.
% S tends to 0 at DC and to 1 at high frequency. Include dense bands near
% the flexible modes and refine the largest sampled peak on the delayed loop.
frequencyHz = unique([logspace(-1, 5, 34000), ...
    linspace(2400, 4900, 2400)/(2*pi), linspace(12000, 18500, 5000)/(2*pi)]);
baseline = feedbackMetrics(P*Cbaseline, frequencyHz);
final = feedbackMetrics(P*C, frequencyHz);

%% Voltage and tracking for one 0 to 10 V reference
% Hold for 5 ms, rise over 20 ms with a raised cosine, then hold at 10 V.
time = (0:10e-6:0.120).';
startTime = 5e-3;
riseTime = 20e-3;
riseFraction = min(max((time - startTime)/riseTime, 0), 1);
reference = referenceLimit*(1 - cos(pi*riseFraction))/2;

plantBlock = ss(P);
plantBlock.InputName = 'v';
plantBlock.OutputName = 'y';
controllerBlock = ss(C);
controllerBlock.InputName = 'e';
controllerBlock.OutputName = 'u_fb';
feedforwardBlock = ss(F);
feedforwardBlock.InputName = 'r';
feedforwardBlock.OutputName = 'f';
withFeedforward = connect(plantBlock, controllerBlock, feedforwardBlock, ...
    sumblk('e = r - y'), sumblk('v = u_fb + f'), 'r', 'y');

outputFB = lsim(feedback(P*C, 1), reference, time);
outputFF = lsim(withFeedforward, reference, time);
f = lsim(F, reference, time);
errorFB = reference - outputFB;
errorFF = reference - outputFF;
peakErrorFB = max(abs(errorFB));
peakErrorFF = max(abs(errorFF));
peakFeedforward = max(f);

%% Results to report
fprintf('\nQ2.5 Practical limits and final design\n');
fprintf('Nominal plant input delay: %.3f ms.\n', 1e3*P.InputDelay);
fprintf('Feedforward: rational plant inverse with %d added poles at %.0f Hz.\n', ...
    poleCount, filterFrequencyHz);
fprintf('Noise check: Y/N = S = 1/(1+P*C), requiring max |S| < %.1f V/V.\n', noiseLimit);
fprintf('Checked %.2g Hz to %.0f Hz, with local peak refinement.\n', ...
    frequencyHz(1), frequencyHz(end));
fprintf('Peak |S|: %.6f V/V (%.3f dB) at %.2f Hz.\n', ...
    final.PeakNoise, final.PeakNoise_dB, final.PeakNoise_Hz);
fprintf(['Reference: %.0f ms at 0 V, %.0f ms raised-cosine rise to %.0f V, ' ...
    'then hold to %.0f ms (%.0f us sample interval).\n'], ...
    1e3*startTime, 1e3*riseTime, referenceLimit, 1e3*time(end), 1e6*(time(2)-time(1)));
fprintf('Largest feedforward voltage: %.3f V (limit %.0f V).\n', peakFeedforward, feedforwardLimit);
fprintf('Peak |r-y|: %.4f V with feedback, %.4f V with feedback + feedforward.\n', ...
    peakErrorFB, peakErrorFF);
fprintf('Tracking error reduction for this reference: %.1f%%.\n', 100*(1-peakErrorFF/peakErrorFB));

requirement = ["Reference minimum (V)"; "Reference maximum (V)"; ...
    "Feedforward maximum (V)"; "Peak noise gain (V/V)"; "Closed-loop stable"; ...
    "Gain margin (dB)"; "Phase margin (deg)"; "Peak sensitivity (dB)"];
measured = [min(reference); max(reference); peakFeedforward; final.PeakNoise; ...
    final.Stable; final.GainMargin_dB; final.PhaseMargin_deg; final.PeakNoise_dB];
comparison = [">="; "<="; "<="; "<"; "=="; ">="; ">="; "<="];
limit = [0; referenceLimit; feedforwardLimit; noiseLimit; 1; ...
    gainMarginLimit; phaseMarginLimit; modulusLimit_dB];
pass = [min(reference) >= 0; max(reference) <= referenceLimit; ...
    peakFeedforward <= feedforwardLimit; final.PeakNoise < noiseLimit; final.Stable; ...
    final.GainMargin_dB >= gainMarginLimit; final.PhaseMargin_deg >= phaseMarginLimit; ...
    final.PeakNoise_dB <= modulusLimit_dB];
status = repmat("FAIL", size(pass));
status(pass) = "PASS";
requirements = table(requirement, measured, comparison, limit, status, ...
    'VariableNames', {'Requirement', 'Value', 'Comparison', 'Limit', 'Result'});
disp(requirements);

feedbackComparison = table(["Earlier two-notch"; "Selected Rodiani two-notch"], ...
    [baseline.Bandwidth_Hz; final.Bandwidth_Hz], [baseline.PeakNoise; final.PeakNoise], ...
    'VariableNames', {'Controller', 'Feedback_Bandwidth_Hz', 'Peak_Noise_Gain_V_per_V'});
disp(feedbackComparison);
fprintf('Bandwidth in this comparison is the first feedback-only closed-loop -3 dB crossing.\n');
if all(pass)
    fprintf('Final design passes all displayed checks.\n');
else
    warning('The final design exceeds or misses at least one reported requirement.');
end

%% Report figures
outputFolder = fullfile(scriptFolder, 'output', 'q25');
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
noiseFigure = figure('Name', 'Q2.5 Noise gain', 'Color', 'w', 'Position', [100 100 840 470]);
semilogx(frequencyHz, final.NoiseGain, 'LineWidth', 1.6);
hold on;
semilogx(frequencyHz, baseline.NoiseGain, '--', 'LineWidth', 1.2);
yline(noiseLimit, ':', 'LineWidth', 1.4);
plot(final.PeakNoise_Hz, final.PeakNoise, 'o', 'HandleVisibility', 'off');
grid on;
ylim([0, 1.08*max([noiseLimit, final.PeakNoise, baseline.PeakNoise])]);
xlabel('Frequency (Hz)');
ylabel('|Y/N| (V/V)');
title('Noise gain to measured output');
legend('Selected Rodiani tuning', 'Earlier two-notch tuning', ...
    sprintf('%g V/V limit', noiseLimit), 'Location', 'best');
exportgraphics(noiseFigure, fullfile(outputFolder, 'q25-noise-gain.png'), 'Resolution', 300);

timeFigure = figure('Name', 'Q2.5 Tracking and feedforward voltage', ...
    'Color', 'w', 'Position', [100 100 840 760]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
timeMs = 1e3*time;
nexttile;
plot(timeMs, reference, 'k--', timeMs, outputFB, timeMs, outputFF, 'LineWidth', 1.3);
grid on;
title('Tracking of the 0 to 10 V raised-cosine move');
ylabel('Output (V)');
legend('Reference', 'Feedback only', 'Feedback + feedforward', 'Location', 'southeast');
nexttile;
plot(timeMs, errorFB, timeMs, errorFF, 'LineWidth', 1.3);
grid on;
ylabel('Tracking error (V)');
legend('Feedback only', 'Feedback + feedforward', 'Location', 'northeast');
nexttile;
plot(timeMs, f, 'LineWidth', 1.3);
yline(feedforwardLimit, '--', sprintf('%g V limit', feedforwardLimit));
grid on;
ylim([min(0, min(f)), 1.1*max(feedforwardLimit, peakFeedforward)]);
xlabel('Time (ms)');
ylabel('Feedforward f (V)');
exportgraphics(timeFigure, fullfile(outputFolder, 'q25-tracking-and-feedforward.png'), 'Resolution', 300);
fprintf('Report figures saved to %s\n', outputFolder);

function result = feedbackMetrics(loop, frequencyHz)
    response = reshape(freqresp(loop, 2*pi*frequencyHz), 1, []);
    noiseGain = abs(1./(1 + response));
    [peak, i] = max(noiseGain);
    peakHz = frequencyHz(i);
    if i > 1 && i < numel(frequencyHz)
        objective = @(logHz) -abs(1/(1 + loopAtHz(loop, exp(logHz))));
        [refinedLogHz, negativePeak] = fminbnd(objective, ...
            log(frequencyHz(i-1)), log(frequencyHz(i+1)));
        if -negativePeak > peak
            peak = -negativePeak;
            peakHz = exp(refinedLogHz);
        end
    end

    % The integral term gives a unit DC gain for feedback-only tracking.
    threshold = 10^(-3/20);
    crossing = find(abs(response./(1 + response)) < threshold, 1, 'first');
    bandwidth = NaN;
    if ~isempty(crossing) && crossing > 1
        bandwidth = fzero(@(hz) trackingMagnitude(loopAtHz(loop, hz)) - threshold, ...
            frequencyHz(crossing-1:crossing));
    end

    margins = allmargin(loop);
    result = struct('NoiseGain', noiseGain, 'PeakNoise', peak, 'PeakNoise_Hz', peakHz, ...
        'PeakNoise_dB', 20*log10(peak), 'Bandwidth_Hz', bandwidth, ...
        'Stable', margins.Stable == 1, ...
        'GainMargin_dB', 20*log10(min([Inf; margins.GainMargin(:)], [], 'omitnan')), ...
        'PhaseMargin_deg', min([Inf; margins.PhaseMargin(:)], [], 'omitnan'));
end

function response = loopAtHz(loop, hz)
    response = squeeze(freqresp(loop, 2*pi*hz));
end

function magnitude = trackingMagnitude(response)
    magnitude = abs(response/(1 + response));
end
