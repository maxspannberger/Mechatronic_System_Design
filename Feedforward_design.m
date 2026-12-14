%% Q2.4 Feedforward design for the supplied plant
% Run with your chosen Q2.2 controller in the workspace as C. Keep C fixed
% in both diagrams so the comparison isolates the effect of feedforward.
% Controller_design_tweaked_retuned runs this comparison and exports the
% report plots when the hand-tuned "original" mode is selected.
assert(exist('C', 'var') == 1, 'Define the feedback controller C from Q2.2 first.');
assert(issiso(C) && C.Ts == 0, 'C must be a continuous-time SISO controller.');
scriptFolder = fileparts(mfilename('fullpath'));
plantFile = fullfile(scriptFolder, 'MSD2026_Plant_tf.mat');
plantData = load(plantFile, 'G');
P = plantData.G;
commandRise = 20e-3; % Chosen rise duration for the raised-cosine test input.

%% 1. Construct F = Q/P0
% Invert the rational plant only because inverting its 0.22 ms delay
% would require reference preview. Keep the delay in P for both loops.
P0 = P;
P0.InputDelay = 0;
[plantZeros, plantPoles, plantGain] = zpkdata(P0, 'v');
assert(all(real(plantZeros) < 0), 'A stable inverse requires left-half-plane plant zeros.');
% Inverting P0 gives 8 zeros and 5 poles. Three added poles make the
% inverse proper and the fourth makes its high-frequency gain roll off.
filterOrder = numel(plantPoles) - numel(plantZeros) + 1;

% The 20 ms raised-cosine rise spans half a cycle, giving 25 Hz as a
% characteristic frequency. The 120 Hz candidate gives the illustrative
% 20% error reduction at 25 Hz but increases error at 50 Hz. With 200 Hz
% poles, the nominal error ratios at 25 and 50 Hz are 0.519 and 0.950.
poleFrequencyHz = 200;
wPole = 2*pi*poleFrequencyHz;
% Swap plant poles and zeros for the inverse. The wPole power normalizes
% the added low-pass filter Q to unity DC gain.
F = zpk(plantPoles, [plantZeros; -wPole*ones(filterOrder, 1)], ...
    wPole^filterOrder/plantGain);
assert(isstable(F) && isproper(F), 'The feedforward model must be stable and proper.');
fprintf('Feedforward: %d low-pass poles at %.0f Hz, DC gain %.4f V/V.\n', ...
    filterOrder, poleFrequencyHz, dcgain(F));

%% 2. Show the poles and zeros of F
figure('Name', 'Q2.4 Feedforward pole-zero map');
pzmap(F);
grid on;
% The added poles share one location and appear as a single marker.
title(sprintf('Feedforward pole-zero map: %d added poles at %.2f s^{-1}', ...
    filterOrder, -wPole));

%% 3. Compare the candidate pole frequencies for the report
% For the nominal plant, PF = exp(-tau*s)*Q. The common sensitivity
% factor cancels from the error ratio, so this comparison uses |1-PF|.
checkFrequencies = [1; 2]/(2*commandRise);
candidatePoleHz = unique([120, 150, 200, poleFrequencyHz]);
tuningFrequencyHz = unique([linspace(0, 1.5*checkFrequencies(end), 751), ...
    checkFrequencies.']).';
delayResponse = exp(-2i*pi*tuningFrequencyHz*P.InputDelay);
candidateFilters = (1 + 1i*tuningFrequencyHz./candidatePoleHz).^(-filterOrder);
candidateErrorRatio = abs(1 - delayResponse.*candidateFilters);

[~, checkRows] = ismember(checkFrequencies, tuningFrequencyHz);
disp(table(candidatePoleHz.', candidateErrorRatio(checkRows(1),:).', ...
    candidateErrorRatio(checkRows(2),:).', ...
    'VariableNames', {'PoleFrequency_Hz', 'ErrorRatio_25_Hz', 'ErrorRatio_50_Hz'}));

tuningFigure = figure('Name', 'Q2.4 Filter pole frequency comparison', ...
    'Color', 'w', 'Position', [100 100 700 390]);
tuningAxes = axes(tuningFigure);
tuningCurves = plot(tuningAxes, tuningFrequencyHz, candidateErrorRatio, 'LineWidth', 1.5);
tuningAxes.FontSize = 16;
tuningCurves(candidatePoleHz == 150).LineStyle = '--';
tuningCurves(candidatePoleHz == poleFrequencyHz).LineWidth = 2.3;
hold on;
xline(checkFrequencies, ':');
yline(1, '--');
grid on;
xlim([0, tuningFrequencyHz(end)]);
xticks(unique([0, 10, 40, 60, tuningFrequencyHz(end), checkFrequencies.']));
xlabel('Reference excitation frequency (Hz)');
ylabel('Error ratio A(f)');
legend(tuningCurves, compose('%g Hz per pole', candidatePoleHz), ...
    'Location', 'southeast', 'FontSize', 16);
hold off;

%% 4. Add the low-pass poles one at a time
% For n identical poles, F_n = (wPole/(s+wPole))^n / P0. Evaluate the
% progression in frequency only. The stages with 0--2 added poles are improper.
addedPoleCounts = 0:filterOrder;
stageLabels = compose("%d added poles", addedPoleCounts);
stageLabels(1) = "Raw inverse";
stageLabels(2) = "1 added pole";
stageFrequencyHz = logspace(0, 5, 6000).';
stagePlant = reshape(freqresp(P0, 2*pi*stageFrequencyHz), [], 1);
stageResponse = (1 + 1i*stageFrequencyHz/poleFrequencyHz).^(-addedPoleCounts) ./ stagePlant;

% Each pole also adds phase lag. Compare the resulting nominal tracking
% error ratios using the same delay and reference frequencies as above.
stageFilters = (1 + 1i*tuningFrequencyHz/poleFrequencyHz).^(-addedPoleCounts);
stageErrorRatio = abs(1 - delayResponse.*stageFilters);

figure('Name', 'Q2.4 Filter progression');
tiledlayout(2, 1);
nexttile;
stageCurves = semilogx(stageFrequencyHz, 20*log10(abs(stageResponse)), 'LineWidth', 1.3);
stageCurves(end).LineWidth = 2.2;
xline(poleFrequencyHz, ':', 'Filter pole frequency');
grid on;
ylabel('|F_n| (dB)');
xlabel('Frequency (Hz)');
legend(stageCurves, stageLabels, 'Location', 'best');
nexttile;
stageErrorCurves = plot(tuningFrequencyHz, stageErrorRatio, 'LineWidth', 1.3);
stageErrorCurves(end).LineWidth = 2.2;
xline(checkFrequencies(1), ':', sprintf('%g Hz', checkFrequencies(1)));
xline(checkFrequencies(2), ':', sprintf('%g Hz', checkFrequencies(2)));
yline(1, '--', 'Equal error');
grid on;
xlabel('Reference excitation frequency (Hz)');
ylabel('Error ratio A(f)');

%% 5. Build both Figure 2 models with inputs r, d, n and output y
% State-space interconnections retain the delay inside the feedback loop.
plantBlock = ss(P);
plantBlock.InputName = 'v';
plantBlock.OutputName = 'x';
controllerBlock = ss(C);
controllerBlock.InputName = 'e';
controllerBlock.OutputName = 'u_fb';
feedforwardBlock = ss(F);
feedforwardBlock.InputName = 'r';
feedforwardBlock.OutputName = 'f';

errorSum = sumblk('e = r - y');
outputSum = sumblk('y = x + n');
inputNames = {'r', 'd', 'n'};
feedbackOnly = connect(plantBlock, controllerBlock, errorSum, outputSum, ...
    sumblk('v = u_fb + d'), inputNames, 'y');
feedbackWithFF = connect(plantBlock, controllerBlock, feedforwardBlock, ...
    errorSum, outputSum, sumblk('v = u_fb + f + d'), inputNames, 'y');
% Each model contains the three transfer paths. In the Command Window,
% use feedbackWithFF('y','d'), for example, to inspect Y/D.

%% 6. Compare tracking and check the measurement-noise gain
% Sample more densely around the supplied plant's flexible modes, where
% a coarse logarithmic grid can miss a peak in the closed-loop gain.
frequencyHz = unique([logspace(-1, 5, 34000), checkFrequencies.', ...
    linspace(2400, 4900, 2400)/(2*pi), linspace(12000, 18500, 5000)/(2*pi)]).';
w = 2*pi*frequencyHz;
responseFeedback = reshape(freqresp(feedbackOnly, w), 3, []).';
responseWithFF = reshape(freqresp(feedbackWithFF, w), 3, []).';
errorFeedback = 1 - responseFeedback(:,1);
errorWithFeedforward = 1 - responseWithFF(:,1);
feedforwardResponse = reshape(freqresp(F, w), [], 1);

% E/R with feedforward divided by E/R without it has magnitude |1-PF|.
% Evaluate that expression directly for the 25 and 50 Hz comparison.
referenceW = 2*pi*checkFrequencies;
referencePlant = reshape(freqresp(P, referenceW), [], 1);
referenceFF = reshape(freqresp(F, referenceW), [], 1);
errorRatio = abs(1 - referencePlant.*referenceFF);
disp(table(checkFrequencies, errorRatio, ...
    'VariableNames', {'Frequency_Hz', 'ErrorWithFF_over_ErrorWithoutFF'}));

% The third column is Y/N for the measured output in Figure 2, i.e. S.
% This frequency-grid check reports the sampled peak for the supplied C.
noiseGain = abs(responseWithFF(:,3));
noiseLimit = 1.5;
[peakNoiseGain, noisePeakIndex] = max(noiseGain);
fprintf('Peak sampled |Y/N|: %.3f V/V at %.2f Hz (limit < %.1f V/V).\n', ...
    peakNoiseGain, frequencyHz(noisePeakIndex), noiseLimit);
if peakNoiseGain >= noiseLimit
    fprintf('The sampled noise requirement is exceeded for the current C.\n');
end

figure('Name', 'Q2.4 Feedforward frequency response');
tiledlayout(3, 1);
nexttile;
semilogx(frequencyHz, 20*log10(abs(errorFeedback)), ...
    frequencyHz, 20*log10(abs(errorWithFeedforward)), 'LineWidth', 1.3);
grid on;
ylabel('|E/R| (dB)');
legend('Feedback only', 'Feedback + feedforward', 'Location', 'best');
nexttile;
semilogx(frequencyHz, 20*log10(abs(feedforwardResponse)), 'LineWidth', 1.3);
grid on;
ylabel('|F| (dB)');
nexttile;
semilogx(frequencyHz, noiseGain, 'LineWidth', 1.3);
yline(noiseLimit, '--', 'Q2.5 limit');
grid on;
xlabel('Frequency (Hz)');
ylabel('|Y/N| (V/V)');

%% 7. Simulate the same 0-to-10 V command through both structures
% For this comparison, choose a 5 ms hold at 0 V, a raised-cosine rise
% with zero slope at both ends, and a final hold at 10 V.
% A 10 us time step also resolves the supplied plant delay with 22 samples.
t = (0:10e-6:0.12).';
commandStart = 5e-3;
riseFraction = min(max((t - commandStart)/commandRise, 0), 1);
reference = 5*(1 - cos(pi*riseFraction));

% Simulate only the r input. The disturbance and noise inputs are zero.
outputFeedback = lsim(feedbackOnly('y','r'), reference, t);
outputWithFF = lsim(feedbackWithFF('y','r'), reference, t);
trackingErrorFeedback = reference - outputFeedback;
trackingErrorWithFF = reference - outputWithFF;
feedforwardVoltage = lsim(F, reference, t);
feedforwardLimit = 30;
peakFeedbackError = max(abs(trackingErrorFeedback));
peakFeedforwardError = max(abs(trackingErrorWithFF));
fprintf('Peak |r-y| for this move: %.4f V (feedback), %.4f V (with feedforward).\n', ...
    peakFeedbackError, peakFeedforwardError);
fprintf('Peak f for the %.0f ms raised-cosine rise: %.3f V (limit %.0f V).\n', ...
    1e3*commandRise, max(feedforwardVoltage), feedforwardLimit);

figure('Name', 'Q2.4 Tracking and feedforward voltage');
tiledlayout(3, 1);
timeMs = 1e3*t;
nexttile;
plot(timeMs, reference, 'k--', timeMs, outputFeedback, ...
    timeMs, outputWithFF, 'LineWidth', 1.3);
grid on;
ylabel('Output (V)');
legend('Reference r', 'Feedback only', 'Feedback + feedforward', 'Location', 'best');
nexttile;
plot(timeMs, trackingErrorFeedback, timeMs, trackingErrorWithFF, 'LineWidth', 1.3);
grid on;
ylabel('r - y (V)');
legend('Feedback only', 'Feedback + feedforward', 'Location', 'best');
nexttile;
plot(timeMs, feedforwardVoltage, 'LineWidth', 1.3);
yline(feedforwardLimit, '--', 'Q2.5 limit');
grid on;
xlabel('Time (ms)');
ylabel('Feedforward f (V)');

if exist('exportQ24ReportFigures', 'var') && exportQ24ReportFigures
    outputFolder = fullfile(scriptFolder, 'output', 'pdf');
    if ~isfolder(outputFolder)
        mkdir(outputFolder);
    end
    exportgraphics(tuningFigure, fullfile(outputFolder, 'q24-pole-selection.pdf'), ...
        'ContentType', 'vector');

    % Show the move and recovery at a readable scale in the report.
    trackingFigure = figure('Name', 'Q2.4 Tracking error comparison', ...
        'Color', 'w', 'Position', [100 100 700 390]);
    reportAxes = axes(trackingFigure);
    plot(reportAxes, timeMs, trackingErrorFeedback, '-', ...
        timeMs, trackingErrorWithFF, '--', 'LineWidth', 1.5);
    reportAxes.FontSize = 16;
    grid(reportAxes, 'on');
    xlabel(reportAxes, 'Time (ms)');
    ylabel(reportAxes, 'r - y (V)');
    xlim(reportAxes, [0, 1e3*(commandStart + commandRise + 0.015)]);
    legend(reportAxes, 'Feedback only', 'Feedback + feedforward', ...
        'Location', 'best', 'FontSize', 16);
    exportgraphics(trackingFigure, fullfile(outputFolder, 'q24-tracking-error.pdf'), ...
        'ContentType', 'vector');
end
