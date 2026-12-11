%% Q2.4 Feedforward design for the supplied plant
% Run with your chosen Q2.2 controller in the workspace as C. Keep C fixed
% in both diagrams so the comparison isolates the effect of feedforward.
assert(exist('C', 'var') == 1, 'Define the feedback controller C from Q2.2 first.');
assert(issiso(C) && C.Ts == 0, 'C must be a continuous-time SISO controller.');
plantFile = fullfile(fileparts(mfilename('fullpath')), 'MSD2026_Plant_tf.mat');
plantData = load(plantFile, 'G');
P = plantData.G;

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

%% 2. Build both Figure 2 models with inputs r, d, n and output y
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

%% 3. Compare tracking and check the measurement-noise gain
% Sample more densely around the supplied plant's flexible modes, where
% a coarse logarithmic grid can miss a peak in the closed-loop gain.
checkFrequencies = [25; 50];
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

%% 4. Simulate the same 0-to-10 V command through both structures
% The 20 ms motion is a smooth example for Q2.5. Hold 0 V for 5 ms, use
% a raised cosine with zero slope at both ends, then hold at 10 V.
% A 10 us time step also resolves the supplied plant delay with 22 samples.
t = (0:10e-6:0.12).';
commandStart = 5e-3;
commandRise = 20e-3;
riseFraction = min(max((t - commandStart)/commandRise, 0), 1);
reference = 5*(1 - cos(pi*riseFraction));

% Simulate only the r input. The disturbance and noise inputs are zero.
outputFeedback = lsim(feedbackOnly('y','r'), reference, t);
outputWithFF = lsim(feedbackWithFF('y','r'), reference, t);
trackingErrorFeedback = reference - outputFeedback;
trackingErrorWithFF = reference - outputWithFF;
feedforwardVoltage = lsim(F, reference, t);
feedforwardLimit = 30;
fprintf('Peak |r-y| for this move: %.4f V (feedback), %.4f V (with feedforward).\n', ...
    max(abs(trackingErrorFeedback)), max(abs(trackingErrorWithFF)));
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
