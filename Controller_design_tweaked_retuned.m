%% PI + two notches based on Controller_design_tweaked.m
% Run this script with MSD2026_Plant_tf.mat beside it (Control System Toolbox).
clear; clc; close all

%% Select a tuning, or edit its row below
designMode = "original";  % "original", "Q2.2", or "Q2.5"
designs = ["original"; "Q2.2"; "Q2.5"];
% Rows match designs above. Frequencies are in rad/s.
%           Kp     wi    wn     zz     zp     wn2    zz2     zp2
settings = [2.65   1000  3040   0.100  1.300  13471  0.0800  0.6500;
            5.98    134  3115   0.059  1.790  13475  0.0172  0.1280;
            3.60    114  3089   0.111  1.994  13527  0.0262  0.1263];
selected = find(designs == designMode, 1);
assert(~isempty(selected), 'Set designMode to "original", "Q2.2", or "Q2.5".');

%% Plant and controller
scriptFolder = fileparts(mfilename('fullpath'));
plantData = load(fullfile(scriptFolder, 'MSD2026_Plant_tf.mat'), 'G');
P = plantData.G;  % retain the 0.22 ms input delay
s = tf('s');
notch = @(wn, zz, zp) (s^2 + 2*zz*wn*s + wn^2)/(s^2 + 2*zp*wn*s + wn^2);
controllers = cell(size(designs));
loops = cell(size(designs));
hz = unique([logspace(-2, 5, 30000), 100:0.1:1050, 1900:0.1:2950]);
marginLimit_dB = 6;
noiseLimit = 1.5;
distanceLimit = 10^(-marginLimit_dB/20);

for k = 1:numel(designs)
    x = settings(k, :);
    controllers{k} = x(1)*(1 + x(2)/s); %*notch(x(3), x(4), x(5))*notch(x(6), x(7), x(8));
    loops{k} = P*controllers{k};
    [metrics(k, 1), loopResponses(k, :)] = loopMetrics(loops{k}, hz); %#ok<SAGROW>
end
C = controllers{selected};
L = loops{selected};
T = feedback(L, 1);
parameters = num2cell(settings(selected, :));
[Kp, wi, wn, zz, zp, wn2, zz2, zp2] = deal(parameters{:});

%% Compare bandwidth and margins for all three settings
results = [table(designs, 'VariableNames', {'Design'}), struct2table(metrics)];
results.PassQ22 = results.Stable & results.GM_dB >= 6 & results.PM_deg >= 30 ...
    & results.PeakS_dB <= marginLimit_dB;
results.PassModeGuard = results.Crossovers == 1 & results.Mode2Peak_dB <= -6;
results.PassQ25Noise = results.PeakS < noiseLimit;
fprintf('Selected settings: %s\n', designMode);
disp(results);
fprintf('Bandwidth: first closed-loop |T| = -3 dB crossing.\n');
fprintf('Modulus margin: 20*log10(peak |S|) <= %.0f dB (Nyquist distance >= %.4f).\n', ...
    marginLimit_dB, distanceLimit);
fprintf('Q2.5 noise: |Y/N| = |S|, requiring peak |S| < %.1f V/V.\n', noiseLimit);

%% Bode, Nyquist, and step plots
compare = unique([1, selected], 'stable');
labels = cellstr(designs(compare));
opts = bodeoptions;
opts.FreqUnits = 'Hz';
opts.Grid = 'on';
plotHz = logspace(0, 4, 4000);
figure('Name', 'Open-loop Bode comparison', 'Color', 'w');
bodeplot(loops{compare}, 2*pi*plotHz, opts);
title('Open loop L = PC');
legend(labels, 'Location', 'best');

figure('Name', 'Nyquist and modulus margin', 'Color', 'w');
drawNyquist(L, hz, metrics(selected).PeakS_Hz, distanceLimit);
title("Nyquist plot, " + designMode);

figure('Name', 'Tracking bandwidth and noise gain', 'Color', 'w');
tiledlayout(2, 1, 'TileSpacing', 'compact');
inBand = hz >= 1 & hz <= 4000;
Splot = 1./(1 + loopResponses(compare, inBand));
nexttile;
semilogx(hz(inBand), 20*log10(abs(1-Splot.')), 'LineWidth', 1.2);
yline(-3, 'k:', '-3 dB', 'HandleVisibility', 'off');
grid on;
ylabel('|T| (dB)');
legend(labels, 'Location', 'best');
nexttile;
semilogx(hz(inBand), abs(Splot.'), 'LineWidth', 1.2);
yline(noiseLimit, 'k:', 'Q2.5 limit', 'HandleVisibility', 'off');
grid on;
ylabel('|S| (V/V)');
xlabel('Frequency (Hz)');

figure('Name', 'Feedback-only step response', 'Color', 'w');
trackingLoops = cellfun(@(loop) feedback(loop, 1), loops(compare), 'UniformOutput', false);
step(trackingLoops{:});
grid on;
legend(labels, 'Location', 'best');
disp(stepinfo(T));

figure('Name', 'Plant frequency response', 'Color', 'w');
bodeplot(P, 2*pi*plotHz, opts);
title('Plant P with input delay');

if designMode == "Q2.2"
    % A loop can clear GM and PM while approaching -1 between the crossings.
    example = exp(-0.4*s)/s*(s^2/2.5^2 + s/(5*2.5) + 1) / ...
        (s^2/2.6^2 + s/(10*2.6) + 1);
    exampleHz = logspace(-3, 2, 15000);
    m = loopMetrics(example, exampleHz);
    fprintf('Nyquist example: GM %.2f dB, PM %.2f deg, modulus margin %.2f dB.\n', ...
        m.GM_dB, m.PM_deg, m.PeakS_dB);
    figure('Name', 'Nyquist counterexample', 'Color', 'w');
    drawNyquist(example, exampleHz, m.PeakS_Hz, distanceLimit);
    title('Adequate gain and phase margins with a poor modulus margin');
elseif designMode == "Q2.5"
    checkFeedforward(P, C, T);
end

%% Local functions
function [r, response] = loopMetrics(L, hz)
    response = loopAtHz(L, hz);
    sensitivity = @(f) abs(1./(1 + loopAtHz(L, f)));
    [peak, peakHz] = refinePeak(sensitivity, hz, abs(1./(1 + response)));
    margins = allmargin(L);
    gainCrossings = margins.PMFrequency(isfinite(margins.PMFrequency))/(2*pi);

    threshold = 10^(-3/20);
    crossing = find(abs(response./(1 + response)) < threshold, 1, 'first');
    bw = NaN;
    if ~isempty(crossing) && crossing > 1
        tracking = @(f) abs(1 - 1./(1 + loopAtHz(L, f)));
        bw = fzero(@(f) tracking(f) - threshold, hz(crossing-1:crossing));
    end
    r = struct('Stable', margins.Stable == 1, 'Bandwidth_Hz', bw, ...
        'Crossover_Hz', min([NaN; gainCrossings(:)], [], 'omitnan'), ...
        'Crossovers', numel(gainCrossings), ...
        'GM_dB', 20*log10(min([Inf; margins.GainMargin(:)], [], 'omitnan')), ...
        'PM_deg', min([NaN; margins.PhaseMargin(:)], [], 'omitnan'), ...
        'PeakS', peak, 'PeakS_dB', 20*log10(peak), 'PeakS_Hz', peakHz, ...
        'MinDistance', 1/peak, 'Mode2Peak_dB', peakLoopBand(L, hz, [1.2e4 1.5e4]), ...
        'Mode3Peak_dB', peakLoopBand(L, hz, [1.6e4 1.85e4]));
end

function peak_dB = peakLoopBand(L, hz, omegaRange)
    limits = omegaRange/(2*pi);
    band = [limits(1), hz(hz > limits(1) & hz < limits(2)), limits(2)];
    magnitude = @(f) abs(loopAtHz(L, f));
    peak_dB = 20*log10(refinePeak(magnitude, band, magnitude(band)));
end

function [peak, peakHz] = refinePeak(magnitude, hz, samples)
    [peak, i] = max(samples);
    peakHz = hz(i);
    if i > 1 && i < numel(hz)
        [refinedHz, minusPeak] = fminbnd(@(f) -magnitude(f), hz(i-1), hz(i+1));
        if -minusPeak > peak
            peak = -minusPeak;
            peakHz = refinedHz;
        end
    end
end

function response = loopAtHz(L, hz)
    response = reshape(freqresp(L, 2*pi*hz), 1, []);
end

function drawNyquist(L, hz, peakHz, distanceLimit)
    response = loopAtHz(L, hz);
    closest = loopAtHz(L, peakHz);
    theta = linspace(0, 2*pi, 500);
    plot(real(response), imag(response), 'b', real(response), -imag(response), 'b--');
    hold on;
    plot(cos(theta), sin(theta), 'k:');
    plot(-1+distanceLimit*cos(theta), distanceLimit*sin(theta), 'r--');
    plot([-1, real(closest)], [0, imag(closest)], 'm-o', 'LineWidth', 1.2);
    axis equal;
    xlim([-1.85 1.15]);
    ylim([-1.35 1.35]);
    grid on;
    xlabel('Re L');
    ylabel('Im L');
    legend('Positive frequencies', 'Negative frequencies', '|L| = 1', ...
        '6 dB modulus-margin circle', 'Minimum distance to -1', 'Location', 'southoutside');
end

function checkFeedforward(P, C, T)
    % Invert the rational plant and roll off with four nominal poles at 200 Hz.
    P0 = P;
    P0.InputDelay = 0;
    [z, p, k] = zpkdata(P0, 'v');
    poleCount = numel(p) - numel(z) + 1;
    wp = 2*pi*200;
    F = zpk(p, [z; -wp*ones(poleCount, 1)], wp^poleCount/k);
    time = (0:10e-6:0.12).';
    fraction = min(max((time-0.005)/0.020, 0), 1);
    reference = 5*(1-cos(pi*fraction));
    f = lsim(F, reference, time);

    plant = ss(P);
    plant.InputName = 'v';
    plant.OutputName = 'y';
    controller = ss(C);
    controller.InputName = 'e';
    controller.OutputName = 'u_fb';
    feedforward = ss(F);
    feedforward.InputName = 'r';
    feedforward.OutputName = 'f';
    withFeedforward = connect(plant, controller, feedforward, ...
        sumblk('e = r - y'), sumblk('v = u_fb + f'), 'r', 'y');
    outputFB = lsim(T, reference, time);
    outputFF = lsim(withFeedforward, reference, time);
    fprintf('Q2.5 peak feedforward voltage: %.3f V (limit 30 V, pass: %d).\n', ...
        max(f), max(f) <= 30);
    fprintf('Peak tracking error: %.4f V with feedback, %.4f V with feedforward.\n', ...
        max(abs(reference-outputFB)), max(abs(reference-outputFF)));

    figure('Name', 'Q2.5 tracking and feedforward voltage', 'Color', 'w');
    tiledlayout(2, 1, 'TileSpacing', 'compact');
    nexttile;
    plot(1e3*time, reference, 'k--', 1e3*time, outputFB, 1e3*time, outputFF);
    grid on;
    ylabel('Output (V)');
    legend('Reference', 'Feedback only', 'Feedback + feedforward', 'Location', 'best');
    nexttile;
    plot(1e3*time, f);
    yline(30, '--', '30 V limit');
    grid on;
    ylabel('Feedforward voltage (V)');
    xlabel('Time (ms)');
end
