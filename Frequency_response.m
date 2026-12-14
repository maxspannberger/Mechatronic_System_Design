clear
clc
close all

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);

Ts = 30e-6;
Fs = 1/Ts;
fprintf('Nyquist frequency: %.2f kHz\n', Fs/2000);

% Sample indices in the supplied recording. The first is based on the
% transition from the steady sine to the chirp; the others are sweep resets.
% The last edge starts an incomplete sweep.
sweepEdges = [73614, 120370, 167229, 214146, 261091, ...
              308013, 354957, 401726, 448393, 495103];
assert(sweepEdges(end) <= numel(signals.r) + 1, ...
    'The recording does not cover the expected chirps.');
sweepTimes = (sweepEdges - 1) * Ts;
sweepLengths = diff(sweepEdges);
analysisRows = sweepEdges(1):sweepEdges(end) - 1;
sweepEdges = sweepEdges - sweepEdges(1) + 1;

% Use the same samples and remove the DC offsets for every setting.
for channel = ["r", "e", "u", "y"]
    samples = signals.(channel)(analysisRows);
    signals.(channel) = samples - mean(samples);
end

r = signals.r(:);

outputs = [signals.e(:), ...
           signals.u(:), ...
           signals.y(:)];

N = numel(r);

f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz
F = f;

% Compare the same two length rules on the cropped recording.
lengths = [round(N/2), round(N/8)];
windowNames = ["N/2, 50% overlap", "N/8, 50% overlap", "Complete chirps, no overlap"];
names = ["r to e", "r to u", "r to y"];
nWindows = numel(windowNames);

%% Preallocate arrays

H = complex(zeros(numel(f), 3, nWindows));
Coherence = zeros(size(H));

%% Question 1.3: Fixed-length windows on the cropped recording

for k = 1:numel(lengths)

    L = lengths(k);
    overlap = floor(L/2);
    window = rectwin(L);

    segments = 1 + floor((N-L)/(L-overlap));

    fprintf('L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
        L, overlap, segments, Fs/L);

    for j = 1:3

        H(:,j,k) = tfestimate( ...
            r, outputs(:,j), window, overlap, f, Fs);

        Coherence(:,j,k) = mscohere( ...
            r, outputs(:,j), window, overlap, f, Fs);

    end

end

%% Question 1.3: One rectangular window per complete chirp

% The chirps differ slightly in length. Evaluate each one on the same
% frequency grid, then average the spectra before forming the FRFs.
power = zeros(numel(f), 4);
crossWithR = complex(zeros(numel(f), 3));
for sweep = 1:numel(sweepLengths)
    rows = sweepEdges(sweep):sweepEdges(sweep + 1) - 1;
    L = sweepLengths(sweep);
    samples = [r(rows), outputs(rows,:)];

    % Rectangular window: every sample has weight one. Divide the
    % Fourier coefficients by sqrt(L) to normalize the window energy.
    spectrum = goertzel(samples, 1 + f * L / Fs, 1) / sqrt(L);
    power = power + abs(spectrum).^2;
    crossWithR = crossWithR + conj(spectrum(:,1)) .* spectrum(:,2:4);
end

% The common factor 1/number of sweeps cancels in both ratios.
H(:,:,end) = crossWithR ./ power(:,1);
Coherence(:,:,end) = abs(crossWithR).^2 ./ (power(:,1) .* power(:,2:4));

fprintf(['Complete chirps: %d from %.3f to %.3f s, no overlap, ' ...
         'L=%d-%d samples, Fs/L=%.3f-%.3f Hz\n'], ...
        numel(sweepLengths), sweepTimes(1), sweepTimes(end), ...
        min(sweepLengths), max(sweepLengths), Fs/max(sweepLengths), Fs/min(sweepLengths));

%% Question 1.4: Identify plant and controller for all three settings

P_est = reshape(H(:,3,:) ./ H(:,2,:), numel(F), nWindows);
C_est = reshape(H(:,2,:) ./ H(:,1,:), numel(F), nWindows);

%% Question 1.3: Plot closed-loop responses

figure('Name', 'Question 1.3 window comparison', ...
       'Color', 'w', ...
       'Position', [100 100 1200 750]);

tiledlayout(3, 3, 'TileSpacing', 'compact');

for row = 1:3

    for j = 1:3

        nexttile

        response = reshape(H(:,j,:), numel(f), nWindows);

        switch row

            case 1
                values = 20*log10(abs(response));
                label = 'Magnitude (dB)';

            case 2
                values = rad2deg(angle(response));
                label = 'Phase (deg)';

            case 3
                values = reshape(Coherence(:,j,:), numel(f), nWindows);
                label = 'Coherence';

        end

        semilogx(F, values, 'LineWidth', 1);

        set(gca, 'FontSize', 10)
        grid on

        xlim([f(1), f(end)])

        ylabel(label)

        if row == 1
            title(names(j))
        end

        if row == 3
            ylim([0, 1])
            xlabel('Frequency (Hz)')
        end

        if row == 1 && j == 1
            legend(windowNames, 'Location', 'best')
        end

    end

end

sgtitle('Closed-loop frequency responses');

%% Question 1.4: Plot estimated plant

figure('Name', 'Question 1.4 plant estimate', ...
       'Color', 'w', ...
       'Position', [100 100 1100 650]);

tiledlayout(2, 1, 'TileSpacing', 'compact');

% Plant magnitude
nexttile

semilogx(F, 20*log10(abs(P_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

ylabel('Magnitude (dB)')
title('Estimated plant P')

legend(windowNames, 'Location', 'best')

% Plant phase
nexttile

semilogx(F, rad2deg(angle(P_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

xlabel('Frequency (Hz)')
ylabel('Phase (deg)')

legend(windowNames, 'Location', 'best')

sgtitle('Plant identification');

%% Question 1.4: Plot estimated controller

figure('Name', 'Question 1.4 controller estimate', ...
       'Color', 'w', ...
       'Position', [100 100 1100 650]);

tiledlayout(2, 1, 'TileSpacing', 'compact');

% Controller magnitude
nexttile

semilogx(F, 20*log10(abs(C_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

ylabel('Magnitude (dB)')
title('Estimated controller C')

legend(windowNames, 'Location', 'best')

% Controller phase
nexttile

semilogx(F, rad2deg(angle(C_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

xlabel('Frequency (Hz)')
ylabel('Phase (deg)')

legend(windowNames, 'Location', 'best')

sgtitle('Controller identification');
