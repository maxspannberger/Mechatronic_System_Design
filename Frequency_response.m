clear
clc

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);

Ts = 30e-6;
Fs = 1/Ts;
fprintf('Nyquist frequency: %.2f kHz\n', Fs/2000);

r = signals.r(:);

outputs = [signals.e(:), ...
           signals.u(:), ...
           signals.y(:)];

N = numel(r);

f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz

lengths = [round(N/2), round(N/8), round(N/9)];
names = ["r to e", "r to u", "r to y"];

% Determine number of window sizes
nWindows = numel(lengths);

%% Preallocate arrays

H = complex(zeros(numel(f), 3, nWindows));
Coherence = zeros(size(H));

% Preallocate plant and controller estimates
P_est = complex(zeros(numel(f), nWindows));
C_est = complex(zeros(numel(f), nWindows));

%% Question 1.3: Estimate closed-loop frequency responses

for k = 1:nWindows

    L = lengths(k);
    overlap = floor(L/2);
    window = rectwin(L);

    segments = 1 + floor((N-L)/(L-overlap));

    fprintf('L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
        L, overlap, segments, Fs/L);

    for j = 1:3

        [H(:,j,k), F] = tfestimate( ...
            r, outputs(:,j), window, overlap, f, Fs);

        Coherence(:,j,k) = mscohere( ...
            r, outputs(:,j), window, overlap, f, Fs);

    end

    %% Question 1.4: Identify plant and controller

    % Plant: P = H_ry / H_ru
    P_est(:,k) = H(:,3,k) ./ H(:,2,k);

    % Controller: C = H_ru / H_re
    C_est(:,k) = H(:,2,k) ./ H(:,1,k);

end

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
            legend(compose("L = %d", lengths), ...
                   'Location', 'best')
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

legend(compose("L = %d", lengths), ...
       'Location', 'best')

% Plant phase
nexttile

semilogx(F, rad2deg(angle(P_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

xlabel('Frequency (Hz)')
ylabel('Phase (deg)')

legend(compose("L = %d", lengths), ...
       'Location', 'best')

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

legend(compose("L = %d", lengths), ...
       'Location', 'best')

% Controller phase
nexttile

semilogx(F, rad2deg(angle(C_est)), 'LineWidth', 1.2);

grid on
xlim([f(1), f(end)])

xlabel('Frequency (Hz)')
ylabel('Phase (deg)')

legend(compose("L = %d", lengths), ...
       'Location', 'best')

sgtitle('Controller identification');