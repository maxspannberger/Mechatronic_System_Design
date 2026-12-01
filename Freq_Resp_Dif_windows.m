clear
clc

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);

Ts = 30e-6;
Fs = 1/Ts;
r = signals.r(:);
outputs = [signals.e(:), signals.u(:), signals.y(:)];
N = numel(r);
f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz, below Nyquist
% Keep the shorter segment length and overlap from the original comparison.
L = round(N/8);
overlap = floor(L/2);
windows = [rectwin(L), hann(L)];
windowNames = ["Rectangular", "Hann"];
segments = 1 + floor((N-L)/(L-overlap));
fprintf('Both windows: L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
    L, overlap, segments, Fs/L);
names = ["r to e", "r to u", "r to y"];
H = complex(zeros(numel(f), 3, 2));
C = zeros(size(H));

for k = 1:2
    window = windows(:,k);
    for j = 1:3
        [H(:,j,k), F] = tfestimate(r, outputs(:,j), window, overlap, f, Fs);
        C(:,j,k) = mscohere(r, outputs(:,j), window, overlap, f, Fs);
    end
end

figure('Name', 'Question 1.3: rectangular versus Hann', 'Color', 'w', 'Position', [100 100 1200 750]);
tiledlayout(3, 3, 'TileSpacing', 'compact');
for row = 1:3
    for j = 1:3
        nexttile
        response = reshape(H(:,j,:), [], 2);
        switch row
            case 1
                values = 20*log10(abs(response));
                label = 'Magnitude (dB)';
            case 2
                values = rad2deg(angle(response));
                label = 'Phase (deg)';
            case 3
                values = reshape(C(:,j,:), [], 2);
                label = 'Coherence';
        end
        semilogx(F, values, 'LineWidth', 1);
        set(gca, 'FontSize', 10)
        grid on
        if j == 3
            xlim([1 2000])
        else
            xlim([f(1), f(end)])
        end
        ylabel(label)
        if row == 1
            title(names(j))
        elseif row == 3
            ylim([0, 1])
            xlabel('Frequency (Hz)')
        end
        if row == 1 && j == 1
            legend(windowNames, 'Location', 'best')
        end
    end
end
