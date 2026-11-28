clear
clc

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);

Ts = 30e-6;
Fs = 1/Ts;
fprintf('Nyquist frequency: %.2f kHz\n', Fs/2000);
r = signals.r(:);
outputs = [signals.e(:), signals.u(:), signals.y(:)];
N = numel(r);
f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz, below Nyquist
lengths = [round(N/2), round(N/8)];
names = ["r to e", "r to u", "r to y"];
H = complex(zeros(numel(f), 3, 2));
C = zeros(size(H));

for k = 1:2
    L = lengths(k);
    overlap = floor(L/2);
    window = rectwin(L);
    segments = 1 + floor((N-L)/(L-overlap));
    fprintf('L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
        L, overlap, segments, Fs/L);
    for j = 1:3
        [H(:,j,k), F] = tfestimate(r, outputs(:,j), window, overlap, f, Fs);
        C(:,j,k) = mscohere(r, outputs(:,j), window, overlap, f, Fs);
    end
end

targetHz = [10, 90, 10];  % E/R, U/R, Y/R
idx = zeros(1, 3);

for j = 1:3
    [~, idx(j)] = min(abs(F - targetHz(j)));

    for k = 1:2
        h = H(idx(j), j, k);
        fprintf('%s | L = %d | %.2f Hz | %.2f dB | %.2f deg | coherence %.3f\n', ...
            char(names(j)), lengths(k), F(idx(j)), ...
            20*log10(abs(h)), rad2deg(angle(h)), C(idx(j), j, k));
    end
end

figure('Name', 'Question 1.3 window comparison', 'Color', 'w', 'Position', [100 100 1200 750]);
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
        if row == 1 || (row == 2 && j == 3)
            xline(F(idx(j)), ':k', sprintf('%.2f Hz', F(idx(j))), ...
                'HandleVisibility', 'off');
        end
        set(gca, 'FontSize', 10)
        grid on
        xlim([f(1), f(end)])
        ylabel(label)
        if row == 1
            title(names(j))
        elseif row == 3
            ylim([0, 1])
            xlabel('Frequency (Hz)')
        end
        if row == 1 && j == 1
            legend(compose("L = %d", lengths), 'Location', 'best')
        end
    end
end

