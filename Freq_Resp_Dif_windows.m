clear
clc

scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);

Ts = 30e-6;
Fs = 1/Ts;
r = signals.r(:);
outputs = [signals.e(:), signals.u(:), signals.y(:)];

% Use the same nine complete chirps as Frequency_response.m.
analysisRows = 73614:495102;
r = r(analysisRows);
outputs = outputs(analysisRows,:);
r = r - mean(r);
outputs = outputs - mean(outputs,1);
N = numel(r);
f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz, below Nyquist

L = round(N/8);
windows = [rectwin(L), hann(L)];
windowNames = ["Rectangular", "Hann"];
names = ["r to e", "r to u", "r to y"];

for overlap = [floor(L/2), 0]
    overlapPercent = 100 * overlap / L;
    segments = 1 + floor((N-L)/(L-overlap));

    fprintf('\n%.0f%% overlap: L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
        overlapPercent, L, overlap, segments, Fs/L);

    H = complex(zeros(numel(f), 3, 2));
    C = zeros(size(H));

    for k = 1:2
        window = windows(:,k);
        for j = 1:3
            [H(:,j,k), F] = tfestimate(r, outputs(:,j), window, overlap, f, Fs);
            C(:,j,k) = mscohere(r, outputs(:,j), window, overlap, f, Fs);
        end
    end

    for targetHz = [100, 800]
        [~, idx] = min(abs(F - targetHz));
        gain = 20*log10(abs(reshape(H(idx,3,:), 1, [])));
        coherence = reshape(C(idx,3,:), 1, []);

        fprintf(['Y/R at %.1f Hz: rectangular %+.2f dB (coherence %.3f), ' ...
            'Hann %+.2f dB (coherence %.3f)\n'], ...
            F(idx), gain(1), coherence(1), gain(2), coherence(2));
    end

    figureName = sprintf('Question 1.3: rectangular versus Hann (%.0f%% overlap)', ...
        overlapPercent);
    figure('Name', figureName, 'Color', 'w', 'Position', [100 100 1200 750]);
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
            ylabel(label)

            if j == 3
                xlim([1 2000])
            else
                xlim([f(1) f(end)])
            end

            if row == 1
                title(names(j))
            elseif row == 3
                ylim([0 1])
                xlabel('Frequency (Hz)')
            end

            if row == 1 && j == 1
                legend(windowNames, 'Location', 'best')
            end
        end
    end
end