% Run Frequency_response.m before running this check.
% Check the plant and controller estimates (P_est and C_est) from
% Frequency_response.m at the grid points nearest 5, 100, and 800 Hz.
% For each window length, recalculate the estimates from the recorded
% signals r, e, u, and y using direct Fourier sums, then compare them
% with the main script's tfestimate-based results.
% Print the gain difference (dB) and phase difference (deg) as
% check result minus main result. Values close to zero indicate
% agreement between the two implementations on the same recordings.

data = [signals.r(:), signals.e(:), signals.u(:), signals.y(:)];

for k = 1:numel(lengths)
    L = lengths(k);
    step = L - floor(L/2);
    starts = 1:step:(size(data, 1) - L + 1);
    t = (0:L-1)*Ts;

    fprintf('\nWindow length: %d samples\n', L);

    for targetHz = [5, 100, 800]
        [~, i] = min(abs(F - targetHz));
        kernel = exp(-1i*2*pi*F(i)*t);
        X = complex(zeros(numel(starts), 4));

        for segment = 1:numel(starts)
            rows = starts(segment) + (0:L-1);
            X(segment,:) = kernel * data(rows,:);
        end

        % Cross-spectra with r, in the order e, u, y.
        crossWithR = sum(conj(X(:,1)).*X(:,2:4), 1);

        P_check = crossWithR(3) / crossWithR(2);
        C_check = crossWithR(2) / crossWithR(1);

        checked = [P_check, C_check];
        original = [P_est(i,k), C_est(i,k)];
        gain = 20*log10(abs(checked));
        gainDifference = 20*log10(abs(checked ./ original));
        phaseDifference = rad2deg(angle(checked ./ original));

        fprintf('%.2f Hz\n', F(i));
        fprintf('  Plant:      %7.2f dB | difference: %+.3f dB, %+.3f deg\n', ...
            gain(1), gainDifference(1), phaseDifference(1));
        fprintf('  Controller: %7.2f dB | difference: %+.3f dB, %+.3f deg\n', ...
            gain(2), gainDifference(2), phaseDifference(2));
    end
end