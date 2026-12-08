clear
clc
signal = load("MSD2026_Signals_for_CLSysID.mat");   % struct with fields e, r, u, y

dt = 30e-6;                          % sample time [s]
N  = numel(signal.y);                % 507229 samples
signal.t = (0:N-1)' * dt;            % column vector, starts at t = 0
plot_limit=signal.t(end);                        %seconds

% quick check
figure(1);
subplot(2,1,1);
plot(signal.t, signal.y); xlabel('t [s]'); ylabel('y [V]');
xlim([0 plot_limit]);
subplot(2,1,2)
plot(signal.t, signal.r); xlabel('t [s]'); ylabel('r [V]');
xlim([0 plot_limit]);

figure(2);
subplot(2,1,1)
plot(signal.t, (signal.y-signal.r)); xlabel('t [s]'); ylabel('y-r');
xlim([0 plot_limit]);

subplot(2,1,2)
plot(signal.t, (signal.e)); xlabel('t [s]'); ylabel('e');
xlim([0 plot_limit]);

k = floor(plot_limit/dt) + 1;      % index of the last sample with t <= plot_limit
y_short=signal.y(1:k);             % get the dataset up until the plot limit  
r_short=signal.r(1:k);             % get the dataset up until the plot limit
t_short=signal.t(1:k);

y_s = smoothdata(y_short, 'movmean', 15);     % light smoothing against noise

% 1) first sine peak (around t = 0.4 s): search the first second
w1 = find(t_short <= 1);
[~, k] = max(y_s(w1));
i_first = w1(k);

% 2) highest peak of the last sweep: search from t = 5 s onward
w2 = find(t_short >= 5);
[~, k] = max(y_s(w2));
i_last = w2(k);

fprintf('First sine peak:  %.3f at t = %.4f s\n', y_s(i_first), t_short(i_first));
fprintf('Last sweep peak:  %.3f at t = %.4f s\n', y_s(i_last),  t_short(i_last));


% check visually
figure; plot(t_short, y_short); hold on;
plot(t_short([i_first i_last]), y_s([i_first i_last]), 'gs', 'MarkerSize', 10, 'LineWidth', 2);
xlabel('t [s]'); ylabel('y [V]');

resonance_ratio=y_s(i_last)/y_s(i_first);

min_voltage=r_short(1);
min_amp_voltage=min_voltage*5;
ratio_min_volt=min_amp_voltage/(-1)*100;
