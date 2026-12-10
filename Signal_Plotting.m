clear
clc
close all
signal = load("MSD2026_Signals_for_CLSysID.mat");

dt = 30e-6;
N  = numel(signal.y);
signal.t = (0:N-1)' * dt;
plot_limit=6.5;

y_s = smoothdata(signal.y, 'movmean', 15);

y1 = signal.y(1);
u1 = signal.u(1);

w1 = find(signal.t >= 5.6 & signal.t <= 5.8);
[y_bw, k] = max(y_s(w1));
t_bw = signal.t(w1(k));
[u_bw, k] = max(signal.u(w1));
tu_bw = signal.t(w1(k));

w2 = find(signal.t >= 6.0 & signal.t <= 6.05);
[y_res, k] = max(y_s(w2));
t_res = signal.t(w2(k));
[u_res, k] = max(signal.u(w2));
tu_res = signal.t(w2(k));

u1_5x = 5*u1;
y1_5x_um = 5*10*y1;

fprintf('Initial y:        %.3f V\n', y1);
fprintf('Initial u:        %.3f V\n', u1);
fprintf('Bandwidth y:      %.3f V at t = %.3f s\n', y_bw, t_bw);
fprintf('Bandwidth u:      %.3f V at t = %.3f s\n', u_bw, tu_bw);
fprintf('Resonance y:      %.3f V at t = %.3f s\n', y_res, t_res);
fprintf('Resonance u:      %.3f V at t = %.3f s\n', u_res, tu_res);
fprintf('5x initial u:     %.2f V\n', u1_5x);
fprintf('5x initial y:     %.1f um\n', y1_5x_um);

dt = 30e-6;                          % sample time [s]
N  = numel(signal.y);                % 507229 samples
signal.t = (0:N-1)' * dt;            % column vector, starts at t = 0
plot_limit=signal.t(end);                        %seconds


figure(1);
subplot(2,1,1)
plot(signal.t, signal.y); xlabel('t [s]'); ylabel('y [V]');
xlim([0 plot_limit]);
ylim([-1 2]);
hold on;
plot(0, y1, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(t_bw, y_bw, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(t_res, y_res, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
xline(5.8, 'k--');
subplot(2,1,2)
plot(signal.t, signal.r); xlabel('t [s]'); ylabel('r [V]');
xlim([0 plot_limit]);
ylim([-1 2]);

figure(2);
plot(signal.t, signal.u); xlabel('t [s]'); ylabel('u [V]');
xlim([0 plot_limit]);
ylim([-2 2]);
hold on;
plot(0, u1, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(tu_bw, u_bw, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(tu_res, u_res, 'gs', 'MarkerSize', 10, 'LineWidth', 2);

figure(3);
plot(signal.t, signal.e, signal.t, signal.r - signal.y, '--');
xlabel('t [s]'); ylabel('[V]'); legend('e', 'r - y');
xlim([0 plot_limit]);
ylim([-2 2]);