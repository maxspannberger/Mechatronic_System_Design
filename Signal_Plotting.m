clear
clc
close all
signal = load("MSD2026_Signals_for_CLSysID.mat");
dt = 30e-6;
N  = numel(signal.y);
signal.t = (0:N-1)' * dt;
plot_limit = 6.5;
t_chirp = 2.205;
T_chirp = 1.405;
t0 = t_chirp + 2*T_chirp;
y_s = smoothdata(signal.y, 'movmean', 15);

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

ws = find(signal.t >= 0.3 & signal.t < 2.2);
ts = signal.t(ws);
A = [ones(size(ts)), sin(2*pi*ts), cos(2*pi*ts)];
cr = A \ signal.r(ws);
cy = A \ signal.y(ws);
cu = A \ signal.u(ws);
ce = A \ signal.e(ws);
x_off = 10*cu(1);
x_amp = 10*hypot(cu(2), cu(3));

fprintf('1 Hz sine, r: offset %.3f V, amplitude %.3f V\n', cr(1), hypot(cr(2), cr(3)));
fprintf('1 Hz sine, y: offset %.3f V, amplitude %.3f V\n', cy(1), hypot(cy(2), cy(3)));
fprintf('1 Hz sine, u: offset %.3f V, amplitude %.3f V\n', cu(1), hypot(cu(2), cu(3)));
fprintf('1 Hz sine, e: amplitude %.3f V\n', hypot(ce(2), ce(3)));
fprintf('Stage position: %.1f um +- %.1f um\n', x_off, x_amp);
fprintf('5x reference asks for: %.1f um to %.1f um (allowed: -10 to 100 um)\n', x_off - 5*x_amp, x_off + 5*x_amp);
fprintf('Bandwidth y:      %.3f V at t = %.3f s\n', y_bw, t_bw);
fprintf('Bandwidth u:      %.3f V at t = %.3f s\n', u_bw, tu_bw);
fprintf('Resonance y:      %.3f V at t = %.3f s\n', y_res, t_res);
fprintf('Resonance u:      %.3f V at t = %.3f s\n', u_res, tu_res);
fprintf('Frequency at 5.73 s: %.0f Hz\n', 10^((5.73 - t0)/0.35));
fprintf('Frequency at 5.80 s: %.0f Hz\n', 10^((5.80 - t0)/0.35));
fprintf('Frequency at 6.00 to 6.05 s: %.0f to %.0f Hz\n', 10^((6.00 - t0)/0.35), 10^((6.05 - t0)/0.35));

figure(1);
plot(signal.t, signal.y); xlabel('t [s]'); ylabel('y [V]');
xlim([0 plot_limit]);
ylim([-1 2]);
hold on;
plot(t_bw, y_bw, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(t_res, y_res, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
text(t_bw, y_bw, sprintf('  %.2f s, %.2f V', t_bw, y_bw));
text(t_res, y_res, sprintf('  %.2f s, %.2f V', t_res, y_res));
xline(t_chirp + (0:3)*T_chirp, 'k:');
xline(5.8, 'k--');

figure(2);
plot(signal.t, signal.r); xlabel('t [s]'); ylabel('r [V]');
xlim([0 plot_limit]);
ylim([-1 2]);
hold on;
xline(t_chirp + (0:3)*T_chirp, 'k:');

figure(3);
plot(signal.t, signal.u); xlabel('t [s]'); ylabel('u [V]');
xlim([0 plot_limit]);
ylim([-2 2]);
hold on;
plot(tu_bw, u_bw, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
plot(tu_res, u_res, 'gs', 'MarkerSize', 10, 'LineWidth', 2);
text(tu_bw, u_bw, sprintf('  %.2f s, %.2f V', tu_bw, u_bw));
text(tu_res, u_res, sprintf('  %.2f s, %.2f V', tu_res, u_res));
xline(t_chirp + (0:3)*T_chirp, 'k:');

figure(4);
plot(signal.t, signal.e); xlabel('t [s]'); ylabel('e [V]');
xlim([0 plot_limit]);
ylim([-2 2]);
hold on;
xline(t_chirp + (0:3)*T_chirp, 'k:');

names = ["figure12a", "figure12b", "figure12c", "figure12d"];
for k = 1:4
    figure(k);
    set(gcf, 'Units', 'centimeters', 'Position', [2 2 16 7]);
    set(findall(gcf, '-property', 'FontSize'), 'FontSize', 12);
    exportgraphics(gcf, names(k) + ".png", 'Resolution', 300);
end