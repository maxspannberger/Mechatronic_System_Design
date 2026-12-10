clear; clc; close all

%% Plant (includes the 0.22 ms input delay)
S = load("MSD2026_Plant_tf.mat");
P = S.G;

%% Controller: PI + notch on the 490 Hz resonance
s  = tf('s');
Kp = 1.4;  wi = 1000;                       % PI: Kp*(1 + wi/s)
wn = 3075; zz = 0.06; zp = 0.55;            % notch (rad/s, zeros damping, poles damping)
Cn = (s^2 + 2*zz*wn*s + wn^2) / (s^2 + 2*zp*wn*s + wn^2);
C  = Kp*(1 + wi/s)*Cn;

L = C*P;                                    % open loop
T = feedback(L, 1);                         % closed loop (used for step only)

%% Frequency response on a dense grid (exact, includes the delay phase)
w  = logspace(0, 6, 20000);                 % rad/s, dense: the resonances are sharp
Lw = squeeze(freqresp(L, w));
Sw = 1 ./ (1 + Lw);                         % sensitivity
Tw = Lw ./ (1 + Lw);                        % complementary sensitivity

%% Gain and phase margins
mg = allmargin(L);
GM_dB = 20*log10(min(mg.GainMargin));       % smallest gain margin over all phase crossings
PM    = min(abs(mg.PhaseMargin));           % smallest phase margin over all gain crossings
fprintf('GM = %.2f dB, PM = %.1f deg\n', GM_dB, PM);

%% Modulus margin (peak of |S|)
[Smax, idx] = max(abs(Sw));
Ms_dB = 20*log10(Smax);                     % must be <= 6 dB
w_Ms  = w(idx);
dM    = 1/Smax;                             % distance from Nyquist curve to -1 (>= 0.5)
fprintf('Peak |S| = %.2f dB at %.0f rad/s (%.0f Hz), dM = %.3f\n', ...
        Ms_dB, w_Ms, w_Ms/(2*pi), dM);

%% Bandwidth (last frequency where |T| >= -3 dB)
above = abs(Tw) >= 10^(-3/20);
bw    = w(find(above, 1, 'last'));
fprintf('Bandwidth = %.0f rad/s (%.0f Hz)\n', bw, bw/(2*pi));

%% Requirement check
fprintf('GM >= 6 dB: %d | PM >= 30 deg: %d | Peak |S| <= 6 dB: %d\n', ...
        GM_dB >= 6, PM >= 30, Ms_dB <= 6);

fprintf('GM >= 6 dB: %d | PM >= 30 deg: %d | Peak |S| <= 6 dB: %d\n', ...
        GM_dB, PM, Ms_dB);

%% Plots
figure(1)
bode(L, w), grid on, title('Open loop L = C P')

%% Nyquist plot (manual, zoomed around the critical point)
figure(2), clf
plot(real(Lw),  imag(Lw), 'b',  'LineWidth', 1.2), hold on     % w > 0
plot(real(Lw), -imag(Lw), 'b--', 'LineWidth', 0.8)             % w < 0 (mirror image)

th = linspace(0, 2*pi, 400);
plot(-1 + dM*cos(th), dM*sin(th), 'r--', 'LineWidth', 1.2)     % modulus-margin circle
plot(-1, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 1.5)          % critical point

xlim([-2 2]), ylim([-2 2])          % zoom: the integrator makes |L| huge at low w
axis equal, grid on
xlabel('Real'), ylabel('Imaginary')
title('Nyquist plot with modulus-margin circle')
legend('\omega > 0', '\omega < 0', 'Radius d_M around -1', 'Critical point -1', ...
       'Location', 'northeast')

figure(3)
semilogx(w, 20*log10(abs(Sw)), w, 20*log10(abs(Tw))), grid on
yline(6, 'r--'); yline(-3, 'k:');
legend('|S|', '|T|', '6 dB', '-3 dB', 'Location', 'best')
xlabel('Frequency (rad/s)'), ylabel('Magnitude (dB)')

figure(4)
step(T), grid on
stepinfo(T)

figure(5)
bode(P,w), grid on, title('Open loop L = P')
