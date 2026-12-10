clear; clc; close all

%% Plant (includes the 0.22 ms input delay)
S = load("MSD2026_Plant_tf.mat");
P = S.G;

%% Controller: PI + notch on the 490 Hz resonance (values from Controller_design_fixed.m)
s  = tf('s');
Kp = 0.68;  wi = 3900;                      % PI: Kp*(1 + wi/s), zero at 621 Hz
wn = 2990;  zz = 0.10;  zp = 0.66;          % notch at 476 Hz (rad/s, zeros damping, poles damping)
Cn = (s^2 + 2*zz*wn*s + wn^2) / (s^2 + 2*zp*wn*s + wn^2);
C  = Kp*(1 + wi/s)*Cn;

L = C*P;                                    % open loop
T = feedback(L, 1);                         % closed loop

%% Frequency response on a dense grid (exact, includes the delay phase)
w  = logspace(0, 6, 20000);                 % rad/s
f  = w/(2*pi);                              % Hz
Lw = squeeze(freqresp(L, w));
Sw = 1 ./ (1 + Lw);                         % sensitivity
Tw = Lw ./ (1 + Lw);                        % complementary sensitivity

%% Stability, bandwidth (crossover of L), gain and phase margins
mg = allmargin(L);
fc = mg.PMFrequency/(2*pi);
PM = mg.PhaseMargin;
GM_dB = 20*log10(min(mg.GainMargin));
fprintf('Closed loop stable: %d\n', mg.Stable);
fprintf('Bandwidth (crossover of L): %s Hz\n', num2str(fc(:).', '%.1f '));
fprintf('PM = %s deg, GM = %.2f dB\n', num2str(PM(:).', '%.1f '), GM_dB);

%% Modulus margin
[Smax, idx] = max(abs(Sw));
Ms_dB = 20*log10(Smax);                     % must be <= 6 dB
dM    = 1/Smax;                             % MM = min|1+L|, must be >= 0.5
fprintf('Peak |S| = %.2f dB at %.0f Hz, MM = min|1+L| = %.3f\n', Ms_dB, f(idx), dM);

%% Second mode at 2.14 kHz
L2k = 20*log10(abs(squeeze(freqresp(L, 2*pi*2144))));
fprintf('|L| at 2.14 kHz = %.2f dB\n', L2k);

%% Closed-loop -3 dB point (for information only)
i3 = find(abs(Tw) < 10^(-3/20), 1, 'first');
fprintf('|T| first drops below -3 dB at %.0f Hz\n', f(i3));

%% Requirement check
fprintf('One crossover: %d | GM >= 6 dB: %d | PM >= 30 deg: %d | Peak |S| <= 6 dB: %d | |L(2.14 kHz)| <= -6 dB: %d\n', ...
        numel(fc) == 1, GM_dB >= 6, min(PM) >= 30, Ms_dB <= 6, L2k <= -6);

%% Is the design at the limit? Same check with 5% more gain
mg5 = allmargin(1.05*L);
Ms5 = 20*log10(max(abs(1 ./ (1 + 1.05*Lw))));
fprintf('+5%% gain: GM = %.2f dB, PM = %.1f deg, Peak |S| = %.2f dB\n', ...
        20*log10(min(mg5.GainMargin)), min(mg5.PhaseMargin), Ms5);

%% Plots
opts = bodeoptions;
opts.FreqUnits = 'Hz';
opts.PhaseWrapping = 'off';
opts.Grid = 'on';

figure(1)
bodeplot(L, w, opts), title('Open loop L = C P')

figure(2), clf
plot(real(Lw),  imag(Lw), 'b',  'LineWidth', 1.2), hold on
plot(real(Lw), -imag(Lw), 'b--', 'LineWidth', 0.8)
th = linspace(0, 2*pi, 400);
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r--', 'LineWidth', 1.2)
plot(-1 + dM*cos(th), dM*sin(th), 'm:', 'LineWidth', 1.2)
plot(-1, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 1.5)
xlim([-2 2]), ylim([-2 2])
axis equal, grid on
xlabel('Real'), ylabel('Imaginary')
title('Nyquist plot with modulus-margin circles')
legend('\omega > 0', '\omega < 0', 'Required MM = 0.5', 'Achieved MM', 'Critical point -1', ...
       'Location', 'northeast')

figure(3)
semilogx(f, 20*log10(abs(Sw)), f, 20*log10(abs(Tw))), grid on
yline(6, 'r--'); yline(-3, 'k:');
legend('|S|', '|T|', '6 dB', '-3 dB', 'Location', 'best')
xlabel('Frequency (Hz)'), ylabel('Magnitude (dB)')

figure(4)
step(T, 0.02), grid on
stepinfo(T)

figure(5)
bodeplot(P, w, opts), title('Plant P')

%% Made-up loop: GM and PM pass, but the modulus margin fails
Lx = exp(-0.4*s)/s*(s^2/2.5^2 + s/(5*2.5) + 1)/(s^2/2.6^2 + s/(10*2.6) + 1);
wx = logspace(-2, 2, 4000);
mgx = allmargin(Lx);
Lxw = squeeze(freqresp(Lx, wx));
fprintf('Made-up loop: GM = %.2f dB, PM = %.1f deg, Peak |S| = %.2f dB\n', ...
        20*log10(min(mgx.GainMargin)), min(mgx.PhaseMargin), 20*log10(max(abs(1 ./ (1 + Lxw)))));

figure(6), clf
plot(real(Lxw), imag(Lxw), 'b', 'LineWidth', 1.2), hold on
plot(real(Lxw), -imag(Lxw), 'b--', 'LineWidth', 0.8)
plot(cos(th), sin(th), 'k:')
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r--', 'LineWidth', 1.2)
plot(-1, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 1.5)
xlim([-2 2]), ylim([-2 2])
axis equal, grid on
xlabel('Real'), ylabel('Imaginary')
title('Made-up loop: GM and PM pass, MM fails')
legend('\omega > 0', '\omega < 0', 'Unit circle', 'Required MM = 0.5', 'Critical point -1', ...
       'Location', 'northeast')
