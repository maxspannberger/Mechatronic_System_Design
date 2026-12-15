clear; clc; close all
%% Plant (includes the 0.22 ms input delay)
S = load("MSD2026_Plant_tf.mat");
P = S.G;
%%P.InputDelay=0;
%% Controller: PI + notch on the 490 Hz resonance + notch on the 13.5k rad/s resonance
s  = tf('s');
Kp = 2.65; wi = 1000;                       % PI: Kp*(1 + wi/s)
wn = 3040; zz = 0.1; zp = 1.3;            % notch 1 (rad/s, zeros damping, poles damping)
Cn = (s^2 + 2*zz*wn*s + wn^2) / (s^2 + 2*zp*wn*s + wn^2);

wn2 = 13471; zz2 = 0.05; zp2 = 0.40;        % notch 2 on the second resonance
Cn2 = (s^2 + 2*zz2*wn2*s + wn2^2) / (s^2 + 2*zp2*wn2*s + wn2^2);

C  = Kp*(1 + wi/s); %*Cn*Cn2;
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
%% Resonance peaks of the open loop (margin below 0 dB)
band1 = w > 1.2e4 & w < 1.5e4;              % second peak (13.5k rad/s)
band2 = w > 1.6e4 & w < 1.85e4;             % third peak (17.2k rad/s)
pk1_dB = 20*log10(max(abs(Lw(band1))));
pk2_dB = 20*log10(max(abs(Lw(band2))));
fprintf('Peak |L| near 13.5k rad/s = %.1f dB (margin %.1f dB)\n', pk1_dB, -pk1_dB);
fprintf('Peak |L| near 17.2k rad/s = %.1f dB (margin %.1f dB)\n', pk2_dB, -pk2_dB);
%% Bandwidth (last frequency where L>0 [dB])
above = 20*log10(Lw) >= 0;
bw    = w(find(above, 1, 'last'));
fprintf('Bandwidth = %.0f rad/s (%.0f Hz)\n', bw, bw/(2*pi));
%% Requirement check 
fprintf('GM >= 6 dB: %d | PM >= 30 deg: %d | Peak |S| <= 6 dB: %d | Peak |L| at 13.5k <= -6 dB: %d\n', ...
        GM_dB >= 6, PM >= 30, Ms_dB <= 6, pk1_dB <= -6);
%% Sweep for optimal Kp
Kps = 2.0:0.05:3.0;
res = zeros(numel(Kps), 5);
for k = 1:numel(Kps)
    Lk  = Kps(k)*(1 + wi/s)*Cn*Cn2*P;
    Lkw = squeeze(freqresp(Lk, w));
    mk  = allmargin(Lk);
    fck = w(find(abs(Lkw) >= 1, 1, 'last'))/(2*pi);
    res(k,:) = [Kps(k), fck, min(abs(mk.PhaseMargin)), ...
                20*log10(min(mk.GainMargin)), 20*log10(max(abs(1./(1 + Lkw))))];
end
disp(array2table(res, 'VariableNames', {'Kp','fc_Hz','PM_deg','GM_dB','maxS_dB'}))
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
bode(P,w), grid on, title('Plant P')