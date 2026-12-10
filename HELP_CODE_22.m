clear
clc
close all
load("MSD2026_Plant_tf.mat");
P = G;
P0 = P;
P0.InputDelay = 0;
f = logspace(0, 4, 2000);
w = 2*pi*f;
opts = bodeoptions;
opts.FreqUnits = 'Hz';
opts.PhaseWrapping = 'off';
opts.Grid = 'on';
s = tf('s');

%% Step 1: P controller
for kp = [1 0.5 0.175]
    report(sprintf('P, kp = %.3f', kp), kp*P, w);
    fprintf('   |L| at low f = %.3f, steady-state error = %.0f %%\n', kp*dcgain(P0), 100/(1 + kp*dcgain(P0)));
end

%% Step 2: integrator only
ki = 2*pi*50/dcgain(P0);
report(sprintf('I, ki = %.0f (fc = 50 Hz)', ki), ki/s*P, w);

ki_list = 400:1:800;
ki_I = 0;
for k = 1:numel(ki_list)
    if passes(ki_list(k)/s*P, w)
        ki_I = ki_list(k);
    end
end
report(sprintf('I, max ki = %d', ki_I), ki_I/s*P, w);
report('I, max ki +5%', 1.05*ki_I/s*P, w);

%% Step 3: notch at the first mode
w0 = 2*pi*490;
Q1 = 5;
Q2 = 1;
N = (s^2/w0^2 + s/(Q1*w0) + 1)/(s^2/w0^2 + s/(Q2*w0) + 1);
figure(2);
bodeplot(P, N*P, w, opts);
legend('P', 'N P');
title('Plant with and without the notch');

%% Step 4: raise the gain until a margin is reached
Q2_list = [1.7 1.4 1 0.8 0.6];
ki_list = 800:5:2500;
for q = 1:numel(Q2_list)
    N = (s^2/w0^2 + s/(Q1*w0) + 1)/(s^2/w0^2 + s/(Q2_list(q)*w0) + 1);
    ki_max = 0;
    for k = 1:numel(ki_list)
        if passes(ki_list(k)/s*N*P, w)
            ki_max = ki_list(k);
        end
    end
    report(sprintf('I + notch, Q2 = %.1f, ki = %d', Q2_list(q), ki_max), ki_max/s*N*P, w);
end

Q2 = 0.8;
ki = 1775;
N = (s^2/w0^2 + s/(Q1*w0) + 1)/(s^2/w0^2 + s/(Q2*w0) + 1);
C = ki/s*N;
L = C*P;
T = feedback(C*P, 1);
figure(6);
step(T, 0.03);
stepinfo(T)
report('Final design', L, w);
report('Final design +5% gain', 1.05*L, w);

figure(3);
bodeplot(L, w, opts);
title('Open loop L = C P');

%% Step 5: modulus margin and Nyquist plot
Lf = squeeze(freqresp(L, w));
[Smax, i] = max(abs(1./(1 + Lf)));
fprintf('MM = min|1+L| = %.3f at %.0f Hz, max|S| = %.2f dB\n', 1/Smax, f(i), 20*log10(Smax));

th = linspace(0, 2*pi, 400);
figure(4);
plot(real(Lf), imag(Lf), 'b', real(Lf), -imag(Lf), 'b--');
hold on;
plot(cos(th), sin(th), 'k:');
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r');
plot(-1, 0, 'r+', 'MarkerSize', 10);
axis equal;
xlim([-2.5 1]);
ylim([-1.5 1.5]);
grid on;
xlabel('Re L');
ylabel('Im L');
legend('L(j\omega)', 'L(-j\omega)', 'unit circle', 'MM = 0.5 circle');
title('Nyquist plot of L = C P');

Lx = exp(-0.4*s)/s*(s^2/2.5^2 + s/(5*2.5) + 1)/(s^2/2.6^2 + s/(10*2.6) + 1);
wx = logspace(-2, 2, 4000);
report('Made-up loop', Lx, wx);
Lxf = squeeze(freqresp(Lx, wx));
figure(5);
plot(real(Lxf), imag(Lxf), 'b', real(Lxf), -imag(Lxf), 'b--');
hold on;
plot(cos(th), sin(th), 'k:');
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r');
plot(-1, 0, 'r+', 'MarkerSize', 10);
axis equal;
xlim([-2.5 1]);
ylim([-1.5 1.5]);
grid on;
xlabel('Re L');
ylabel('Im L');
legend('L(j\omega)', 'L(-j\omega)', 'unit circle', 'MM = 0.5 circle');
title('Made-up loop: GM and PM pass, MM fails');

function [fc, PM, GM, Ms, st] = loopmargins(L, w)
m = allmargin(L);
fc = min(m.PMFrequency)/(2*pi);
PM = min(m.PhaseMargin);
GM = 20*log10(min(m.GainMargin));
if isempty(GM)
    GM = Inf;
end
Lf = squeeze(freqresp(L, w));
Ms = 20*log10(max(abs(1./(1 + Lf))));
st = m.Stable;
end

function ok = passes(L, w)
[fc, PM, GM, Ms, st] = loopmargins(L, w);
ok = ~isempty(fc) && st && PM >= 30 && GM >= 6 && Ms <= 6;
end

function report(name, L, w)
[fc, PM, GM, Ms, st] = loopmargins(L, w);
if isempty(fc)
    fprintf('%s: no crossover, |L| < 1 everywhere\n', name);
else
    fprintf('%s: fc = %.1f Hz, PM = %.1f deg, GM = %.2f dB, max|S| = %.2f dB, stable = %d\n', name, fc, PM, GM, Ms, st);
end
end