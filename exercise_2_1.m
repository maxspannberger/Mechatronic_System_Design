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

figure(1);
bodeplot(P0, 'r--', P, 'b', w, opts);
legend('without delay', 'with input delay');
title('Design plant P(s)');

p = pole(P0);
z = zero(P0);
p = sort(p(imag(p) >= 0));
z = sort(z(imag(z) >= 0));

fprintf('Poles:\n');
fprintf('%8.1f Hz   zeta = %.3f\n', [abs(p)/(2*pi), -real(p)./abs(p)]');
fprintf('Zeros:\n');
fprintf('%8.1f Hz   zeta = %.3f\n', [abs(z)/(2*pi), -real(z)./abs(z)]');