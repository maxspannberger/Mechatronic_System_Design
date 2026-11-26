clear
clc

signal = load("MSD2026_Signals_for_CLSysID.mat");   % struct with fields e, r, u, y

Ts = 3e-4;
Fs = 1/Ts;
f1=logspace(0,3,1001);
f2=logspace(0,3,1001);
LW=round(length(signal.r)/2);
Window=rectwin(LW);

[H1,F1]=tfestimate(signal.r,signal.e,Window,[],f1,Fs);

figure(1);
subplot(3,1,1);semilogx(f1,20*log10(abs(H1)));grid on;
ylabel('G(dB)');
subplot(3,1,2);semilogx(f1,rad2deg(angle(H1)));grid on;
ylabel('\angleG(deg)');


[H2,F2]=tfestimate(signal.r,signal.u,Window,[],f2,Fs);

figure(2);
subplot(3,1,1);semilogx(f2,20*log10(abs(H2)));grid on;
ylabel('G(dB)');
subplot(3,1,2);semilogx(f2,rad2deg(angle(H2)));grid on;
ylabel('\angleG(deg)');

[H3,F3]=tfestimate(signal.r,signal.y,Window,[],f1,Fs);

figure(3);
subplot(3,1,1);semilogx(f1,20*log10(abs(H3)));grid on;
ylabel('G(dB)');
subplot(3,1,2);semilogx(f1,rad2deg(angle(H3)));grid on;
ylabel('\angleG(deg)');
