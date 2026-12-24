clear; close all; clc;

%% Plant and disturbances
S = load("MSD2026_Plant_tf.mat");
P = S.G;
D=load("MSD2026_Signals_for_DEB.mat");
proc_dist=D.d;      %process disturbance in Volt
sens_noise=D.n;     %sensor noise in micrometer
N=length(proc_dist);    %amount of samples
T_s = 30e-6;                     %sampling time
fs = 1/T_s;                        %sampling frequency [1/s]
s=tf('s');


%% controller values
Kp  = 4.203265;
wi  = 105.1768;
wn1 = 3122.051;
zz1 = 0.080881;
zp1 = 1.973975;
wn2 = 13553.837;
zz2 = 0.022248;
zp2 = 0.108374;

Cn1 = (s^2 + 2*zz1*wn1*s + wn1^2) / (s^2 + 2*zp1*wn1*s + wn1^2);
Cn2 = (s^2 + 2*zz2*wn2*s + wn2^2) / (s^2 + 2*zp2*wn2*s + wn2^2);

C1  = Kp*(1 + wi/s)*Cn1*Cn2;
L = C1*P;

%% PSD for Process Disturbance
xdft1 = fft(proc_dist);
xdft1 = xdft1(1:N/2+1);
psdx1 = (1/(fs*N)) * abs(xdft1).^2;
psdx1(2:end-1) = 2*psdx1(2:end-1);
freq1 = 0:fs/N:fs/2;
spectral_density_dB_PD=pow2db(psdx1);
figure;
plot(freq1,spectral_density_dB_PD)
grid on
title("Power Spectral Density Process Disturbance")
xlabel("Frequency (Hz)")
ylabel("Power/Frequency (dB/Hz)")

%% PSD for sensor noise
xdft2 = fft(sens_noise);
xdft2 = xdft2(1:N/2+1);
psdx2 = (1/(fs*N)) * abs(xdft2).^2;
psdx2(2:end-1) = 2*psdx2(2:end-1);
freq2 = 0:fs/N:fs/2;
spectral_density_dB_SN=pow2db(psdx2);
figure;
plot(freq2,spectral_density_dB_SN)
grid on
title("Power Spectral Density Sensor Noise")
xlabel("Frequency (Hz)")
ylabel("Power/Frequency (dB/Hz)")

%% Total Power Spectral Density on output

%H_PD=feedback(P,C1);
%H_SN=feedback(1,L);

%PSD_total=(H_PD^2)*psdx1+(H_SN^2)*psdx2;

%% Calculate Cummulative Power Spectrum

%CPS=cumtrapz(freq, PSD_total);


%% Total PSD on output
f = freq1(2:end).';  w = 2*pi*f;          % skip 0 Hz
Pf = squeeze(freqresp(P, w));             % includes the delay
Cf = squeeze(freqresp(C1, w));
Sens = 1./(1 + Pf.*Cf);
PSD_PD = abs(Pf.*Sens).^2  .* reshape(psdx1(2:end), [], 1);
PSD_SN = abs(1 - Sens).^2  .* reshape(psdx2(2:end), [], 1);
PSD_PD = PSD_PD(:);  PSD_SN = PSD_SN(:);
PSD_total = PSD_PD + PSD_SN;
figure;
plot(f,PSD_total)
grid on
title("Total Output Power Spectral Density")
xlabel("Frequency (Hz)")
ylabel("Power/Frequency (dB/Hz)")
%% Cumulative power spectrum
CPS = cumtrapz(f, PSD_total);
figure; semilogx(f, CPS); grid on
title("Total Output Cummulative Power Spectrum")
xlabel("Frequency (Hz)"); ylabel("Cumulative power (\mum^2)")
%% RMS values
rms_d    = sqrt(mean(proc_dist(:).^2))
rms_n    = sqrt(mean(sens_noise(:).^2))
rms_e_PD = sqrt(trapz(f, PSD_PD))
rms_e_SN = sqrt(trapz(f, PSD_SN))
rms_e    = sqrt(CPS(end))

%% Cumulative power spectrum per disturbance
CPS_PD  = cumtrapz(f, PSD_PD);
CPS_SN  = cumtrapz(f, PSD_SN);
CPS_tot = cumtrapz(f, PSD_PD + PSD_SN);

curves = [CPS_tot, CPS_PD, CPS_SN];
colors = {'k', 'r', [0 0.6 0]};

figure; hold on
for k = 1:3
    plot(f, curves(:,k), 'Color', colors{k}, 'LineWidth', 1.2)
    text(f(end), curves(end,k), sprintf('%.2f \\mum', sqrt(curves(end,k))), ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom')
end
set(gca, 'XScale', 'log'); grid on; box on
xlim([f(1) f(end)])
ylim([0 1.15*CPS_tot(end)])
title("CPS Errors")
xlabel('Frequency [Hz]')
ylabel('Cumulative power of error [\mum^2]')
legend('total', 'process disturbance', 'sensor noise', 'Location', 'northwest')