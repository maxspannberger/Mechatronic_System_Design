clear; close all; clc;

%% Plant and disturbances
S = load("MSD2026_Plant_tf.mat");
P = S.G;
D=load("MSD2026_Signals_for_DEB.mat");
proc_dist=D.d;      %process disturbance in Volt
sens_noise=D.n;     %sensor noise in micrometer
N=length(proc_dist);    %amount of samples
T_s = 30*10e-6;                     %sampling time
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
title("Periodogram Sensor Noise")
xlabel("Frequency (Hz)")
ylabel("Power/Frequency (dB/Hz)")

%% Total Power Spectral Density on output

%H_PD=feedback(P,C1);
%H_SN=feedback(1,L);

%PSD_total=(H_PD^2)*psdx1+(H_SN^2)*psdx2;

%% Calculate Cummulative Power Spectrum

%CPS=cumtrapz(freq, PSD_total);


%% Total PSD on output
f = freq1(:);  w = 2*pi*f;
H_PD = feedback(ss(P), ss(C1));      % d -> position
H_SN = feedback(ss(L), 1);           % n -> position (sign irrelevant)
PSD_PD = abs(squeeze(freqresp(H_PD, w))).^2 .* psdx1(:);
PSD_SN = abs(squeeze(freqresp(H_SN, w))).^2 .* psdx2(:);
PSD_total = PSD_PD + PSD_SN;
%% Cumulative power spectrum
CPS = cumtrapz(f, PSD_total);
figure; semilogx(f, CPS); grid on
xlabel("Frequency (Hz)"); ylabel("Cumulative power (\mum^2)")
%% RMS values
rms_d    = sqrt(trapz(f, psdx1(:)));  % disturbance [V]
rms_n    = sqrt(trapz(f, psdx2(:)));  % sensor noise [um]
rms_e_PD = sqrt(trapz(f, PSD_PD));    % error due to d [um]
rms_e_SN = sqrt(trapz(f, PSD_SN));    % error due to n [um]
rms_e    = sqrt(CPS(end));            % total error [um]