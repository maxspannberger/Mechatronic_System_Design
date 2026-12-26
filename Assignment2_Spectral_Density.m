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


%% PSD of the measured output y
f = reshape(freq1(2:end), [], 1);           % skip 0 Hz
w = 2*pi*f;
Pf = reshape(freqresp(P, w), [], 1);        % includes the delay
Cf = reshape(freqresp(C1, w), [], 1);
Sens = 1./(1 + Pf.*Cf);

PSD_PD = abs(Pf.*Sens).^2 .* reshape(psdx1(2:end), [], 1);   % d -> y
PSD_SN = abs(Sens).^2     .* reshape(psdx2(2:end), [], 1);   % n -> y

%% CPS and RMS contributions
CPS = cumtrapz(f, [PSD_PD + PSD_SN, PSD_PD, PSD_SN]);   % um^2
rms_vals = sqrt(CPS(end,:))                             % total, d, n [um]

figure; hold on
colors = {'k', 'r', [0 0.6 0]};
for k = 1:3
    plot(f, CPS(:,k), 'Color', colors{k}, 'LineWidth', 1.2)
    text(f(end), CPS(end,k), sprintf('%.2f \\mum', rms_vals(k)), ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom')
end
set(gca, 'XScale', 'log'); grid on; box on
xlim([f(1) f(end)]); ylim([0 1.15*CPS(end,1)])
xlabel('Frequency [Hz]'); ylabel('CPS of measured error [\mum^2]')
legend('total', 'process disturbance d', 'sensor noise n', ...
    'Location', 'northoutside', 'Orientation', 'horizontal')

%% Parseval check of the PSD scaling (each pair should match)
df = fs/N;
[sum(psdx1)*df, mean(proc_dist.^2)]
[sum(psdx2)*df, mean(sens_noise.^2)]