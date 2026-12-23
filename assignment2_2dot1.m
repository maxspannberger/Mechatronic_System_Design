%% Assignment 2, Q1.1: signals and prediction with C1
% Keep MSD2026_Signals_for_DEB.mat and MSD2026_Plant_tf.mat in the same folder.
clear; clc; close all

%% 1) Load the signals
load('MSD2026_Signals_for_DEB.mat');   % gives d (V) and n (um)
d  = d(:);   n = n(:);                 % make them columns
Ts = 30e-6;                            % sampling interval (s)
N  = length(d);                        % 10000 samples
t  = (0:N-1)'*Ts;                      % time (s)

%% 2) Amplitude spectrum with the FFT
% Every sine makes a whole number of periods in 0.3 s, so each one falls in
% one FFT bin and 2*|X|/N is its amplitude.
f  = (0:N/2)'/(N*Ts);                  % frequency (Hz), step 3.33 Hz
Xd = fft(d)/N;   Xd = Xd(1:N/2+1);
Xn = fft(n)/N;   Xn = Xn(1:N/2+1);
Ad = 2*abs(Xd);                        % amplitude of d (V)
An = 2*abs(Xn);                        % amplitude of n (um)

% Dominant components = lines larger than 1 % of the largest line
kd = find(Ad > 0.01*max(Ad));
kn = find(An > 0.01*max(An));
disp('Dominant lines of d (Hz, V):');   disp([f(kd) Ad(kd)])
disp('Dominant lines of n (Hz, um):');  disp([f(kn) An(kn)])

% Check: RMS from the time signal = RMS of the lines (A/sqrt(2) each)
fprintf('RMS d = %.3f V (time), %.3f V (lines)\n',  rms(d), sqrt(sum(Ad(kd).^2/2)));
fprintf('RMS n = %.3f um (time), %.3f um (lines)\n', rms(n), sqrt(sum(An(kn).^2/2)));

%% 3) Plant and C1 (final controller of Assignment 1, Q2.5)
load('MSD2026_Plant_tf.mat');          % gives G: u (V) -> y (um), with the delay
P  = G;
s  = tf('s');
Kp  = 4.203265433257237;   wi  = 105.17679648570019;
wn1 = 3122.050777695991;   zz1 = 0.080880977390018;   zp1 = 1.973974874220952;
wn2 = 13553.836929211788;  zz2 = 0.022247921579362;   zp2 = 0.108373535001032;
N1 = (s^2 + 2*zz1*wn1*s + wn1^2)/(s^2 + 2*zp1*wn1*s + wn1^2);
N2 = (s^2 + 2*zz2*wn2*s + wn2^2)/(s^2 + 2*zp2*wn2*s + wn2^2);
C1 = Kp*(1 + wi/s)*N1*N2;

%% 4) |PS| and |S| at the dominant frequencies (exact delay phase)
% y = PS*d + S*n,  with S = 1/(1+PC) and PS = P/(1+PC)
Pd  = squeeze(freqresp(P,    2*pi*f(kd)));
Ld  = squeeze(freqresp(P*C1, 2*pi*f(kd)));
PSd = Pd./(1 + Ld);                    % d -> y (um/V) at the d lines
Ln  = squeeze(freqresp(P*C1, 2*pi*f(kn)));
Sn  = 1./(1 + Ln);                     % n -> y at the n lines

%% 5) Prediction: amplitude in y = gain * amplitude of the line
Yd = abs(PSd).*Ad(kd);                 % um
Yn = abs(Sn).*An(kn);                  % um
disp('From d:  f (Hz), |PS| (um/V), amplitude in y (um), RMS in y (um)');
disp([f(kd) abs(PSd) Yd Yd/sqrt(2)])
disp('From n:  f (Hz), |S|, amplitude in y (um), RMS in y (um)');
disp([f(kn) abs(Sn) Yn Yn/sqrt(2)])

%% 6) The 20 Hz lines: do they add in power or in amplitude?
k20 = kd(1);                           % bin of 20 Hz (same bin in d and n)
fprintf('Phase of d and n at 20 Hz: %.1f and %.1f deg\n', ...
        angle(Xd(k20))*180/pi, angle(Xn(k20))*180/pi);
y20d = PSd(1)*2*Xd(k20);               % 20 Hz part of y from d (complex)
y20n = Sn(1)*2*Xn(k20);                % 20 Hz part of y from n (complex)
fprintf('20 Hz in y: %.2f um if added in phase, %.2f um if added in power\n', ...
        abs(y20d + y20n), sqrt(abs(y20d)^2 + abs(y20n)^2));
fprintf('|L(20 Hz)| = %.2f,  wi/(2*pi) = %.1f Hz\n', abs(Ld(1)), wi/(2*pi));

%% 7) Figure for the report
figure('Units', 'centimeters', 'Position', [2 2 18 9]);
subplot(2,2,1); plot(t*1e3, d); grid on
xlabel('Time (ms)'); ylabel('d (V)'); title('Process disturbance d')
subplot(2,2,2); plot(t*1e3, n); grid on
xlabel('Time (ms)'); ylabel('n (\mum)'); title('Sensor noise n')
subplot(2,2,3); loglog(f, Ad, f(kd), Ad(kd), 'ko'); grid on
xlabel('Frequency (Hz)'); ylabel('Amplitude of d (V)'); ylim([1e-3 30])
subplot(2,2,4); loglog(f, An, f(kn), An(kn), 'ko'); grid on
xlabel('Frequency (Hz)'); ylabel('Amplitude of n (\mum)'); ylim([1e-3 30])
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 10)
exportgraphics(gcf, 'q11_signals.pdf', 'ContentType', 'vector')
