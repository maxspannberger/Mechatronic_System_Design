clear
clc
signal = load("MSD2026_Signals_for_CLSysID.mat");   % struct with fields e, r, u, y

dt = 30e-6;                          % sample time [s]
N  = numel(signal.y);                % 507229 samples
signal.t = (0:N-1)' * dt;            % column vector, starts at t = 0
plot_limit=6.5;                        %seconds

% quick check
figure(1);
subplot(2,1,1);
plot(signal.t, signal.y); xlabel('t [s]'); ylabel('y');
xlim([0 plot_limit]);
subplot(2,1,2)
plot(signal.t, signal.r); xlabel('t [s]'); ylabel('r');
xlim([0 plot_limit]);

figure(2);
subplot(2,1,1)
plot(signal.t, (signal.y-signal.r)); xlabel('t [s]'); ylabel('y-r');
xlim([0 plot_limit]);

subplot(2,1,2)
plot(signal.t, (signal.e)); xlabel('t [s]'); ylabel('e');
xlim([0 plot_limit]);
