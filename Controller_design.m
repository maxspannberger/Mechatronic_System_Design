clear
clc

S = load("MSD2026_Plant_tf.mat");   % S is a struct
G = S.G;                            % extract the tf object

f = logspace(0, 4, 1601).';         % 1 Hz to 10 kHz
w = 2*pi*f;                         % convert to rad/s

h = bodeplot(G, w);
grid on

n=nyquistplot(G,w);
grid on

[gainmarg,phasemarg]=margin(G);

gainmargdB=20*log10(gainmarg);


