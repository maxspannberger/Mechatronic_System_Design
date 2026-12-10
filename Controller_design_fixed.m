clear; clc; close all

%% Plant (includes the 0.22 ms input delay)
S = load("MSD2026_Plant_tf.mat");
P = S.G;
s = tf('s');

%% Requirements, plus small safety margins used inside the search
req.GM = 6;   req.PM = 30;   req.Ms = 6;       % dB, deg, dB (peak |S|)
req.L2k = -6;                                  % dB, |L| at the 2.14 kHz mode (gain-stabilised)
sm.GM  = 0.1; sm.PM  = 2;    sm.Ms  = 0.05;    % keeps the final design clear of the limits

%% Search settings.  Parameters: x = [Kp, wi, wn, zz, zp]
%  C(s) = Kp*(1 + wi/s) * (s^2 + 2*zz*wn*s + wn^2)/(s^2 + 2*zp*wn*s + wn^2)
lo = [0.1    100  2900  0.03  0.2];
hi = [3.0   8000  3300  0.15  1.0];
NP = 100;  nGen = 150;                         % population size, generations
F = 0.7;   CR = 0.8;                           % differential-evolution constants
nSeeds = 3;                                    % three seeds to show the result is repeatable

%% Frequency grid for the search
w  = logspace(0, 5.5, 14000);                  % rad/s
sj = 1j*w;
Pw = squeeze(freqresp(P, w));  Pw = Pw(:).';
i2k = find(w >= 2*pi*2144, 1);                 % index of the 2.14 kHz mode
Lof = @(x) x(1)*(1 + x(2)./sj) ...
         .* (sj.^2 + 2*x(4)*x(3)*sj + x(3)^2) ./ (sj.^2 + 2*x(5)*x(3)*sj + x(3)^2) .* Pw;
evalX = @(x) evalCandidate(Lof(x), w, i2k, req, sm);

%% Differential evolution: maximise the crossover frequency subject to the requirements
bestBW = -Inf;  xb = [];
for seed = 1:nSeeds
    rng(seed)
    pop = lo + (hi - lo).*rand(NP, 5);
    v = zeros(NP, 1);  bw = zeros(NP, 1);
    for i = 1:NP, [v(i), bw(i)] = evalX(pop(i,:)); end

    for g = 1:nGen
        for i = 1:NP
            others = setdiff(1:NP, i);
            p = others(randperm(NP-1, 3));
            m = pop(p(1),:) + F*(pop(p(2),:) - pop(p(3),:));        % mutation
            out = m < lo | m > hi;                                  % redraw out-of-bounds genes
            m(out) = lo(out) + (hi(out) - lo(out)).*rand(1, nnz(out));
            cross = rand(1, 5) < CR;  cross(randi(5)) = true;       % crossover
            u = pop(i,:);  u(cross) = m(cross);
            [vu, bu] = evalX(u);
            if isBetter(vu, bu, v(i), bw(i))                        % selection
                pop(i,:) = u;  v(i) = vu;  bw(i) = bu;
            end
        end
        if mod(g, 10) == 0 && any(v == 0)
            fprintf('Seed %d, generation %3d: best feasible crossover %.1f Hz\n', ...
                    seed, g, max(bw(v == 0))/(2*pi));
        end
    end

    feas = find(v == 0);
    if isempty(feas), warning('Seed %d: no feasible design found.', seed); continue, end
    [bw_s, k] = max(bw(feas));  x_s = pop(feas(k), :);
    fprintf('Seed %d result: crossover %.1f Hz, x = [%s]\n', seed, bw_s/(2*pi), num2str(x_s, '%.4g '));
    if bw_s > bestBW, bestBW = bw_s; xb = x_s; end
end
if isempty(xb), error('No design met the requirements. Relax the bounds or safety margins.'); end

Kp = xb(1);  wi = xb(2);  wn = xb(3);  zz = xb(4);  zp = xb(5);
fprintf('\nSelected: Kp = %.4f, wi = %.1f rad/s (PI zero at %.0f Hz), notch at %.1f Hz, zz = %.4f, zp = %.4f\n', ...
        Kp, wi, wi/(2*pi), wn/(2*pi), zz, zp);

%% Final controller
Cn = (s^2 + 2*zz*wn*s + wn^2) / (s^2 + 2*zp*wn*s + wn^2);
C  = Kp*(1 + wi/s) * Cn;
L  = C*P;
T  = feedback(L, 1);

%% Verification on a finer grid with MATLAB's own tools
wv = logspace(0, 6, 20000);
fv = wv/(2*pi);
Lw = squeeze(freqresp(L, wv));
Sw = 1 ./ (1 + Lw);   Tw = Lw ./ (1 + Lw);

mg    = allmargin(L);
fc    = mg.PMFrequency/(2*pi);
PM    = mg.PhaseMargin;
GM_dB = 20*log10(min(mg.GainMargin));
[Smax, idx] = max(abs(Sw));
Ms_dB = 20*log10(Smax);   dM = 1/Smax;
L2k   = 20*log10(abs(squeeze(freqresp(L, 2*pi*2144))));

fprintf('\nClosed loop stable: %d\n', mg.Stable);
fprintf('Crossover (bandwidth): %s Hz | PM: %s deg\n', num2str(fc(:).', '%.1f '), num2str(PM(:).', '%.1f '));
fprintf('GM = %.2f dB | peak |S| = %.2f dB at %.0f Hz | MM = %.3f | |L| at 2.14 kHz = %.2f dB\n', ...
        GM_dB, Ms_dB, fv(idx), dM, L2k);
fprintf('One crossover: %d | GM >= 6 dB: %d | PM >= 30 deg: %d | peak |S| <= 6 dB: %d | |L(2.14 kHz)| <= -6 dB: %d\n', ...
        numel(fc) == 1, GM_dB >= req.GM, min(PM) >= req.PM, Ms_dB <= req.Ms, L2k <= req.L2k);

mg5 = allmargin(1.05*L);
Ms5 = 20*log10(max(abs(1 ./ (1 + 1.05*Lw))));
fprintf('+5%% gain: GM = %.2f dB | PM = %.1f deg | peak |S| = %.2f dB\n', ...
        20*log10(min(mg5.GainMargin)), min(mg5.PhaseMargin), Ms5);

%% Plots
opts = bodeoptions;
opts.FreqUnits = 'Hz';
opts.PhaseWrapping = 'off';
opts.Grid = 'on';
figure(1), bodeplot(L, wv, opts), title('Open loop L = C P')

figure(2), clf
plot(real(Lw),  imag(Lw), 'b',  'LineWidth', 1.2), hold on
plot(real(Lw), -imag(Lw), 'b--', 'LineWidth', 0.8)
th = linspace(0, 2*pi, 400);
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r--', 'LineWidth', 1.2)
plot(-1 + dM*cos(th), dM*sin(th), 'm:', 'LineWidth', 1.2)
plot(-1, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 1.5)
xlim([-2 2]), ylim([-2 2]), axis equal, grid on
xlabel('Real'), ylabel('Imaginary'), title('Nyquist plot with modulus-margin circles')
legend('\omega > 0', '\omega < 0', 'Required MM = 0.5', 'Achieved MM', 'Critical point -1', 'Location', 'northeast')

figure(3)
semilogx(fv, 20*log10(abs(Sw)), fv, 20*log10(abs(Tw))), grid on
yline(req.Ms, 'r--');  yline(-3, 'k:');
legend('|S|', '|T|', '6 dB', '-3 dB', 'Location', 'best')
xlabel('Frequency (Hz)'), ylabel('Magnitude (dB)')

figure(4), step(T, 0.02), grid on
stepinfo(T)

%% ---------- local functions (keep at the end of the script file) ----------
function [v, bw] = evalCandidate(Lw, w, i2k, req, sm)
    % v = total (normalised) constraint violation; v = 0 means feasible
    % bw = crossover frequency of L (rad/s)
    r = evalLoop(Lw, w);
    if ~r.stable || r.nc == 0, v = 1e3; bw = 0; return, end
    L2k = 20*log10(abs(Lw(i2k)));
    v = max(0, req.GM + sm.GM - r.GM)/6 ...
      + max(0, req.PM + sm.PM - r.PM)/30 ...
      + max(0, r.Ms - (req.Ms - sm.Ms))/6 ...
      + max(0, L2k - req.L2k)/6 ...
      + (r.nc > 1);
    bw = r.wc;
end

function tf_ = isBetter(va, ba, vb, bb)
    % Feasible beats infeasible; among feasible, higher crossover wins;
    % among infeasible, smaller violation wins.
    if va == 0 && vb == 0,  tf_ = ba >= bb;
    elseif va == 0,         tf_ = true;
    elseif vb == 0,         tf_ = false;
    else,                   tf_ = va <= vb;
    end
end

function r = evalLoop(Lw, w)
    % Fast margin check from a frequency response (no allmargin inside the loop)
    mag = abs(Lw);
    ph  = unwrap(angle(Lw));
    r.Ms = 20*log10(max(abs(1 ./ (1 + Lw))));

    % Stability: open loop stable + one integrator, so arg(1+L) must change by +pi/2
    a = unwrap(angle(1 + Lw));
    r.stable = abs((a(end) - a(1)) - pi/2) < 0.6;

    % Gain crossovers (|L| = 1): number, phase margin and crossover frequency
    i = find((mag(1:end-1) - 1).*(mag(2:end) - 1) < 0);
    r.nc = numel(i);
    if isempty(i)
        r.PM = Inf;  r.wc = 0;
    else
        t   = (1 - mag(i)) ./ (mag(i+1) - mag(i));
        phi = ph(i) + t.*(ph(i+1) - ph(i));
        r.PM = min(mod(180 + rad2deg(phi) + 180, 360) - 180);
        wc  = w(i) + t.*(w(i+1) - w(i));
        r.wc = wc(end);
    end

    % Gain margin at every phase crossover (phase = -180 deg mod 360)
    k = (ph/pi + 1)/2;
    j = find(floor(k(1:end-1)) ~= floor(k(2:end)));
    if isempty(j)
        r.GM = Inf;
    else
        kf = floor(max(k(j), k(j+1)));
        t  = (kf - k(j)) ./ (k(j+1) - k(j));
        m  = mag(j) + t.*(mag(j+1) - mag(j));
        r.GM = min(-20*log10(m));
    end
end
