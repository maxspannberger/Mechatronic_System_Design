clear; clc; close all

%% Design targets and search settings
% The Q2.2 limits apply to all three controller families.
% Set the two step targets to Inf to search for bandwidth alone.
spec = struct('MinGM', 6, 'MinPM', 30, 'MaxMs', 6, ...
    'MaxDrop', 0.005, ...         % 0.5% of the unit command, including early dips
    'MaxSettling', 4e-3, ...     % 2% settling time, in seconds
    'MaxL13500', Inf);           % Set to -6 to enforce the optional resonance target
options = struct('Population', 36, 'Generations', 38, ...
    'RefinementScales', [0.03, 0.012, 0.005, 0.002], 'Finalists', 36);
rng(2026, 'twister');

%% Supplied design plant, including the 0.22 ms delay
plantFile = fullfile(fileparts(mfilename('fullpath')), "MSD2026_Plant_tf.mat");
data = load(plantFile, 'G');
P = data.G;
assert(P.Ts == 0 && issiso(P) && isstable(P) && dcgain(P) > 0, ...
    'The search assumes the supplied stable continuous-time SISO plant with positive DC gain.');

% The search and final check use the plant's exact frequency-domain delay.
% The verification grid adds points around the first notch and higher modes.
searchGrid = makeGrid(P, unique([logspace(-1, 6, 3400), ...
    linspace(2500, 4600, 300), linspace(12000, 18500, 650)]));
wVerify = unique([logspace(-1, 6, 34000), linspace(2400, 4900, 2400), ...
    linspace(12000, 18500, 5000)]);
tSearch = (0:20e-6:0.04).';
tVerify = (0:2e-6:0.05).';

%% Controller families and initial settings
% The common variables are [Kp, Ki, wn1, zz1, zp1], with wi = Ki / Kp.
% Using Ki directly also lets the search explore nearly integral control.
lo = [0.015, 300, 2800, 0.025, 0.30];
hi = [4.5, 4000, 3400, 0.20, 2.40];
original = [1.4, 1400, 3075, 0.06, 0.55, 13471, 0.03, 0.15];
smooth = [1.23, 1.23*1515, 3080, 0.103, 1.14];

families(1) = struct('Name', "PI + one notch", 'Kind', "one", ...
    'Low', lo, 'High', hi, 'Seeds', [smooth; 0.029, 0.029*43300, 3064, 0.1135, 0.58; ...
        0.1028, 0.1028*12740, 3070, 0.1118, 0.543]);
families(2) = struct('Name', "PI + two notches", 'Kind', "two", ...
    'Low', [lo, 13100, 0.015, 0.10], 'High', [hi, 13850, 0.075, 0.40], ...
    'Seeds', [original; smooth, 13471, 0.03, 0.15; ...
        1.116, 1.116*1484, 3064, 0.0962, 0.957, 13471, 0.0424, 0.335; ...
        1.195, 1.195*1384, 3066, 0.0918, 0.965, 13471, 0.0204, 0.247]);
families(3) = struct('Name', "PI + one notch + roll-off", 'Kind', "rolloff", ...
    'Low', [lo, 1500], 'High', [hi, 24000], ...
    'Seeds', [smooth, 10000; 0.188, 0.188*6430, 3101, 0.0967, 0.619, 8630; ...
        0.364, 0.364*3700, 3072, 0.1077, 0.630, 10400]);

%% Run a separate differential-evolution search for each family
results = cell(numel(families), 1);
fprintf('Step targets are a maximum drop of %.2f%% and 2%% settling within %.2f ms.\n', ...
    100*spec.MaxDrop, 1e3*spec.MaxSettling);
for k = 1:numel(families)
    family = families(k);
    fprintf('\n%s\n', family.Name);
    finalists = searchFamily(family, options, spec, P, searchGrid, tSearch);
    for j = 1:size(finalists, 1)
        candidate = verifyCandidate(family, finalists(j,:), P, wVerify, tVerify, spec);
        if isempty(candidate)
            continue
        end
        candidateKey = [-candidate.Bandwidth, candidate.Settling, candidate.Drop];
        if isempty(results{k})
            results{k} = candidate;
        else
            current = results{k};
            if betterScore(candidateKey, [-current.Bandwidth, current.Settling, current.Drop])
                results{k} = candidate;
            end
        end
    end
    if isempty(results{k})
        fprintf('No candidate passed the final checks within these search bounds.\n');
    else
        printController(results{k}, family.Kind);
    end
end

verified = results(~cellfun('isempty', results));
if isempty(verified)
    warning('No verified design was found. Review the search bounds and targets above.');
    return
end
verified = vertcat(verified{:});
comparison = table(vertcat(verified.Name), [verified.Bandwidth].'/(2*pi), ...
    [verified.GM].', [verified.PM].', [verified.Ms].', [verified.L13500].', ...
    100*[verified.Drop].', 1e3*[verified.Rise].', [verified.Overshoot].', ...
    1e3*[verified.Settling].', ...
    'VariableNames', {'Architecture', 'Bandwidth_Hz', 'GM_dB', 'PM_deg', ...
    'PeakS_dB', 'PeakL13500_dB', 'MaxDrop_pct', 'Rise_ms', 'Overshoot_pct', 'Settle_ms'});
disp(comparison)

keys = [-[verified.Bandwidth].', [verified.Settling].', [verified.Drop].'];
[~, order] = sortrows(keys);
best = verified(order(1));
C = best.C;
L = best.L;
T = best.T;
Kp = best.X(1);
Ki = best.X(2);
wi = Ki/Kp;
fprintf('Selected %s with first-crossing bandwidth %.1f Hz.\n', ...
    best.Name, best.Bandwidth/(2*pi));
fprintf('Selected peak |T| = %.3f, peak |L| near 17.2 krad/s = %.2f dB.\n', ...
    best.PeakT, best.L17200);

%% Plots for the report
originalController = makeController(original, "two");
originalT = feedback(originalController*P, 1);
originalY = step(originalT, tVerify);
figure('Name', 'Step comparison');
plot(1e3*tVerify, originalY(:), 'Color', [0.45 0.45 0.45], 'LineStyle', '--', ...
    'DisplayName', 'Original two-notch settings');
hold on
for k = 1:numel(verified)
    plot(1e3*tVerify, verified(k).Y, 'LineWidth', 1.5, 'DisplayName', verified(k).Name);
end
yline(0.98, 'k:', 'HandleVisibility', 'off');
yline(1.02, 'k:', 'HandleVisibility', 'off');
grid on
xlabel('Time (ms)');
ylabel('Output');
title('Feedback-only unit step');
shownTime = max([12e-3, 1.25*[verified.Settling]]);
xlim([0, 1e3*min(shownTime, tVerify(end))]);
legend('Location', 'southeast');

figure('Name', 'Selected open loop');
bode(L, wVerify), grid on
title("Open loop for " + best.Name);

figure('Name', 'Selected Nyquist response');
Lw = reshape(freqresp(L, wVerify), 1, []);
plot(real(Lw), imag(Lw), 'b', real(Lw), -imag(Lw), 'b--');
hold on
theta = linspace(0, 2*pi, 400);
radius = 10^(-best.Ms/20);
plot(-1 + radius*cos(theta), radius*sin(theta), 'r--');
plot(-1, 0, 'r+', 'MarkerSize', 10);
axis equal
xlim([-2 2]);
ylim([-2 2]);
grid on
xlabel('Real');
ylabel('Imaginary');
title('Selected Nyquist response and modulus margin');
legend('Positive frequencies', 'Negative frequencies', ...
    'Minimum distance to -1', 'Critical point');

figure('Name', 'Selected sensitivity functions');
semilogx(wVerify, 20*log10(abs(1./(1+Lw))), ...
    wVerify, 20*log10(abs(Lw./(1+Lw))), 'LineWidth', 1.2);
hold on
yline(spec.MaxMs, 'r--');
yline(-3, 'k:');
xline(best.Bandwidth, 'k--');
grid on
xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');
legend('|S|', '|T|', 'Peak |S| limit', '-3 dB', 'First -3 dB crossing', 'Location', 'best');

figure('Name', 'Design plant');
bode(P, wVerify), grid on
title('Design plant with input delay');

%% Local search functions
function finalists = searchFamily(family, opt, spec, P, grid, t)
    dimensions = numel(family.Low);
    span = family.High - family.Low;
    pop = rand(opt.Population, dimensions);
    seedCount = size(family.Seeds, 1);
    pop(1:seedCount,:) = (family.Seeds-family.Low)./span;
    scores = zeros(opt.Population, 4);
    evaluate = @(p) searchScore(family.Low+p.*span, family.Kind, spec, P, grid, t);
    for i = 1:opt.Population
        scores(i,:) = evaluate(pop(i,:));
    end
    trialsPerRefinement = 2*dimensions + opt.Population;
    archiveSize = opt.Population*(opt.Generations+1) ...
        + trialsPerRefinement*numel(opt.RefinementScales);
    archive = zeros(archiveSize, dimensions);
    archiveScores = zeros(size(archive,1), size(scores,2));
    archive(1:opt.Population,:) = pop;
    archiveScores(1:opt.Population,:) = scores;
    row = opt.Population;
    for generation = 1:opt.Generations
        for i = 1:opt.Population
            pool = [1:i-1, i+1:opt.Population];
            parents = pool(randperm(numel(pool), 3));
            mutant = pop(parents(1),:) + 0.7*(pop(parents(2),:)-pop(parents(3),:));
            outside = mutant < 0 | mutant > 1;
            mutant(outside) = rand(1, nnz(outside));
            cross = rand(1, dimensions) < 0.8;
            cross(randi(dimensions)) = true;
            trial = pop(i,:);
            trial(cross) = mutant(cross);
            trialScore = evaluate(trial);
            row = row + 1;
            archive(row,:) = trial;
            archiveScores(row,:) = trialScore;
            if betterScore(trialScore, scores(i,:))
                pop(i,:) = trial;
                scores(i,:) = trialScore;
            end
        end
        if mod(generation, 10) == 0 || generation == opt.Generations
            feasible = scores(:,1) == 0 & scores(:,2) == 0;
            if any(feasible)
                fprintf('  Generation %2d reached a screened bandwidth of %.1f Hz.\n', ...
                    generation, max(-scores(feasible,3))/(2*pi));
            else
                fprintf('  No design met the search targets by generation %2d.\n', generation);
            end
        end
    end

    % Polish the best screened design at progressively smaller scales.
    % Coordinate and mixed perturbations can improve a design near a tight
    % step limit without relying on the global population to land nearby.
    [~, currentOrder] = sortrows(archiveScores(1:row,:));
    incumbent = archive(currentOrder(1),:);
    incumbentScore = archiveScores(currentOrder(1),:);
    for scale = opt.RefinementScales
        directions = [eye(dimensions); -eye(dimensions); randn(opt.Population, dimensions)];
        for i = 1:trialsPerRefinement
            trial = min(1, max(0, incumbent + scale*directions(i,:)));
            trialScore = evaluate(trial);
            row = row + 1;
            archive(row,:) = trial;
            archiveScores(row,:) = trialScore;
            if betterScore(trialScore, incumbentScore)
                incumbent = trial;
                incumbentScore = trialScore;
            end
        end
    end
    [~, order] = sortrows(archiveScores);
    ordered = unique(archive(order,:), 'rows', 'stable');
    shortlist = ordered(1:min(opt.Finalists, size(ordered,1)),:);
    finalists = unique([family.Seeds; family.Low+shortlist.*span], 'rows', 'stable');
end

function yes = betterScore(a, b)
    first = find(a ~= b, 1);
    yes = ~isempty(first) && a(first) < b(first);
end

function score = searchScore(x, kind, spec, P, grid, t)
    [num, den] = controllerFactors(x, kind);
    Lw = grid.Pw;
    for k = 1:numel(num)
        Lw = Lw .* polyval(num{k}, grid.S)./polyval(den{k}, grid.S);
    end
    mag = abs(Lw);
    tMag = abs(Lw./(1+Lw));
    bw = firstBandwidth(grid.W, tMag);
    if isnan(bw)
        score = [1, Inf, Inf, Inf];
        return
    end

    % With the stable plant and one integrator, the positive-frequency
    % argument of 1+L changes by +pi/2 for a stable closed loop.
    % This is a grid screen. Finalists use allmargin on the delayed model.
    arg = unwrap(angle(1+Lw));
    windingError = abs(arg(end)-arg(1)-pi/2);
    lagCross = crossingValues(imag(Lw), Lw);
    gm = min([Inf, -20*log10(abs(lagCross(real(lagCross) < 0)))]);
    gainCross = crossingValues(mag-1, Lw);
    pm = min([Inf, rad2deg(angle(-gainCross))]);
    ms = max(-20*log10(abs(1+Lw)));
    p2 = 20*log10(max(mag(grid.HighMode)));
    violation = max(0, (spec.MinGM-gm)/6) + max(0, (spec.MinPM-pm)/30) ...
        + max(0, (ms-spec.MaxMs)/6) + max(0, (p2-spec.MaxL13500)/6) ...
        + max(0, windingError-0.18);
    if violation > 0
        score = [1, violation, -bw, Inf];
        return
    end
    if isinf(spec.MaxDrop) && isinf(spec.MaxSettling)
        score = [0, 0, -bw, Inf];
        return
    end

    T = feedback(makeController(x, kind)*P, 1);
    stepValues = step(T, t);
    [drop, settling] = shapeMetrics(stepValues, t);
    score = [0, excess(drop, spec.MaxDrop)+excess(settling, spec.MaxSettling), -bw, settling];
end

function violation = excess(value, limit)
    if isinf(limit)
        violation = 0;
    else
        violation = max(0, (value-limit)/max(limit, eps));
    end
end

function grid = makeGrid(P, frequencies)
    frequencies = reshape(frequencies, 1, []);
    grid = struct('W', frequencies, 'S', 1i*frequencies, ...
        'Pw', reshape(freqresp(P, frequencies), 1, []), ...
        'HighMode', frequencies >= 12000 & frequencies <= 15000);
end

function crossings = crossingValues(y, values)
    at = find((y(1:end-1) <= 0 & y(2:end) > 0) | (y(1:end-1) >= 0 & y(2:end) < 0));
    fraction = -y(at)./(y(at+1)-y(at));
    crossings = values(at) + fraction.*(values(at+1)-values(at));
end

function [bandwidth, index] = firstBandwidth(w, mag)
    % Integral action gives T(0) = 1 for the supplied plant.
    threshold = 10^(-3/20);
    index = find(mag < threshold, 1, 'first');
    bandwidth = NaN;
    if ~isempty(index) && index > 1
        fraction = (threshold-mag(index-1))/(mag(index)-mag(index-1));
        bandwidth = w(index-1) + fraction*(w(index)-w(index-1));
    end
end

function [drop, settling] = shapeMetrics(y, t)
    y = y(:);
    drop = Inf;
    settling = Inf;
    if any(~isfinite(y))
        return
    end
    drop = max(cummax(y)-y);      % Largest decline from any earlier output value.
    errorMagnitude = abs(y-1);
    lastOut = find(errorMagnitude > 0.02, 1, 'last');
    if isempty(lastOut)
        settling = 0;
    elseif lastOut < numel(t)
        fraction = (errorMagnitude(lastOut)-0.02) / ...
            (errorMagnitude(lastOut)-errorMagnitude(lastOut+1));
        settling = t(lastOut) + fraction*(t(lastOut+1)-t(lastOut));
    end
end

function result = verifyCandidate(family, x, P, w, t, spec)
    result = [];
    C = makeController(x, family.Kind);
    L = C*P;
    margins = allmargin(L);
    gm = min([Inf; 20*log10(margins.GainMargin(:))], [], 'omitnan');
    pm = min([Inf; margins.PhaseMargin(:)], [], 'omitnan');
    if margins.Stable ~= 1 || gm < spec.MinGM || pm < spec.MinPM
        return
    end
    Lw = reshape(freqresp(L, w), 1, []);
    tMag = abs(Lw./(1+Lw));
    sPeak = refinePeak(w, abs(1./(1+Lw)), @(f) abs(1/(1+atFrequency(L,f))));
    ms = 20*log10(sPeak);
    band2 = w >= 12000 & w <= 15000;
    band3 = w >= 16000 & w <= 18500;
    lPeak = @(f) abs(atFrequency(L,f));
    p2 = 20*log10(refinePeak(w(band2), abs(Lw(band2)), lPeak));
    [bw, i] = firstBandwidth(w, tMag);
    if ms > spec.MaxMs || p2 > spec.MaxL13500 || isnan(bw)
        return
    end
    bw = fzero(@(f) trackingMagnitude(L,f)-10^(-3/20), [w(i-1), w(i)]);

    T = feedback(L, 1);
    y = step(T, t);
    y = y(:);
    [drop, settling] = shapeMetrics(y, t);
    if ~all(isfinite(y)) || drop > spec.MaxDrop || settling > spec.MaxSettling
        return
    end
    metrics = stepinfo(y, t, 1);
    result = struct('Name', family.Name, 'X', x, 'C', C, 'L', L, 'T', T, ...
        'GM', gm, 'PM', pm, 'Ms', ms, 'L13500', p2, ...
        'L17200', 20*log10(refinePeak(w(band3), abs(Lw(band3)), lPeak)), ...
        'PeakT', max(tMag), 'Bandwidth', bw, 'Drop', drop, 'Settling', settling, ...
        'Rise', metrics.RiseTime, 'Overshoot', metrics.Overshoot, 'Y', y);
end

function response = atFrequency(L, w)
    response = squeeze(freqresp(L, w));
end

function magnitude = trackingMagnitude(L, w)
    value = atFrequency(L, w);
    magnitude = abs(value/(1+value));
end

function peak = refinePeak(w, values, magnitude)
    [peak, i] = max(values);
    if i > 1 && i < numel(w)
        [~, negativePeak] = fminbnd(@(logw) -magnitude(exp(logw)), log(w(i-1)), log(w(i+1)));
        peak = max(peak, -negativePeak);
    end
end

function C = makeController(x, kind)
    [num, den] = controllerFactors(x, kind);
    C = tf(num{1}, den{1});
    for k = 2:numel(num)
        C = C*tf(num{k}, den{k});
    end
end

function [num, den] = controllerFactors(x, kind)
    [notchNum, notchDen] = notchFactors(x(3:5));
    num = {x(1:2), notchNum};
    den = {[1 0], notchDen};
    switch kind
        case "two"
            [num{3}, den{3}] = notchFactors(x(6:8));
        case "rolloff"
            num{3} = x(6);
            den{3} = [1 x(6)];  % wLP / (s + wLP), with DC gain 1.
    end
end

function [num, den] = notchFactors(x)
    wn = x(1);
    num = [1, 2*x(2)*wn, wn^2];
    den = [1, 2*x(3)*wn, wn^2];
end

function printController(result, kind)
    x = result.X;
    fprintf('  Verified BW %.1f Hz, drop %.3f%%, settle %.2f ms.\n', ...
        result.Bandwidth/(2*pi), 100*result.Drop, 1e3*result.Settling);
    fprintf('  Kp %.6g, Ki %.6g, wi %.6g rad/s.\n', x(1), x(2), x(2)/x(1));
    fprintf('  First notch: wn %.6g, zz %.6g, zp %.6g.\n', x(3:5));
    switch kind
        case "two"
            fprintf('  Second notch: wn %.6g, zz %.6g, zp %.6g.\n', x(6:8));
        case "rolloff"
            fprintf('  Roll-off pole: %.6g rad/s.\n', x(6));
    end
end
