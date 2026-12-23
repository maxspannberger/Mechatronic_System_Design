%% Tune the Q2.2 PI + two-notch controller by differential evolution
% Run with MSD2026_Plant_tf.mat and Q2_2_Verify_Tuning.m in the same folder.
% Based on the two-notch Q2.2 Python search, with a hard second-mode limit.
% MATLAB's random stream can produce different winners from NumPy's.

plantFile = fullfile(fileparts(mfilename('fullpath')), 'MSD2026_Plant_tf.mat');
dePlant = load(plantFile, 'G');
[deGains, deResult, C_de] = runDifferentialEvolution(dePlant.G);

function [gains, result, C] = runDifferentialEvolution(P)
    lower = [0.1, 100, 2900, 0.03, 0.20, 13200, 0.01, 0.10];
    upper = [6.0, 8000, 3300, 0.18, 2.00, 13750, 0.09, 1.20];
    original = [2.20, 1000, 3040, 0.100, 1.300, 13471, 0.0800, 0.6500];
    published = [5.98, 134, 3115, 0.059, 1.790, 13475, 0.0172, 0.1280];
    seeds = [4, 7, 11];
    populationSize = 96;
    generations = 300;
    dimensions = numel(lower);
    span = upper - lower;
    rngState = rng;
    restoreRandomState = onCleanup(@() rng(rngState));

    modeLimit_dB = -6;
    modeEdges = [12000, 15000]/(2*pi);
    hz = unique([logspace(-1, log10(20000), 2100), 330:720, 2080:2230, ...
        330:0.5:999.5, modeEdges(1):0.5:modeEdges(2), modeEdges(2)]);
    s = 2i*pi*hz;
    plantResponse = reshape(freqresp(P, 2*pi*hz), 1, []);
    modeBand = hz >= modeEdges(1) & hz <= modeEdges(2);
    evaluate = @(population) screenPopulation(lower + population.*span, ...
        s, hz, plantResponse, modeBand, modeLimit_dB);

    gains = [];
    result = table();
    C = [];
    bestBandwidth = -Inf;
    for seed = seeds
        rng(seed, 'twister');
        population = rand(populationSize, dimensions);
        population(1, :) = (original - lower)./span;
        [violation, bandwidth, modePass] = evaluate(population);
        % Start with a population that already satisfies the hard limit.
        for attempt = 1:100
            if all(modePass)
                break
            end
            population(~modePass, :) = rand(nnz(~modePass), dimensions);
            [violation, bandwidth, modePass] = evaluate(population);
        end
        assert(all(modePass), 'Could not initialize a population within the second-mode limit.');
        fprintf('\nSeed %d\n', seed);
        rejectedForMode = 0;

        for generation = 1:generations
            % For each member, choose three distinct other members.
            draw = rand(populationSize);
            draw(1:populationSize+1:end) = Inf;
            [~, parents] = sort(draw, 2);
            mutant = population(parents(:, 1), :) + 0.7 ...
                *(population(parents(:, 2), :) - population(parents(:, 3), :));
            outside = mutant < 0 | mutant > 1;
            mutant(outside) = rand(nnz(outside), 1);

            mix = rand(size(population)) < 0.8;
            forced = sub2ind(size(mix), (1:populationSize)', ...
                randi(dimensions, populationSize, 1));
            mix(forced) = true;
            trial = population;
            trial(mix) = mutant(mix);
            [trialViolation, trialBandwidth, trialModePass] = evaluate(trial);

            % Reject any trial over the second-mode limit before ranking it.
            rejectedForMode = rejectedForMode + nnz(~trialModePass);
            keep = trialModePass & (trialViolation < violation ...
                | (trialViolation == violation & trialBandwidth > bandwidth));
            population(keep, :) = trial(keep, :);
            violation(keep) = trialViolation(keep);
            bandwidth(keep) = trialBandwidth(keep);
            if ismember(generation, [50, 100, 200, generations]) && any(violation == 0)
                fprintf('  Generation %3d screened at %.2f Hz.\n', generation, ...
                    max(bandwidth(violation == 0)));
            end
        end
        fprintf('  Rejected %d trials above the %.0f dB second-mode limit.\n', ...
            rejectedForMode, modeLimit_dB);

        qualified = find(violation == 0);
        [~, order] = sort(bandwidth(qualified), 'descend');
        candidates = lower + population(qualified(order), :).*span;
        candidates = unique(candidates, 'rows', 'stable');
        [seedGains, seedResult, seedController] = verifyFinalists(P, candidates);
        if isempty(seedGains)
            fprintf('  This seed produced no verified finalist.\n');
            continue
        end
        fprintf('  Best verified bandwidth for seed %d is %.2f Hz.\n', ...
            seed, seedResult.Bandwidth_Hz);
        if seedResult.Bandwidth_Hz > bestBandwidth
            gains = seedGains;
            result = addvars(seedResult, seed, 'Before', 1, 'NewVariableNames', 'Seed');
            C = seedController;
            bestBandwidth = seedResult.Bandwidth_Hz;
        end
    end

    fprintf('\nPublished Python tuning, verified separately\n');
    disp(Q2_2_Verify_Tuning(P, published));
    assert(~isempty(gains), 'None of the MATLAB searches produced a verified finalist.');
    fprintf('MATLAB winner [Kp, wi, wn1, zz1, zp1, wn2, zz2, zp2]\n');
    fprintf('[%.12g', gains(1));
    fprintf(', %.12g', gains(2:end));
    fprintf(']\n');
    disp(result);
end

function [gains, result, C] = verifyFinalists(P, candidates)
    gains = [];
    result = table();
    C = [];
    bestBandwidth = -Inf;
    for k = 1:size(candidates, 1)
        [verified, controller] = Q2_2_Verify_Tuning(P, candidates(k, :));
        if verified.Pass && verified.Bandwidth_Hz > bestBandwidth
            gains = candidates(k, :);
            result = verified;
            C = controller;
            bestBandwidth = verified.Bandwidth_Hz;
        end
        % Check the top eight; keep trying if none survives dense verification.
        if k >= 8 && ~isempty(gains)
            break
        end
    end
end

function [violation, bandwidth, modePass] = screenPopulation(x, s, hz, P, modeBand, modeLimit_dB)
    loop = P.*x(:, 1).*(1 + x(:, 2)./s);
    for k = [3, 6]
        q = s./x(:, k);
        loop = loop.*(q.^2 + 2*x(:, k+1).*q + 1) ...
            ./(q.^2 + 2*x(:, k+2).*q + 1);
    end
    n = size(loop, 1);
    gain = abs(loop);
    distance = abs(1 + loop);

    [row, left, ~, mix] = bracketCrossings(imag(loop), 0);
    realCross = real(loop(left)) + mix.*real(loop(left+n) - loop(left));
    negative = realCross < 0;
    phaseCrossGain = accumarray(row(negative), -realCross(negative), [n, 1], @max, 0);
    gm = -20*log10(max(phaseCrossGain, 1e-20));

    [row, left, ~, mix] = bracketCrossings(gain, 1);
    phase0 = rad2deg(angle(loop(left)));
    phase1 = rad2deg(angle(loop(left+n)));
    phase = phase0 + mix.*(mod(phase1 - phase0 + 180, 360) - 180);
    pm = accumarray(row, mod(phase, 360) - 180, [n, 1], @min, 180);
    count = accumarray(row, ones(size(row)), [n, 1]);

    tracking = gain./distance;
    [row, left, col, mix] = bracketCrossings(tracking, 10^(-3/20));
    falling = tracking(left+n) < tracking(left);
    spacing = hz(:);
    frequency = spacing(col) + mix.*(spacing(col+1) - spacing(col));
    bandwidth = accumarray(row(falling), frequency(falling), [n, 1], @min, Inf);
    bandwidth(~isfinite(bandwidth)) = 0;

    peakS = 1./min(distance, [], 2);
    modePass = max(gain(:, modeBand), [], 2) <= 10^(modeLimit_dB/20);
    violation = max(0, (6.05 - gm)/6) + max(0, (30.5 - pm)/30) ...
        + max(0, (peakS - 1.988)/0.5) + (count ~= 1) + (bandwidth == 0);
end

function [row, left, col, fraction] = bracketCrossings(y, level)
    above = y >= level;
    [row, col] = find(above(:, 1:end-1) ~= above(:, 2:end));
    left = sub2ind(size(y), row, col);
    right = left + size(y, 1);
    fraction = (level - y(left))./(y(right) - y(left));
end
