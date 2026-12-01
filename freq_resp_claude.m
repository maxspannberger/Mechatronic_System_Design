clear
clc
scriptDir = fileparts(mfilename('fullpath'));
dataFile = fullfile(scriptDir, "MSD2026_Signals_for_CLSysID.mat");
signals = load(dataFile);
Ts = 30e-6;
Fs = 1/Ts;
fprintf('Nyquist frequency: %.2f kHz\n', Fs/2000);
r = signals.r(:);
outputs = [signals.e(:), signals.u(:), signals.y(:)];
N = numel(r);
f = logspace(0, 4, 1601).'; % 1 Hz to 10 kHz, below Nyquist
lengths = [round(N/2), round(N/8)];
names = ["r to e", "r to u", "r to y"];
H = complex(zeros(numel(f), 3, 2));
C = zeros(size(H));
for k = 1:2
    L = lengths(k);
    overlap = floor(L/2);
    window = rectwin(L);
    segments = 1 + floor((N-L)/(L-overlap));
    fprintf('L=%d, overlap=%d, segments=%d, Fs/L=%.3f Hz\n', ...
        L, overlap, segments, Fs/L);
    for j = 1:3
        [H(:,j,k), F] = tfestimate(r, outputs(:,j), window, overlap, f, Fs);
        C(:,j,k) = mscohere(r, outputs(:,j), window, overlap, f, Fs);
    end
end
targetHz = [10, 90, 10];  % E/R, U/R, Y/R
idx = zeros(1, 3);
for j = 1:3
    [~, idx(j)] = min(abs(F - targetHz(j)));
    for k = 1:2
        h = H(idx(j), j, k);
        fprintf('%s | L = %d | %.2f Hz | %.2f dB | %.2f deg | coherence %.3f\n', ...
            char(names(j)), lengths(k), F(idx(j)), ...
            20*log10(abs(h)), rad2deg(angle(h)), C(idx(j), j, k));
    end
end
figure('Name', 'Question 1.3 window comparison', 'Color', 'w', 'Position', [100 100 1200 750]);
tiledlayout(3, 3, 'TileSpacing', 'compact');
ax = gobjects(3, 3);                                   % NEW: keep the axes handles
for row = 1:3
    for j = 1:3
        ax(row, j) = nexttile;                         % NEW: was just "nexttile"
        response = reshape(H(:,j,:), [], 2);
        switch row
            case 1
                values = 20*log10(abs(response));
                label = 'Magnitude (dB)';
            case 2
                values = rad2deg(angle(response));
                label = 'Phase (deg)';
            case 3
                values = reshape(C(:,j,:), [], 2);
                label = 'Coherence';
        end
        semilogx(F, values, 'LineWidth', 1);
        if row == 1 || (row == 2 && j == 3)
            xline(F(idx(j)), ':k', sprintf('%.2f Hz', F(idx(j))), ...
                'HandleVisibility', 'off');
        end
        set(gca, 'FontSize', 10)
        grid on
        xlim([f(1), f(end)])
        ylabel(label)
        if row == 1
            title(names(j))
        elseif row == 3
            ylim([0, 1])
            xlabel('Frequency (Hz)')
        end
        if row == 1 && j == 1
            legend(compose("L = %d", lengths), 'Location', 'best')
        end
    end
end

%% ===================== Highlights for the report =====================
% Features are located on the L = N/8 estimate (14 averages -> low variance).
% The L = N/2 estimate (2 averages) is too noisy to pick maxima/minima from.
kRef   = 2;                                   % index of L = N/8 in 'lengths'
cohThr = 0.9;                                 % coherence threshold for "reliable"
co     = get(groot, 'defaultAxesColorOrder'); % same colours as the two curves
ftCol  = [1 0.85 0];                          % fill colour of feature markers
resCol = [0.45 0 0.6];                        % colour of the resonance line
magDB  = 20*log10(abs(H));                    % nf x 3 x 2
phDeg  = rad2deg(angle(H));
smDB   = movmean(magDB(:,:,kRef), 9);         % lightly smoothed, ONLY to locate features
band   = @(lo, hi) find(F >= lo & F <= hi);
K      = 1 + floor((N - lengths) ./ (lengths - floor(lengths/2)));  % averages per L
info   = repmat({strings(0, 1)}, 3, 3);       % text lines for the info box of each tile
for a = ax(:).'
    hold(a, 'on')
end

% ---- 1. Reliable (green) / unreliable (red) bands from the L = N/8 coherence
badBands = cell(1, 3);
for j = 1:3
    badBands{j} = lowCohBands(F, C(:,j,kRef), cohThr);
    for row = 1:3
        shadeBands(ax(row,j), badBands{j}, [1 0.6 0.6]);
    end
    shadeBands(ax(3,j), goodBands(badBands{j}, F(1), F(end)), [0.6 0.9 0.6]);
    yline(ax(3,j), cohThr, '--k', 'HandleVisibility', 'off');

    info{3,j}(end+1) = sprintf('averages K = %d | %d', K(1), K(2));
    info{3,j}(end+1) = sprintf('coh(N/8) < %.1f in:', cohThr);
    for q = 1:size(badBands{j}, 1)
        info{3,j}(end+1) = sprintf('  %s-%s Hz', hz(badBands{j}(q,1)), hz(badBands{j}(q,2)));
    end
    if isempty(badBands{j})
        info{3,j}(end+1) = "  none";
    end
end

% ---- 2. Plant resonance = deepest notch of r->u (CS ~ 1/P where |P| peaks)
b = band(300, 2000);
[~, q] = min(smDB(b, 2));
iRes = b(q);
for row = 1:3
    for j = 1:3
        if row == 1
            xline(ax(row,j), F(iRes), '-.', 'f_{res}', 'Color', resCol, ...
                'LineWidth', 1, 'HandleVisibility', 'off');
        else
            xline(ax(row,j), F(iRes), '-.', 'Color', resCol, ...
                'LineWidth', 1, 'HandleVisibility', 'off');
        end
    end
end

% ---- 3. Values at the target frequencies, both window lengths (point 1 in every tile)
tgtMag = {{'right', 'bottom'}, {'right', 'bottom'}, {'center', 'top'}};
tgtPh  = {{'left', 'top'},     {'left', 'bottom'},  {'center', 'top'}};
for j = 1:3
    i = idx(j);
    addTarget(ax(1,j), F(i), squeeze(magDB(i,j,:)), co, 1, tgtMag{j}{:});
    addTarget(ax(2,j), F(i), squeeze(phDeg(i,j,:)), co, 1, tgtPh{j}{:});
    info{1,j}(end+1) = "[N/2 | N/8]";
    info{1,j}(end+1) = sprintf('1: %s Hz: %.1f | %.1f dB', hz(F(i)), magDB(i,j,1), magDB(i,j,2));
    info{2,j}(end+1) = "[N/2 | N/8]";
    info{2,j}(end+1) = sprintf('1: %s Hz: %.1f | %.1f deg', hz(F(i)), phDeg(i,j,1), phDeg(i,j,2));
end

% ---- 4. r -> e  (sensitivity S)
a = ax(1,1);
b = band(2, 20);                               % low-f slope, fitted on L = N/2:
p = polyfit(log10(F(b)), magDB(b,1,1), 1);     % finer resolution and coherent there
yFit = polyval(p, log10(F(b))) - 6;            % drawn 6 dB below the curve
plot(a, F(b), yFit, '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
m = round(numel(b)/2);
numLabel(a, F(b(m)), yFit(m), 2, 'left', 'top');
info{1,1}(end+1) = sprintf('2: slope %+.0f dB/dec (2-20 Hz)', p(1));

b = band(10, 500);                             % |S| = 0 dB crossing
q = find(smDB(b(1:end-1),1) < 0 & smDB(b(2:end),1) >= 0, 1) + 1;
if ~isempty(q)
    i0 = b(q);
    addPoint(a, F(i0), 0, 3, ftCol, 'right', 'bottom');
    info{1,1}(end+1) = sprintf('3: |S| = 0 dB @ %s Hz', hz(F(i0)));
end

b = band(20, 500);                             % peak of |S|  ->  M_s
[~, q] = max(smDB(b,1));
iMs = b(q);
addPoint(a, F(iMs), magDB(iMs,1,kRef), 4, ftCol, 'center', 'bottom');
info{1,1}(end+1) = sprintf('4: M_s = %.1f dB (%.2f) @ %s Hz', ...
    magDB(iMs,1,kRef), 10^(magDB(iMs,1,kRef)/20), hz(F(iMs)));

% ---- 5. r -> u  (control sensitivity CS)
a = ax(1,2);
b = band(20, 500);                             % peak of |CS|
[~, q] = max(smDB(b,2));
iCS = b(q);
addPoint(a, F(iCS), magDB(iCS,2,kRef), 2, ftCol, 'left', 'bottom');
info{1,2}(end+1) = sprintf('2: max |CS| = %.1f dB @ %s Hz', magDB(iCS,2,kRef), hz(F(iCS)));

addPoint(a, F(iRes), magDB(iRes,2,kRef), 3, ftCol, 'right', 'middle');   % notch
info{1,2}(end+1) = sprintf('3: notch %.1f dB @ %s Hz (f_{res})', magDB(iRes,2,kRef), hz(F(iRes)));

% ---- 6. r -> y  (complementary sensitivity T)
a = ax(1,3);
b = band(20, 500);                             % peak of |T|  ->  M_t
[~, q] = max(smDB(b,3));
iMt = b(q);
addPoint(a, F(iMt), magDB(iMt,3,kRef), 2, ftCol, 'center', 'bottom');
info{1,3}(end+1) = sprintf('2: M_t = %.1f dB @ %s Hz', magDB(iMt,3,kRef), hz(F(iMt)));

i3 = find(F > F(iMt) & smDB(:,3) < -3, 1);     % -3 dB closed-loop bandwidth
if ~isempty(i3)
    yline(a, -3, ':k', 'HandleVisibility', 'off');
    addPoint(a, F(i3), -3, 3, ftCol, 'left', 'bottom');
    info{1,3}(end+1) = sprintf('3: -3 dB BW @ %s Hz', hz(F(i3)));
end

b = band(500, 1500);                           % resonance peak seen in T
[~, q] = max(smDB(b,3));
iR1 = b(q);
addPoint(a, F(iR1), magDB(iR1,3,kRef), 4, ftCol, 'right', 'bottom');
info{1,3}(end+1) = sprintf('4: res. peak %.1f dB @ %s Hz', magDB(iR1,3,kRef), hz(F(iR1)));

b = band(1500, 4000);                          % second mode
[~, q] = max(smDB(b,3));
iR2 = b(q);
addPoint(a, F(iR2), magDB(iR2,3,kRef), 5, ftCol, 'left', 'bottom');
info{1,3}(end+1) = sprintf('5: 2nd mode %.1f dB @ %s Hz', magDB(iR2,3,kRef), hz(F(iR2)));

ph3  = rad2deg(unwrap(angle(H(:,3,kRef))));    % -180 deg crossing of T
i180 = find(ph3 <= -180, 1);
if ~isempty(i180)
    addPoint(ax(2,3), F(i180), -180, 2, ftCol, 'right', 'bottom');
    info{2,3}(end+1) = sprintf('2: phase = -180 deg @ %s Hz', hz(F(i180)));
end

% ---- 7. Variance of the two estimates: ripple around a moving average, 20-400 Hz
bR = band(20, 400);
for j = 1:3
    rip = zeros(1, 2);
    for k = 1:2
        res = magDB(:,j,k) - movmean(magDB(:,j,k), 31);
        rip(k) = std(res(bR));
    end
    info{1,j}(end+1) = sprintf('ripple std: %.2f | %.2f dB', rip(1), rip(2));
end

% ---- 8. Info boxes + summary in the Command Window
ax(1,1).Legend.Location = 'northwest';        % the SE corner of r->e holds the info box
corners = {'SE', 'SW', 'SW';
           'SW', 'SW', 'SW';
           'SE', 'SW', 'SW'};
rowNames = ["magnitude", "phase", "coherence"];
fprintf('\n===== Highlighted points =====\n');
for j = 1:3
    for row = 1:3
        if ~isempty(info{row,j})
            infoBox(ax(row,j), info{row,j}, corners{row,j});
            for q = 1:numel(info{row,j})
                fprintf('%s | %s | %s\n', names(j), rowNames(row), info{row,j}(q));
            end
        end
    end
end

%% ===================== Local functions =====================
function bands = lowCohBands(F, coh, thr)
% Frequency bands [f_start f_end] where the smoothed coherence is below thr.
% Gaps narrower than 0.05 decade are merged; bands narrower than 0.02 decade dropped.
bad = movmean(coh(:), 15) < thr;
d = diff([false; bad; false]);
iStart = d == 1;
iEnd   = find(d == -1) - 1;
bands = [F(iStart), F(iEnd)];
q = 1;
while q < size(bands, 1)
    if log10(bands(q+1,1) / bands(q,2)) < 0.05
        bands(q,2) = bands(q+1,2);
        bands(q+1,:) = [];
    else
        q = q + 1;
    end
end
bands(log10(bands(:,2) ./ bands(:,1)) < 0.02, :) = [];
end

function good = goodBands(bad, fmin, fmax)
% Complement of the bad bands inside [fmin fmax].
edges = [fmin; reshape(bad.', [], 1); fmax];
good = reshape(edges, 2, []).';
good(good(:,2) <= good(:,1), :) = [];
end

function shadeBands(ax, bands, col)
% Light background patches behind the curves, without changing the y-limits.
yl = ylim(ax);
for q = 1:size(bands, 1)
    hp = patch(ax, bands(q,[1 2 2 1]), yl([1 1 2 2]), col, 'FaceAlpha', 0.3, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(hp, 'bottom');
end
ylim(ax, yl);
end

function addTarget(ax, x, yPair, co, nr, hAlign, vAlign)
% Square markers on both curves (blue = N/2, orange = N/8) + point number.
for k = 1:2
    plot(ax, x, yPair(k), 's', 'MarkerSize', 7, 'LineWidth', 1, ...
        'MarkerEdgeColor', 'k', 'MarkerFaceColor', co(k,:), 'HandleVisibility', 'off');
end
if strcmp(vAlign, 'bottom')
    numLabel(ax, x, max(yPair), nr, hAlign, vAlign);
else
    numLabel(ax, x, min(yPair), nr, hAlign, vAlign);
end
end

function addPoint(ax, x, y, nr, col, hAlign, vAlign)
% Circle marker on a feature + point number.
plot(ax, x, y, 'o', 'MarkerSize', 7, 'LineWidth', 1, ...
    'MarkerEdgeColor', 'k', 'MarkerFaceColor', col, 'HandleVisibility', 'off');
numLabel(ax, x, y, nr, hAlign, vAlign);
end

function numLabel(ax, x, y, nr, hAlign, vAlign)
% Point number next to a marker, shifted so it does not cover the marker
% (x is shifted in decades because the x-axis is logarithmic).
yl = ylim(ax);
switch hAlign
    case 'left',  x = x * 10^0.08;
    case 'right', x = x / 10^0.08;
end
switch vAlign
    case 'bottom', y = y + 0.04*diff(yl);
    case 'top',    y = y - 0.04*diff(yl);
end
text(ax, x, y, sprintf('%d', nr), 'FontSize', 9, 'FontWeight', 'bold', ...
    'HorizontalAlignment', hAlign, 'VerticalAlignment', vAlign, ...
    'BackgroundColor', 'w', 'Margin', 0.5);
end

function infoBox(ax, lines, corner)
% Text box in an empty corner of the tile, listing the numbered points.
switch corner
    case 'SW', pos = [0.02 0.03]; ha = 'left';  va = 'bottom';
    case 'SE', pos = [0.98 0.03]; ha = 'right'; va = 'bottom';
    case 'NW', pos = [0.02 0.97]; ha = 'left';  va = 'top';
    otherwise, pos = [0.98 0.97]; ha = 'right'; va = 'top';
end
text(ax, pos(1), pos(2), char(strjoin(lines, newline)), 'Units', 'normalized', ...
    'HorizontalAlignment', ha, 'VerticalAlignment', va, 'FontSize', 8, ...
    'BackgroundColor', 'w', 'EdgeColor', [0.6 0.6 0.6], 'Margin', 2);
end

function s = hz(x)
% Frequency as text: one decimal below 10 Hz, none above.
if x < 10
    s = sprintf('%.1f', x);
else
    s = sprintf('%.0f', x);
end
end