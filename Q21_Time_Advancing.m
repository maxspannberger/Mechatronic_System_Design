%% 1. ME46085 Assignment 2 | Q2.1 | Plant and experiment
% Requires Control System Toolbox and MSD2026_Plant_tf.mat beside this file.
% Run the complete script. Results remain in the workspace. No files written.
folder = fileparts(mfilename('fullpath'));
data = load(fullfile(folder,'MSD2026_Plant_tf.mat'),'G');
P = data.G;                       % V -> um, including the physical input delay
tau = P.InputDelay;
assert(P.Ts == 0 && abs(tau-0.22e-3)<1e-12,'Check the supplied plant.');
tauHat = tau;                     % Q2.3: change ONLY this to 0.18e-3
dt = 10e-6;
t = (0:dt:0.120).';
t0 = 5e-3;
Tr = 20e-3;
amplitude = 10;                   % um
limit = 30;                       % peak absolute feedforward voltage [V]

%% 2. Fixed C1 from Controller_design_FINAL.m, Q2.5 (row 3)
s = tf('s');
g = [4.203265433257237 105.17679648570019 ...
     3122.050777695991 0.080880977390018 1.973974874220952 ...
     13553.836929211788 0.022247921579362 0.108373535001032];
notch = @(wn,zz,zp) (s^2+2*zz*wn*s+wn^2)/(s^2+2*zp*wn*s+wn^2);
C1 = g(1)*(1+g(2)/s)*notch(g(3),g(4),g(5))*notch(g(6),g(7),g(8));

%% 3. Assignment 1 filtered inverse (Session 5, slides 29-30)
P0 = P;
P0.InputDelay = 0;                % only the inverse uses the delay-free copy
[z,p,k] = zpkdata(P0,'v');
n = numel(p)-numel(z)+1;
assert(n==4 && all(real(z)<0),'Check inverse order and stability.');
wp = 2*pi*200;
Q = zpk([], -wp*ones(n,1), wp^n);
F = zpk(p,[z; -wp*ones(n,1)],wp^n/k);  % Q/P0 in V/um
assert(isproper(F) && isstable(F),'Invalid feedforward.');

%% 4. Option B: preview only the feedforward reference (Session 8, slide 7)
% Our low-frequency approximation: -n*atan(w/wp) is about -w*n/wp.
Tq = n/wp;
Tadv = tauHat + Tq;
assert(tauHat>=0 && t0>=Tadv,'Increase the initial hold to allow preview.');
move = @(time) amplitude/2*(1-cos(pi*min(max((time-t0)/Tr,0),1)));
r = move(t);                      % unchanged desired position for feedback
labels = ["Feedback only"; "Original FF"; "Delay only"; "Delay + filter"];
ra = [zeros(size(t)), r, move(t+tauHat), move(t+Tadv)];
% Q2.2 uses columns [1 2 4]. Column 3 isolates physical delay compensation.
fprintf('Actual delay %.6f ms, estimated %.6f ms, total advance %.6f ms\n',...
        1e3*tau,1e3*tauHat,1e3*Tadv);

%% 5. Separate inputs r and ra. Keep the actual plant delay, no Pade.
% d=n_sensor=0 in this tracking experiment, so y=x.
plant = ss(P);  plant.InputName = 'v'; plant.OutputName = 'y';
ctrl = ss(C1);  ctrl.InputName = 'e'; ctrl.OutputName = 'u_fb';
ff = ss(F);     ff.InputName = 'ra';  ff.OutputName = 'f';
loop = connect(plant,ctrl,ff,sumblk('e = r - y'),sumblk('v = u_fb + f'),...
               {'r','ra'},{'y','f','u_fb'});
y = zeros(size(ra));
f = zeros(size(ra));
uFB = zeros(size(ra));
for j = 1:numel(labels)
    signals = lsim(loop,[r ra(:,j)],t);
    y(:,j) = signals(:,1);
    f(:,j) = signals(:,2);
    uFB(:,j) = signals(:,3);
end
e = r-y;
uTotal = uFB+f;

%% 6. Tracking and voltage checks over the full simulation
peak = @(a) max(abs(a),[],1).';
metrics = table(labels,peak(e),peak(f),peak(uFB),peak(uTotal),peak(f)<=limit,...
    'VariableNames',{'Case','PeakError_um','PeakFF_V','PeakFB_V',...
                     'PeakTotal_V','FFwithin30V'});
disp(metrics)
if any(peak(f)>limit)
    warning('Feedforward exceeds 30 V. The linear simulation has no clipping.');
end
% Independent signal-path checks: direct F and original single-input loop.
fCheck = lsim(F,ra(:,4),t);
originalFF = ff;
originalFF.InputName = 'r';
baseline = connect(plant,ctrl,originalFF,sumblk('e = r - y'),...
    sumblk('v = u_fb + f'),'r','y');
yCheck = lsim(baseline,r,t);
fprintf('Max discrepancies: direct FF %.3g V, original loop %.3g um\n',...
    max(abs(fCheck-f(:,4))),max(abs(yCheck-y(:,2))));

%% 7. Exact phase check at the Assignment 1 reference frequencies
freqHz = [25;50];
w = 2*pi*freqHz;
response = @(sys) reshape(freqresp(sys,w),[],1);
PF = response(P).*response(F);
PFcheck = exp(-1i*w*tau).*response(Q);
assert(max(abs(PF-PFcheck))<1e-6,'Check the inverse and delay.');
% Error amplitude relative to feedback only, not the peak time-domain ratio.
A = abs(1-PF.*exp(1i*w*[0 tauHat Tadv]));
ratios = table(freqHz,A(:,1),A(:,2),A(:,3),'VariableNames',...
    {'Frequency_Hz','OriginalFF','DelayOnly','DelayAndFilter'});
disp(ratios)

%% 7b. Where does the low-frequency approximation improve tracking?
% Diagnostic only. No frequency components are removed from the reference.
% Compare with the original FF and with feedback alone (A = 1).
sweepHz = (0:0.1:400).';
omega = 2*pi*sweepHz;
Qjw = (1 + 1i*omega/wp).^(-n);   % exact filter, no small-angle approximation
PFjw = exp(-1i*omega*tau).*Qjw;  % exact physical delay
advances = [0 tauHat Tadv];
Asweep = abs(1 - PFjw.*exp(1i*omega*advances));

% Check the closed-form sweep against the P and F models in Section 7.
[found,rows] = ismember(freqHz,sweepHz);
assert(all(found) && max(abs(Asweep(rows,:)-A),[],'all')<1e-6,...
    'Sweep and direct model values disagree at the check frequencies.');

figure('Name','Q2.1 | Frequency comparison','Color','w',...
       'Position',[90 100 980 530]);
h = plot(sweepHz,Asweep,'LineWidth',1.8);
h(2).LineStyle = '--';
h(3).LineWidth = 2.5;
hold on
yline(1,'k:');
xline([25 50],':',{'25 Hz','50 Hz'});
plot(freqHz,A(:,3),'o','Color',h(3).Color,'MarkerFaceColor','w');
% First upward crossings only. At DC all three FF cases have zero error.
gap = [Asweep(:,3)-1, Asweep(:,3)-Asweep(:,1)];
comparison = ["feedback only","original FF"];
crossHz = NaN(1,2);
for j = 1:2
    i0 = find(gap(1:end-1,j)<0 & gap(2:end,j)>=0,1);
    if ~isempty(i0)
        pair = i0:i0+1;
        crossHz(j) = interp1(gap(pair,j),sweepHz(pair),0);
        fprintf('First loss of improvement over %s: %.1f Hz\n',...
            comparison(j),crossHz(j));
        plot(crossHz(j),interp1(sweepHz,Asweep(:,3),crossHz(j)),...
            'kd','MarkerFaceColor','w','MarkerSize',8);
    end
end
grid on
xlabel('Reference frequency (Hz)');
ylabel('Tracking error ratio A(f)');
title('');
legend(h,labels(2:4),'Location','southeast');

%% 8. Inspect tracking and both voltage contributions
%% Export frequency-domain comparison for Overleaf

fig = gcf;
fig.Units = 'centimeters';
fig.Position = [2 2 16 7];

xlim([0 350]);

set(findall(fig,'-property','FontSize'),'FontSize',12);

exportgraphics(fig, ...
    fullfile(folder,'Q21_Frequency.pdf'), ...
    'ContentType','vector', ...
    'BackgroundColor','white');
ms = 1e3*t;
figure('Name','Q2.1 | Reference preview','Color','w',...
       'Position',[70 60 1000 800]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
ax = nexttile;
plot(ms,[r ra(:,4)],'LineWidth',1.6);
legend('r','r_a (delay + filter)','Location','southeast');
ylabel('Position (\mum)'); title('Reference preview');
ax(2) = nexttile;
plot(ms,e,'LineWidth',1.4);
legend(labels,'Location','best'); ylabel('r - y (\mum)'); title('Tracking error');
ax(3) = nexttile;
plot(ms,f,'LineWidth',1.4);
yline(limit,'k:'); yline(-limit,'k:');
ylabel('f (V)'); title('Feedforward voltage');
ax(4) = nexttile;
plot(ms,uFB,'LineWidth',1.4);
ylabel('u_{fb} (V)'); title('Feedback voltage');
for j = 1:numel(ax)
    grid(ax(j),'on'); xlim(ax(j),[0 40]); xlabel(ax(j),'Time (ms)');
end
set(findall(gcf,'-property','FontSize'),'FontSize',14);
