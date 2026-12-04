clear; close all;

% Loading parameters

L = 1200;
L_physical = 1260;
ds = 1;
dx = 1;

% LC2 subsequent loading
P = 452;
W = P/(1 + 1.10 + 1.39*1.10);

P_train = [1.529 1.529 1 1 1.10 1.10]*W/2;

[VL,ML,x,SFDiL,BMDiL] = ...
    FindEnvelopes(L,ds,dx,P_train);

[VR,MR,~,SFDiR,BMDiR] = ...
    FindEnvelopes(L,ds,dx,fliplr(P_train));

V_env = max(VL,VR);
M_env = max(ML,MR);

SFDi = [SFDiL;SFDiR];
BMDi = [BMDiL;BMDiR]; 

% Design parameters/variables

t = 1.27;

bf = 110;
bw = 90;
H = 100;

tf = 2*t;
tw = t;

bg = 5;
tg = t;

b_glue = 2*(bg);

a = 160;

angle = 5;
drph = 200;

% Create the geometry

dist = min(x,L-x);

mhw = H - tf + max(0,(dist-drph)*tand(angle));

% Analyze

AnalyzeDesign(x,bf,bw,mhw,tf,tw,bg,tg,...
    a,b_glue,V_env,M_env,...
    SFDi,BMDi,P,"Experiment_1");

% Material calculations (assumes diaphragms are one-layer thick, diaphragms have no glue tabs, and does
% not account for our splice connection potentially overlapping. There is
% also no safety factor for potential waste of matboard

A_available = 813*1016;

[A_used,A_parts] = FindMaterialArea(...
    x,mhw,bf,bw,tf,tw,t,L_physical,0);

% Glue tabs
A_tabs = 2*bg*L_physical*tg/t;

% Equally spaced diaphragms, including both ends of the bridge

n_diaphragms = ceil(L/a)+1; % rounds up

diaphragm_x = linspace(0,L,n_diaphragms);


diaphragm_h = interp1(x,mhw,diaphragm_x)-tw;
diaphragm_w = bw-2*tw;

A_diaphragms = sum(diaphragm_h*diaphragm_w);

% Total estimated material consumption
A_total = A_used + A_tabs + A_diaphragms;
A_remaining = A_available-A_total;

fprintf('Material used: %.2f mm^2\n',A_total);
fprintf('Material remaining: %.2f mm^2\n',A_remaining);
fprintf('Material utilization: %.2f%%\n',...
    100*A_total/A_available);

if A_remaining < 0
    warning('Insufficient matboard!');
end

