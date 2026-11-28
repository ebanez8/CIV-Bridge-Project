function [FOS_array,minFOS,mode,Pf,stress,capacity,stress_capacity] = FindFOS(bf,bw,mhw,tf,tw,a,b_glue,V_env,M_env,P,bg,tg)
% 8 failure modes and equations

% Accounting for the optional glue tab dimensions we added (we made it
% optional so we can see how big of an effect glue tabs have on our
% predicted loads, but we will use glue tabs in reality)

if nargin < 11
    bg = 0;
end

if nargin < 12
    tg = tw;
end

E = 4000; mu = 0.2;
S_tens = 30; S_comp = 6; T_max = 4; T_gmax = 2;
[y_bar,I,Qcent,Qglue,ytop,ybot,b_cent] = FindSectionProperties(bf,bw,mhw,tf,tw,bg,tg);

% Calculate buckling stresses

% Enclosed flanges (the presence of glue tabs is not included for a more
% conservative estimate of capacity)
S_buck1 = (4*pi^2*E)/(12*(1-mu^2)) .* (tf./(bw-2*tw)).^2;

% Overhangs (assuming top flange is wider than bottom flange)

ewidth = (bf-bw)/2; % overhang width

if ewidth > 0
    S_buck2 = ((0.425*E*pi^2)/(12*(1-mu^2))) .* (tf./ewidth).^2;
else
    S_buck2 = Inf; % if there is no overhang, we ensure this failure mode cannot govern
end

S_top = (M_env .* ytop) ./ I;
S_bot = (M_env .* ybot) ./ I;

T_cent = (V_env .* Qcent) ./ (b_cent .* I);
T_glue = (V_env .* Qglue) ./ (b_glue .* I); % might have to fix this 12.54, taken from og. 12.54 comes from 2(bg + tw)

% Webs in compression
b_comp = max(0,mhw-y_bar);
S_buck3 = ((6*pi^2*E)/(12*(1-mu^2))) .* (tw./b_comp).^2;
S_web = (M_env .* b_comp) ./ I;

T_buck = ((5*pi^2*E)/(12*(1-mu^2))) ...
    .* ((tw./(mhw-tw)).^2 + (tw./a).^2);

% Calculate factors of safety at every section
FOS_array = [S_tens./S_bot; S_comp./S_top; T_max./T_cent; T_gmax./T_glue; ...
    S_buck1./S_top; S_buck2./S_top; S_buck3./S_web; T_buck./T_cent];
% Calculate failure load
[minFOS,idx] = min(FOS_array(:));
[mode,~] = ind2sub(size(FOS_array),idx);

Pf = minFOS * P;
stress = [S_top; S_bot; T_cent; T_glue];

% Direct capacities avoiding Inf*0 at supports

capacity = [S_tens.*I./ybot; S_comp.*I./ytop; T_max.*b_cent.*I./Qcent; ...
    T_gmax.*b_glue.*I./Qglue; S_buck1.*I./ytop; S_buck2.*I./ytop; ...
    S_buck3.*I./b_comp; T_buck.*b_cent.*I./Qcent];

% Capacities: each row corresponds to one of the 8 failure modes

N = ones(size(M_env));

stress_capacity = [
    S_tens.*N;
    S_comp.*N;
    T_max.*N;
    T_gmax.*N;
    S_buck1.*N;
    S_buck2.*N;
    S_buck3.*N;
    T_buck.*N
    ];
end
