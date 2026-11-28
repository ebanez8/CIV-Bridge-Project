clear; close all;

% Assumption: Self-weight of bridge has been neglected.
% This was coded assuming the train goes from left to right. Handle right
% to left as well.
% Also keep in mind that MATLAB indexing starts at 1. Our bridge
% coordinates start at x=0.

% Initialization

L = 1200; % mm - support-to-support distance, this is an assumption and we may need to consider making it 1250-1270 mm like the real bridge???
l_train = 960; % mm
d_travel = L + l_train; % To simulate the train entering, moving along, and exiting (i.e. the
% entire motion), we must consider its total distance of travel as L
% + 960 mm = 2160 mm. 

ds = 1; % in mm, size of each discrete segment.
n = L / ds; % Discretizing bridge into ds mm segments. 
n_axles = 6; % Number of train axles.
P = 400; % Total train weight (N)
x = linspace(0, L, n+1); % x-axis

x_train = [52 228 392 568 732 908]; % locations of each train axle (loads) along the x-axis
P_train = ones(1, n_axles) * (P/n_axles); % value of load (N) at each axle

dx = 1; % in mm, represents the train displacement resolution.
n_train = (d_travel / dx) + 1; % 2161 for dx = 1 % Number of train locations; Using the formula: n_train = (d_travel / dx) + 1 to include the start and ending positions
SFDi = zeros(n_train, n+1); % (n_train) x (n+1) matrix that contains the shear force values for each train location at every discretized position.
BMDi = zeros(n_train, n+1); % (n_train) x (n+1) matrix that contains the internal bending moment values for each train location at every discretized position.

% Solve for SFD and BMD with the train at every discretized position

train_positions = linspace(0, d_travel, n_train);

for i = 1:n_train % Populating the matrix row-by-row
    start_loc = train_positions(i);

    P_loc = x_train - l_train + start_loc; % vector/array containing location of loads for each train location

    % Moment equation: sigmaM/left end = 0 => sigma(abs(load x lever arm)) =
    % Right support rxn * L. 

    % Filters the loads to only account for axles physically on the bridge 

    P_train_copy = P_train;  % creates a copy to keep original unmodified

    for j = 1:n_axles
        if P_loc(j) < 0 || P_loc(j) > L
            P_train_copy(j) = 0;
        end
    end

    M_train = P_train_copy .* P_loc;

    right_support_rxn = sum(M_train) / L;

    left_support_rxn = sum(P_train_copy) - right_support_rxn;

    w = zeros(1, n + 1);

    w(1) = left_support_rxn;
    w(end) = right_support_rxn; % w(end) = w(n+1)

    for k = 1:n_axles
        if P_loc(k) >= 0 && P_loc(k) <= L
            id = round((P_loc(k)/ds)) + 1;
            w(id) = w(id) - P_train_copy(k);
        end
    end

    v = cumsum(w);
    SFDi(i, :) = v;

    M = [0, cumsum(v(1:end - 1)) * ds]; % moment is 0 at x = 0 so we prepend a 0
    BMDi(i, :) = M;

end
V_env = max(abs(SFDi));
M_env = max(BMDi);
V_env(2:end) = max(V_env(2:end), V_env(1:end-1));




%[text] 
L = 1200; %length of the bridge
V_available = 839224.128; % Assume 20% left for random stuff can change later
t = 1.27;
b_flange = 100:10:200; %width of the flange
h_web = 100:20:180; %height of the web
b_web = 10:5:100;%width of the bottom flange
results = zeros(100000,24);
row = 0;

E = 4000;
mu = 0.2;
S_tens = 30;
S_comp = 6;
T_max = 4;
T_gmax = 2;
a = 400; % Diaphragm spacing

angles = deg2rad(5:10:45);
dist = min(x,L-x);
max_depth = min(180, dist*tan(pi/6));

tic;
best_Pf = 0;

for bf = b_flange %[output:group:3a906ee7]
    for hw = h_web
        for bw = b_web

            if bw > bf %we dont want the width of the bottom flange to be greater than the top flange
                continue;
            end

            Vf_layer = L*bf*t; %Volume of the flange with a singular sheet
            Vw_layer = L*(2*hw + bw)*t; %Volume of the web

            nf_max = min(floor((V_available -Vw_layer)/Vf_layer),5); % max number of flanges

            for nf = 1:nf_max;

                V_remaining = V_available - nf*Vf_layer;
                nw_max = min(floor(V_remaining/ Vw_layer),5);

                for nw = 1:nw_max %multiple layers for the web

                    tf =nf*t;
                    tw = nw*t;

                    V_used = nf*Vf_layer + nw*Vw_layer;

                    if 2*tw >= bw || tw >= hw
                        continue;
                    end

                    % Calculate buckling stresses
                    S_buck1 = (4*pi^2*E)/(12*(1-mu^2)) * (tf/(bw-2*tw))^2;

                    ewidth = (bf-bw)/2;

                    if ewidth > 0
                        S_buck2 = ((0.425*E*pi^2)/(12*(1-mu^2))) * (tf/ewidth)^2;
                    else
                        S_buck2 = Inf;
                    end

                    for angle = angles
                        for drph = 0:20:600;
                            mhw = hw + min(180, max(0, (dist-drph)*tan(angle)));

                            if any(mhw-hw > max_depth + 1e-9)
                                continue;
                            end
                            V_flange = L*bf*tf;

                            V_webs = 2*tw*trapz(x,mhw);

                            V_bottom = bw*tw*sum(sqrt(diff(x).^2 + diff(mhw).^2));

                            V_used = V_flange + V_webs + V_bottom;

                            if V_used > V_available
                                continue;
                            end
                            y_bar = (bf*tf.*(mhw+tf/2) + 2*tw.*(mhw-tw).*(mhw+tw)/2 + bw*tw*(tw/2)) ./ (bf*tf + 2*tw.*(mhw-tw) + bw*tw); % Calculate centroid
                            % Calculate I
                            I = (bw * tw^3)/12 + 2* (tw .* (mhw - tw).^3)/12 + (bf * tf^3)/12 + bw*tw .* (tw/2 - y_bar).^2 + 2 * (tw .* (mhw - tw)) .* (((mhw-tw)/2 +tw)-y_bar).^2 + bf*tf.*((mhw + tf/2)-y_bar).^2;

                            Qcent = bf .* max(0, mhw + tf - max(mhw, y_bar)) .* ((mhw + tf + max(mhw,y_bar))/2 - y_bar)+ 2 * tw .*max(0, mhw -max(tw, y_bar)) .* ((mhw + max(tw, y_bar))/2 - y_bar)+ bw .* max(0, tw - y_bar) .* ((tw + y_bar)/2 - y_bar);
                            Qglue = bf * tf .* (mhw + tf/2 - y_bar);
                            % Calculate Qcent and Qglue
                            ytop = mhw + tf - y_bar;
                            ybot = y_bar;

                            S_top = (M_env .* ytop) ./ I;
                            S_bot = (M_env .* ybot) ./ I;

                            b_cent = ones(size(y_bar))*2*tw;
                            b_cent(y_bar >= mhw) = bf;
                            b_cent(y_bar <= tw) = bw;

                            T_cent = (V_env .* Qcent) ./ (b_cent .* I);
                            T_glue = (V_env .* Qglue) ./ (10 .* I);%might have to fix this 12.54, taken from og

                            % Calculate buckling stresses
                            b_comp = max(0,mhw-y_bar);
                            S_buck3 = ((6*pi^2*E)/(12*(1-mu^2))) .* (tw./b_comp).^2;
                            S_web = (M_env .* b_comp) ./ I;

                            T_buck = ((5*pi^2*E)/(12*(1-mu^2))) .* ((tw./(mhw-tw)).^2 + (tw/a)^2);

                            % Calculate factors of safety
                            FOS_tens = S_tens/max(S_bot);
                            FOS_comp = S_comp/max(S_top);
                            FOS_shear = T_max/max(T_cent);
                            FOS_glue = T_gmax/max(T_glue);
                            FOS_buck1 = S_buck1/max(S_top);
                            FOS_buck2 = S_buck2/max(S_top);
                            FOS_buck3 = 1/max(S_web./S_buck3);
                            FOS_buckV = 1/max(T_cent./T_buck);

                            % Calculate failure load
                            [minFOS,mode] = min([FOS_tens,FOS_comp,FOS_shear,FOS_glue,FOS_buck1,FOS_buck2,FOS_buck3,FOS_buckV]);
                            Pf = minFOS * P;

                            % Store results
                            row = row + 1;

                            if row > size(results,1)
                                results(end+100000,24) = 0;
                            end

                            results(row,:) = [bf, bw, hw, tf, tw, rad2deg(angle), drph, max(mhw), V_used, max(S_top), max(S_bot), max(T_cent), max(T_glue), FOS_tens, FOS_comp, FOS_shear, FOS_glue, FOS_buck1, FOS_buck2, FOS_buck3, FOS_buckV, minFOS, Pf, mode];

                            if Pf > best_Pf
                                best_Pf = Pf;
                                fprintf('New best: %.2f N | bf = %g | bw = %g | hw = %g | tf = %.2f | tw = %.2f\n',Pf,bf,bw,hw,tf,tw); %[output:8fdafa43] %[output:68aa024d]
                            end
                        end
                    end
                end
            end
        end
    end
    fprintf('Completed bf = %g | Designs = %d | Elapsed time = %.2f minutes\n',bf,row,toc/60); %[output:1fe02079] %[output:96a66c9c]
end %[output:group:3a906ee7]

results = results(1:row,:);

T = array2table(results, 'VariableNames', {'bf','bw','hw','tf','tw','angle','drph','h_mid', 'V_used','S_top','S_bot','T_cent','T_glue','FOS_tens','FOS_comp','FOS_shear','FOS_glue','FOS_buck1','FOS_buck2','FOS_buck3','FOS_buckV','minFOS','Pf','ModeIndex'});

failure_modes = ["Flexural tension","Flexural compression","Matboard shear","Glue shear","Flange buckling","Overhang buckling","Web compression buckling","Web shear buckling"];

T.FailureMode = reshape(failure_modes(T.ModeIndex),[],1);

T = sortrows(T,'Pf','descend');

disp(head(T,10)); %[output:30998c14]
writetable(T, 'BridgeResults.csv');
save('BridgeResults.mat', 'T');

fprintf('Total runtime: %.2f minutes\n',toc/60); %[output:0f31ebff]
fprintf('Total valid designs: %d\n',row); %[output:19741b87]

if row > 0 %[output:group:168329c5]
    fprintf('Maximum failure load: %.2f N\n',T.Pf(1)); %[output:58b64f0d]
    disp(T(1,:)); %[output:0e0c5eb9]
end %[output:group:168329c5]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":7.4}
%---
%[output:8fdafa43]
%   data: {"dataType":"text","outputData":{"text":"New best: 144.24 N | bf = 100 | bw = 10 | hw = 100 | tf = 1.27 | tw = 1.27\nNew best: 258.67 N | bf = 100 | bw = 10 | hw = 100 | tf = 1.27 | tw = 1.27\nNew best: 362.80 N | bf = 100 | bw = 10 | hw = 100 | tf = 1.27 | tw = 1.27\nNew best: 899.06 N | bf = 100 | bw = 10 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 909.34 N | bf = 100 | bw = 10 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 923.27 N | bf = 100 | bw = 10 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 940.07 N | bf = 100 | bw = 15 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 940.83 N | bf = 100 | bw = 15 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 955.78 N | bf = 100 | bw = 20 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 956.58 N | bf = 100 | bw = 20 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 969.92 N | bf = 100 | bw = 25 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 970.74 N | bf = 100 | bw = 25 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 982.68 N | bf = 100 | bw = 30 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 983.51 N | bf = 100 | bw = 30 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 994.22 N | bf = 100 | bw = 35 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 995.06 N | bf = 100 | bw = 35 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1004.69 N | bf = 100 | bw = 40 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1005.54 N | bf = 100 | bw = 40 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1014.20 N | bf = 100 | bw = 45 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1015.07 N | bf = 100 | bw = 45 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1022.87 N | bf = 100 | bw = 50 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1023.74 N | bf = 100 | bw = 50 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1030.78 N | bf = 100 | bw = 55 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1031.66 N | bf = 100 | bw = 55 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1038.01 N | bf = 100 | bw = 60 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1038.90 N | bf = 100 | bw = 60 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1044.63 N | bf = 100 | bw = 65 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1045.53 N | bf = 100 | bw = 65 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1050.71 N | bf = 100 | bw = 70 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1051.62 N | bf = 100 | bw = 70 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1056.30 N | bf = 100 | bw = 75 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1057.21 N | bf = 100 | bw = 75 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1061.43 N | bf = 100 | bw = 80 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1062.35 N | bf = 100 | bw = 80 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1066.16 N | bf = 100 | bw = 85 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1067.08 N | bf = 100 | bw = 85 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1070.52 N | bf = 100 | bw = 90 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1071.45 N | bf = 100 | bw = 90 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1074.55 N | bf = 100 | bw = 95 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1075.47 N | bf = 100 | bw = 95 | hw = 100 | tf = 2.54 | tw = 1.27\nNew best: 1079.20 N | bf = 100 | bw = 100 | hw = 100 | tf = 2.54 | tw = 1.27\n","truncated":false}}
%---
%[output:1fe02079]
%   data: {"dataType":"text","outputData":{"text":"Completed bf = 100 | Designs = 14410 | Elapsed time = 0.02 minutes\n","truncated":false}}
%---
%[output:68aa024d]
%   data: {"dataType":"text","outputData":{"text":"New best: 1079.24 N | bf = 110 | bw = 100 | hw = 100 | tf = 2.54 | tw = 1.27\n","truncated":false}}
%---
%[output:96a66c9c]
%   data: {"dataType":"text","outputData":{"text":"Completed bf = 110 | Designs = 26922 | Elapsed time = 0.03 minutes\nCompleted bf = 120 | Designs = 37968 | Elapsed time = 0.04 minutes\nCompleted bf = 130 | Designs = 47624 | Elapsed time = 0.06 minutes\nCompleted bf = 140 | Designs = 56073 | Elapsed time = 0.07 minutes\nCompleted bf = 150 | Designs = 63479 | Elapsed time = 0.07 minutes\nCompleted bf = 160 | Designs = 70062 | Elapsed time = 0.08 minutes\nCompleted bf = 170 | Designs = 75912 | Elapsed time = 0.09 minutes\nCompleted bf = 180 | Designs = 81173 | Elapsed time = 0.09 minutes\nCompleted bf = 190 | Designs = 85922 | Elapsed time = 0.10 minutes\nCompleted bf = 200 | Designs = 90180 | Elapsed time = 0.10 minutes\n","truncated":false}}
%---
%[output:30998c14]
%   data: {"dataType":"text","outputData":{"text":"    <strong>bf<\/strong>     <strong>bw<\/strong>     <strong>hw<\/strong>      <strong>tf<\/strong>      <strong>tw<\/strong>     <strong>angle<\/strong>    <strong>drph<\/strong>    <strong>h_mid<\/strong>       <strong>V_used<\/strong>      <strong>S_top<\/strong>     <strong>S_bot<\/strong>     <strong>T_cent<\/strong>    <strong>T_glue<\/strong>     <strong>FOS_tens<\/strong>    <strong>FOS_comp<\/strong>    <strong>FOS_shear<\/strong>    <strong>FOS_glue<\/strong>    <strong>FOS_buck1<\/strong>    <strong>FOS_buck2<\/strong>    <strong>FOS_buck3<\/strong>    <strong>FOS_buckV<\/strong>    <strong>minFOS<\/strong>      <strong>Pf<\/strong>      <strong>ModeIndex<\/strong>        <strong>FailureMode<\/strong>     \n    <strong>___<\/strong>    <strong>___<\/strong>    <strong>___<\/strong>    <strong>____<\/strong>    <strong>____<\/strong>    <strong>_____<\/strong>    <strong>____<\/strong>    <strong>______<\/strong>    <strong>__________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_______<\/strong>    <strong>________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_________<\/strong>    <strong>____________________<\/strong>\n\n    110    100    100    2.54    1.27      5      160      138.5    8.3593e+05    1.7799    2.6686    1.1148    0.19385     11.242      3.3709      3.5879       10.317      5.2309       211.16        7.091       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      180     136.75    8.3209e+05    1.8087    2.7186    1.1148    0.19385     11.035      3.3174      3.5879       10.317      5.1478       207.81        7.196       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      200        135    8.2842e+05    1.8382    2.7701    1.1148    0.19385      10.83       3.264      3.5879       10.317       5.065       204.47       7.3042       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      220     133.25    8.2494e+05    1.8687    2.8232    1.1148    0.19385     10.626      3.2108      3.5879       10.317      4.9825       201.14       7.4159       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      240      131.5    8.2163e+05       1.9    2.8782    1.1148    0.19385     10.423      3.1579      3.5879       10.317      4.9003       197.82       7.5311       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      260     129.75     8.185e+05    1.9324    2.9349    1.1148    0.19385     10.222       3.105      3.5879       10.317      4.8183       194.51       7.6501       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      280        128    8.1555e+05    1.9657    2.9936    1.1148    0.19385     10.021      3.0524      3.5879       10.317      4.7366       191.21       7.7729       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      300     126.25    8.1277e+05    2.0001    3.0543    1.1148    0.19385     9.8221      2.9999      3.5879       10.317      4.6551       187.92       7.8999       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      320      124.5    8.1017e+05    2.0356    3.1172    1.1148    0.19385     9.6241      2.9475      3.5879       10.317      4.5739       184.64       8.0312       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n    110    100    100    2.54    1.27      5      340     122.75    8.0775e+05    2.0723    3.1823    1.1148    0.19385     9.4272      2.8953      3.5879       10.317      4.4929       181.37       8.1669       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n\n","truncated":false}}
%---
%[output:0f31ebff]
%   data: {"dataType":"text","outputData":{"text":"Total runtime: 0.14 minutes\n","truncated":false}}
%---
%[output:19741b87]
%   data: {"dataType":"text","outputData":{"text":"Total valid designs: 90180\n","truncated":false}}
%---
%[output:58b64f0d]
%   data: {"dataType":"text","outputData":{"text":"Maximum failure load: 1079.24 N\n","truncated":false}}
%---
%[output:0e0c5eb9]
%   data: {"dataType":"text","outputData":{"text":"    <strong>bf<\/strong>     <strong>bw<\/strong>     <strong>hw<\/strong>      <strong>tf<\/strong>      <strong>tw<\/strong>     <strong>angle<\/strong>    <strong>drph<\/strong>    <strong>h_mid<\/strong>      <strong>V_used<\/strong>      <strong>S_top<\/strong>     <strong>S_bot<\/strong>     <strong>T_cent<\/strong>    <strong>T_glue<\/strong>     <strong>FOS_tens<\/strong>    <strong>FOS_comp<\/strong>    <strong>FOS_shear<\/strong>    <strong>FOS_glue<\/strong>    <strong>FOS_buck1<\/strong>    <strong>FOS_buck2<\/strong>    <strong>FOS_buck3<\/strong>    <strong>FOS_buckV<\/strong>    <strong>minFOS<\/strong>      <strong>Pf<\/strong>      <strong>ModeIndex<\/strong>        <strong>FailureMode<\/strong>     \n    <strong>___<\/strong>    <strong>___<\/strong>    <strong>___<\/strong>    <strong>____<\/strong>    <strong>____<\/strong>    <strong>_____<\/strong>    <strong>____<\/strong>    <strong>_____<\/strong>    <strong>__________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_______<\/strong>    <strong>________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_________<\/strong>    <strong>____________________<\/strong>\n\n    110    100    100    2.54    1.27      5      160     138.5    8.3593e+05    1.7799    2.6686    1.1148    0.19385     11.242      3.3709      3.5879       10.317      5.2309       211.16        7.091       2.6981      2.6981    1079.2        8        \"Web shear buckling\"\n\n","truncated":false}}
%---
