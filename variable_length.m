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
h_web = 60:5:200; %height of the web
b_web = 75:5:120;%width of the bottom flange
results = zeros(100000,24);
row = 0;

E = 4000;
mu = 0.2;
S_tens = 30;
S_comp = 6;
T_max = 4;
T_gmax = 2;
a = 400; % Diaphragm spacing

angles = deg2rad(5:1:45);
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
                        for drph = 50:1:600;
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
%   data: {"layout":"onright","rightPanelPercent":19.8}
%---
%[output:8fdafa43]
%   data: {"dataType":"text","outputData":{"text":"New best: 405.62 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 444.21 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 480.20 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 516.46 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 553.03 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 589.96 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 627.31 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 665.12 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 703.42 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 742.27 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 781.71 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 789.79 N | bf = 100 | bw = 75 | hw = 60 | tf = 1.27 | tw = 1.27\nNew best: 875.23 N | bf = 100 | bw = 75 | hw = 60 | tf = 2.54 | tw = 1.27\nNew best: 877.26 N | bf = 100 | bw = 75 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 879.32 N | bf = 100 | bw = 80 | hw = 60 | tf = 2.54 | tw = 1.27\nNew best: 881.95 N | bf = 100 | bw = 80 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 883.02 N | bf = 100 | bw = 85 | hw = 60 | tf = 2.54 | tw = 1.27\nNew best: 886.25 N | bf = 100 | bw = 85 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 886.37 N | bf = 100 | bw = 90 | hw = 60 | tf = 2.54 | tw = 1.27\nNew best: 890.18 N | bf = 100 | bw = 90 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 893.80 N | bf = 100 | bw = 95 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 897.14 N | bf = 100 | bw = 100 | hw = 60 | tf = 3.81 | tw = 1.27\nNew best: 942.88 N | bf = 100 | bw = 75 | hw = 65 | tf = 2.54 | tw = 1.27\nNew best: 944.34 N | bf = 100 | bw = 75 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 947.35 N | bf = 100 | bw = 80 | hw = 65 | tf = 2.54 | tw = 1.27\nNew best: 949.47 N | bf = 100 | bw = 80 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 951.40 N | bf = 100 | bw = 85 | hw = 65 | tf = 2.54 | tw = 1.27\nNew best: 954.17 N | bf = 100 | bw = 85 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 955.09 N | bf = 100 | bw = 90 | hw = 65 | tf = 2.54 | tw = 1.27\nNew best: 958.49 N | bf = 100 | bw = 90 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 962.47 N | bf = 100 | bw = 95 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 966.14 N | bf = 100 | bw = 100 | hw = 65 | tf = 3.81 | tw = 1.27\nNew best: 1010.11 N | bf = 100 | bw = 75 | hw = 70 | tf = 2.54 | tw = 1.27\nNew best: 1011.10 N | bf = 100 | bw = 75 | hw = 70 | tf = 3.81 | tw = 1.27\nNew best: 1014.94 N | bf = 100 | bw = 80 | hw = 70 | tf = 2.54 | tw = 1.27\nNew best: 1016.64 N | bf = 100 | bw = 80 | hw = 70 | tf = 3.81 | tw = 1.27\nNew best: 1019.35 N | bf = 100 | bw = 85 | hw = 70 | tf = 2.54 | tw = 1.27\nNew best: 1021.73 N | bf = 100 | bw = 85 | hw = 70 | tf = 3.81 | tw = 1.27\nNew best: 1023.35 N | bf = 100 | bw = 90 | hw = 70 | tf = 2.54 | tw = 1.27\nNew best: 1026.43 N | bf = 100 | bw = 90 | hw = 70 | tf = 3.81 | tw = 1.27\nNew best: 1027.01 N | bf = 100 | bw = 95 | hw = 70 | tf = 2.54 | tw = 1.27\nNew best: 1030.76 N | bf = 100 | bw = 95 | hw = 70 | tf = 3.81 | tw = 1.27\nNew best: 1076.94 N | bf = 100 | bw = 75 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1077.54 N | bf = 100 | bw = 75 | hw = 75 | tf = 3.81 | tw = 1.27\nNew best: 1082.14 N | bf = 100 | bw = 80 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1083.49 N | bf = 100 | bw = 80 | hw = 75 | tf = 3.81 | tw = 1.27\nNew best: 1086.87 N | bf = 100 | bw = 85 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1088.97 N | bf = 100 | bw = 85 | hw = 75 | tf = 3.81 | tw = 1.27\nNew best: 1091.20 N | bf = 100 | bw = 90 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1095.16 N | bf = 100 | bw = 95 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1098.78 N | bf = 100 | bw = 100 | hw = 75 | tf = 2.54 | tw = 1.27\nNew best: 1143.40 N | bf = 100 | bw = 75 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1143.70 N | bf = 100 | bw = 75 | hw = 80 | tf = 3.81 | tw = 1.27\nNew best: 1148.94 N | bf = 100 | bw = 80 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1154.01 N | bf = 100 | bw = 85 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1158.65 N | bf = 100 | bw = 90 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1162.90 N | bf = 100 | bw = 95 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1166.80 N | bf = 100 | bw = 100 | hw = 80 | tf = 2.54 | tw = 1.27\nNew best: 1201.06 N | bf = 100 | bw = 75 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1209.50 N | bf = 100 | bw = 75 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1210.86 N | bf = 100 | bw = 80 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1215.39 N | bf = 100 | bw = 80 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1220.20 N | bf = 100 | bw = 85 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1220.78 N | bf = 100 | bw = 85 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1225.72 N | bf = 100 | bw = 90 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1230.25 N | bf = 100 | bw = 95 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1234.42 N | bf = 100 | bw = 100 | hw = 85 | tf = 2.54 | tw = 1.27\n","truncated":false}}
%---
%[output:1fe02079]
%   data: {"dataType":"text","outputData":{"text":"Completed bf = 100 | Designs = 197407 | Elapsed time = 0.21 minutes\n","truncated":false}}
%---
%[output:68aa024d]
%   data: {"dataType":"text","outputData":{"text":"New best: 1238.14 N | bf = 110 | bw = 105 | hw = 85 | tf = 2.54 | tw = 1.27\nNew best: 1241.86 N | bf = 110 | bw = 110 | hw = 85 | tf = 2.54 | tw = 1.27\n","truncated":false}}
%---
%[output:96a66c9c]
%   data: {"dataType":"text","outputData":{"text":"Completed bf = 110 | Designs = 413345 | Elapsed time = 0.45 minutes\nCompleted bf = 120 | Designs = 639815 | Elapsed time = 1.12 minutes\nCompleted bf = 130 | Designs = 839220 | Elapsed time = 1.80 minutes\nCompleted bf = 140 | Designs = 1013691 | Elapsed time = 2.00 minutes\nCompleted bf = 150 | Designs = 1165827 | Elapsed time = 2.18 minutes\nCompleted bf = 160 | Designs = 1298966 | Elapsed time = 2.34 minutes\nCompleted bf = 170 | Designs = 1417537 | Elapsed time = 2.49 minutes\nCompleted bf = 180 | Designs = 1525003 | Elapsed time = 2.68 minutes\nCompleted bf = 190 | Designs = 1622781 | Elapsed time = 2.81 minutes\nCompleted bf = 200 | Designs = 1711147 | Elapsed time = 2.96 minutes\n","truncated":false}}
%---
%[output:30998c14]
%   data: {"dataType":"text","outputData":{"text":"    <strong>bf<\/strong>     <strong>bw<\/strong>     <strong>hw<\/strong>     <strong>tf<\/strong>      <strong>tw<\/strong>     <strong>angle<\/strong>    <strong>drph<\/strong>    <strong>h_mid<\/strong>       <strong>V_used<\/strong>      <strong>S_top<\/strong>     <strong>S_bot<\/strong>     <strong>T_cent<\/strong>    <strong>T_glue<\/strong>     <strong>FOS_tens<\/strong>    <strong>FOS_comp<\/strong>    <strong>FOS_shear<\/strong>    <strong>FOS_glue<\/strong>    <strong>FOS_buck1<\/strong>    <strong>FOS_buck2<\/strong>    <strong>FOS_buck3<\/strong>    <strong>FOS_buckV<\/strong>    <strong>minFOS<\/strong>      <strong>Pf<\/strong>      <strong>ModeIndex<\/strong>      <strong>FailureMode<\/strong>   \n    <strong>___<\/strong>    <strong>___<\/strong>    <strong>__<\/strong>    <strong>____<\/strong>    <strong>____<\/strong>    <strong>_____<\/strong>    <strong>____<\/strong>    <strong>______<\/strong>    <strong>__________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_______<\/strong>    <strong>________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_________<\/strong>    <strong>________________<\/strong>\n\n    110    110    85    2.54    1.27      5       20     135.74    8.3737e+05    1.8035    2.6005    1.2884    0.28687     11.536      3.3268      3.1047       6.9717      4.2463         Inf        6.9741       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      5       40     133.99    8.3229e+05    1.8333    2.6492    1.2884    0.28687     11.324      3.2729      3.1047       6.9717      4.1775         Inf        7.0767       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      5       60     132.24    8.2738e+05    1.8639    2.6996    1.2884    0.28687     11.113      3.2191      3.1047       6.9717      4.1089         Inf        7.1824       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      5       80     130.49    8.2264e+05    1.8954    2.7516    1.2884    0.28687     10.903      3.1655      3.1047       6.9717      4.0405         Inf        7.2916       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      5      100     128.74    8.1809e+05    1.9279    2.8053    1.2884    0.28687     10.694      3.1121      3.1047       6.9717      3.9724         Inf        7.4042       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      6       80     139.65    8.3499e+05    1.7776    2.5633    1.2884    0.28687     11.703      3.3753      3.1047       6.9717      4.3082         Inf        6.7557       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      6      100     137.55    8.2951e+05    1.8129    2.6214    1.2884    0.28687     11.444      3.3096      3.1047       6.9717      4.2244         Inf        6.8713       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      6      120     135.45    8.2425e+05    1.8495    2.6817    1.2884    0.28687     11.187      3.2442      3.1047       6.9717      4.1409         Inf        6.9911       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      6      140     133.35     8.192e+05    1.8874    2.7445    1.2884    0.28687     10.931       3.179      3.1047       6.9717      4.0577         Inf        7.1153       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n    110    110    85    2.54    1.27      6      160     131.25    8.1436e+05    1.9268    2.8099    1.2884    0.28687     10.677       3.114      3.1047       6.9717      3.9748         Inf        7.2443       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n\n","truncated":false}}
%---
%[output:0f31ebff]
%   data: {"dataType":"text","outputData":{"text":"Total runtime: 3.32 minutes\n","truncated":false}}
%---
%[output:19741b87]
%   data: {"dataType":"text","outputData":{"text":"Total valid designs: 1711147\n","truncated":false}}
%---
%[output:58b64f0d]
%   data: {"dataType":"text","outputData":{"text":"Maximum failure load: 1241.86 N\n","truncated":false}}
%---
%[output:0e0c5eb9]
%   data: {"dataType":"text","outputData":{"text":"    <strong>bf<\/strong>     <strong>bw<\/strong>     <strong>hw<\/strong>     <strong>tf<\/strong>      <strong>tw<\/strong>     <strong>angle<\/strong>    <strong>drph<\/strong>    <strong>h_mid<\/strong>       <strong>V_used<\/strong>      <strong>S_top<\/strong>     <strong>S_bot<\/strong>     <strong>T_cent<\/strong>    <strong>T_glue<\/strong>     <strong>FOS_tens<\/strong>    <strong>FOS_comp<\/strong>    <strong>FOS_shear<\/strong>    <strong>FOS_glue<\/strong>    <strong>FOS_buck1<\/strong>    <strong>FOS_buck2<\/strong>    <strong>FOS_buck3<\/strong>    <strong>FOS_buckV<\/strong>    <strong>minFOS<\/strong>      <strong>Pf<\/strong>      <strong>ModeIndex<\/strong>      <strong>FailureMode<\/strong>   \n    <strong>___<\/strong>    <strong>___<\/strong>    <strong>__<\/strong>    <strong>____<\/strong>    <strong>____<\/strong>    <strong>_____<\/strong>    <strong>____<\/strong>    <strong>______<\/strong>    <strong>__________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_______<\/strong>    <strong>________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>_________<\/strong>    <strong>______<\/strong>    <strong>______<\/strong>    <strong>_________<\/strong>    <strong>________________<\/strong>\n\n    110    110    85    2.54    1.27      5       20     135.74    8.3737e+05    1.8035    2.6005    1.2884    0.28687     11.536      3.3268      3.1047       6.9717      4.2463         Inf        6.9741       3.1937      3.1047    1241.9        3        \"Matboard shear\"\n\n","truncated":false}}
%---
