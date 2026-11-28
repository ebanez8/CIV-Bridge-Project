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

for bf = b_flange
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
                                fprintf('New best: %.2f N | bf = %g | bw = %g | hw = %g | tf = %.2f | tw = %.2f\n',Pf,bf,bw,hw,tf,tw);
                            end
                        end
                    end
                end
            end
        end
    end
    fprintf('Completed bf = %g | Designs = %d | Elapsed time = %.2f minutes\n',bf,row,toc/60);
end

results = results(1:row,:);

T = array2table(results, 'VariableNames', {'bf','bw','hw','tf','tw','angle','drph','h_mid', 'V_used','S_top','S_bot','T_cent','T_glue','FOS_tens','FOS_comp','FOS_shear','FOS_glue','FOS_buck1','FOS_buck2','FOS_buck3','FOS_buckV','minFOS','Pf','ModeIndex'});

failure_modes = ["Flexural tension","Flexural compression","Matboard shear","Glue shear","Flange buckling","Overhang buckling","Web compression buckling","Web shear buckling"];

T.FailureMode = reshape(failure_modes(T.ModeIndex),[],1);

T = sortrows(T,'Pf','descend');

disp(head(T,10));
writetable(T, 'BridgeResults.csv');
save('BridgeResults.mat', 'T');

fprintf('Total runtime: %.2f minutes\n',toc/60);
fprintf('Total valid designs: %d\n',row);

if row > 0
    fprintf('Maximum failure load: %.2f N\n',T.Pf(1));
    disp(T(1,:));
end

