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

ds = 0.1; % in mm, size of each discrete segment.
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
Vmax = max(Vmax, max(abs(v)));
Mmax = max(Mmax, max(M));
%[text] 

L = 1200; %length of the bridge
V_available = 839224.128 % Assume 20% left for random stuff can change later
t = 1.27
b_flange = 100:5:300; %width of the flange
h_web = 20:20:180; %height of the web
b_web = 10:5:100;%thickness of teh web

for bf = b_flange
    for hw = h_web
        for bw = b_web

            if bw > bf %we dont want the width of the flange to be greater then the height
                continue;
            end

            Vf_layer = L*bf*t; %Volume of the flange with a singular sheet
            Vw_layer = L*(2*hw + bw)*t; %Volume of the web

            nf_max = floor((V_available - Vw_layer)/Vf_layer); % max number of flanges

            for nf = 1:nf_max

                V_remaining = V_available - nf*Vf_layer;
                nw_max =floor(V_remaining/ Vw_layer);

                for nw = 1:nw_max %multiple layers for the web

                    tf =nf*t;
                    tw = nw*t;

                    V_used = nf*Vf_layer + nw*Vw_layer;

                    if 2*tw >= bw || tw >= hw
                        continue;
                    end
                    y_bar = (bf*tf*(hw+tf/2) + 2*tw*(hw-tw)*(hw+tw)/2 + bw*tw*(tw/2)) / (bf*tf + 2*tw*(hw-tw) + bw*tw); % Calculate centroid
                    % Calculate I
                    I = (bw * tw^3)/12 + 2* (tw * (hw - tw)^3)/12 + (bf * tf^3)/12 + bw*tw * (tw/2 - y_bar)^2 + 2 * (tw * (hw - tw)) * (((hw-tw)/2 +tw)-y_bar)^2 + bf*tf*((hw + tf/2)-y_bar)^2
                    
                    Qcent = bf * max(0, hw + tf - max(hw, y_bar)) * ((hw + tf + max(hw, y_bar))/2 - y_bar)+ 2 * tw * max(0, hw - max(tw, y_bar)) * ((hw + max(tw, y_bar))/2 - y_bar)+ bw * max(0, tw - y_bar) * ((tw + y_bar)/2 - y_bar);
                    Qglue = bf * tf * (hw + tf/2 - y_bar);
                    
                    % Calculate Qcent and Qglue
                    ytop = hw + tf - y_bar
                    ybot = y_bar
                    S_top = (Mmax * ytop) / I
                    S_bot = (Mmax * ybot) / I 
                    T_cent = Vmax * Qcent / (b_cent * I);
                    T_glue = Vmax * Qglue / (12.54 * I); %might have to fix this 12.54, taken from og

                    E = 4000;
                    mu = 0.2;
                    S_tens = 30;
                    S_comp = 6;
                    T_max = 4;
                    T_gmax = 2;
                    % Calculate stresses
                    % Calculate buckling stresses
                    % Calculate factors of safety
                    % Calculate failure load
                    % Store results

                end
            end
        end
    end
end


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
