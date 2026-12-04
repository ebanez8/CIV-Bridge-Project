function [V_env,M_env,x,SFDi,BMDi] = FindEnvelopes(L,ds,dx,P_train)
% Assumption: Self-weight of bridge has been neglected.
% Original comment: This was coded assuming the train goes from left to right. Handle right
% to left as well.
% Now pass reversed axle weights for the opposite locomotive orientation.
% Also keep in mind that MATLAB indexing starts at 1. Our bridge
% coordinates start at x=0.

% Initialization

% L is the 1200 mm analytical support-to-support distance.
l_train = 960; % mm
d_travel = L + l_train; % To simulate the train entering, moving along, and exiting (i.e. the
% entire motion), we must consider its total distance of travel as L
% + 960 mm = 2160 mm. 

% ds is the bridge segment size (mm) or the distance between consecutive
% calculation points along the bridge.
n = L / ds; % Discretizing bridge into ds mm segments. 
n_axles = 6; % Number of train axles.
P = sum(P_train); % Total train weight (N)
x = linspace(0, L, n+1); % x-axis

x_train = [52 228 392 568 732 908]; % locations of each train axle (loads) along the x-axis relative to the train

% dx is the train displacement resolution (mm) or the distance the train
% moves between simulations.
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

    % Filtering the loads to only account for axles physically on the bridge 

    P_train_copy = P_train;  % creates a copy to keep original unmodified

    for j = 1:n_axles
        if P_loc(j) < 0 || P_loc(j) > L
            P_train_copy(j) = 0;
        end
    end

    M_train = P_train_copy .* P_loc;

    right_support_rxn = sum(M_train) / L;

    left_support_rxn = sum(P_train_copy) - right_support_rxn; % sum of forces in the vertical direction is zero

    w = zeros(1, n + 1);

    w(1) = left_support_rxn;
    w(end) = right_support_rxn; % w(end) = w(n+1)

    for k = 1:n_axles
        if P_loc(k) >= 0 && P_loc(k) <= L % if axle is physically on the bridge
            id = round((P_loc(k)/ds)) + 1; % setting index to its value
            w(id) = w(id) - P_train_copy(k); % ensures that loads are negative
        end
    end

    v = cumsum(w); % shear force is the antiderivative of load with respect to position
    SFDi(i, :) = v;

    M = [0, cumsum(v(1:end - 1)) * ds]; % moment is 0 at x = 0 so we prepend a 0
    BMDi(i, :) = M;

end

V_env = max(abs(SFDi),[],1); % env indicates "envelope"

% Take the larger shear on either side of a cut, including the right support.

V_env(2:end) = max(V_env(2:end), V_env(1:end-1));

M_env = max(BMDi,[],1); % the third arg indicates that we want to find the maximum of each column (aka maximum moment for a specific location along the bridge)

M_env([1,end]) = 0; % exact boundary conditions for simple supports

end
