clear; close all;

% Initialization of parameters

% Loading is calculated once, outside all of the geometry loops
L = 1200; L_physical = 1260; ds = 1; dx = 1;
b_glue = 10; % provisional: two 5 mm glue tabs for now
bg = 5; % Width of each glue tab
tg = 1.27; % Thickness of each glue tab

% SFD, BMD under train loading

% LC1 - Total train weight of 400 N
P1 = 400;
[V1,M1,x,SFDi1,BMDi1] = ...
    FindEnvelopes(L,ds,dx,ones(1,6)*P1/6);

% LC2 base case: assume equal axle loads within each car

P_train = [91 91 67.5 67.5 67.5 67.5];
P2 = sum(P_train);

[VL,ML,~,SFDi2L,BMDi2L] = ...
    FindEnvelopes(L,ds,dx,P_train);

[VR,MR,~,SFDi2R,BMDi2R] = ...
    FindEnvelopes(L,ds,dx,fliplr(P_train));

V2 = max(VL,VR);
M2 = max(ML,MR);

% LC2 subsequent passes
% The freight car furthest from the locomotive is
% 1.10 times heavier than the lighter freight car.
% The locomotive is 1.39 times heavier than the heavier freight car.

P3 = 452; % Reference weight for proportional scaling later on

W = P3/(1 + 1.10 + 1.39*1.10);

P_train3 = [1.39*1.10 1.39*1.10 1 1 1.10 1.10]*W/2;

[V3L,M3L] = FindEnvelopes(L,ds,dx,P_train3);
[V3R,M3R] = FindEnvelopes(L,ds,dx,fliplr(P_train3));

V3 = max(V3L,V3R);
M3 = max(M3L,M3R);

% Keep the LC2 base case for our existing optimizer for now
V_env = V2;
M_env = M2;
P = P2;

fprintf('LC1 maxima: V = %.3f N, M = %.3f Nmm\n',max(V1),max(M1));
fprintf('LC2 base maxima: V = %.3f N, M = %.3f Nmm\n',max(V2),max(M2));
fprintf('LC2 subsequent maxima: V = %.3f N, M = %.3f Nmm\n',max(V3),max(M3));

% Plot Shear Force Envelopes

figure;
stairs(x, V1, "-b", "LineWidth", 1);
hold on;
stairs(x, V_env, "-r", "LineWidth", 1);
stairs(x, V3, "--g", "LineWidth", 1);
grid on;

xlabel("Distance along bridge (mm)");
ylabel("Shear force (N)");
title("Shear Force Envelopes");
legend("Load Case 1", ...
    "Load Case 2 - Base", ...
    "Load Case 2 - Subsequent");

% Plot Bending Moment Envelopes

figure;
plot(x, M1, "-b", "LineWidth", 1);
hold on;
plot(x, M_env, "-r", "LineWidth", 1);
plot(x, M3, "--g", "LineWidth", 1);

set(gca, 'YDir', 'reverse');
set(gca, 'XAxisLocation', 'top');

grid on;
xlabel("Distance along bridge (mm)");
ylabel("Bending moment (N.mm)");
title("Bending Moment Envelopes");
legend("Load Case 1", ...
    "Load Case 2 - Base", ...
    "Load Case 2 - Subsequent");

% Design 0 - Load Case 1

% Geometry of Design 0 from Appendix II
bf0 = 100;
bw0 = 80;
hw0 = 75;

tf0 = 1.27;
tw0 = 1.27;

bg0 = 5; % Width of each glue tab
tg0 = 1.27; % Thickness of glue tabs

a0 = 400; % Diaphragm spacing

% Design 0 has a constant depth throughout the bridge
mhw0 = hw0*ones(size(x));

% Total width of the glued interface: we didn't consider the thickness of
% 1.27 to get a conservative estimate
b_glue0 = 2*bg0;

% Analyze Design 0 under a moving 400 N train
AnalyzeDesign(x,bf0,bw0,mhw0,tf0,tw0,bg0,tg0,...
    a0,b_glue0,V1,M1,SFDi1,BMDi1,P1,"Design0_LC1");

% Design Optimization

% L = 1200 mm analytical span, physical length is separate.
A_available = 813*1016;
A_extra = 0.20*A_available; % Assume 20% left for random stuff can change later
V_available = (A_available-A_extra)*1.27;
t = 1.27;
b_flange = 100:10:200; %width of the flange
h_web = 100:20:180; %height of the web
b_web = 10:5:100;%width of the bottom flange
results = zeros(100000,26);
row = 0;

E = 4000;
mu = 0.2;
S_tens = 30;
S_comp = 6;
T_max = 4;
T_gmax = 2;
a = 400; % Diaphragm spacing

angles = deg2rad([0,5:10:45]); % 0 gives constant depth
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
                    % Adjust web depth so total track height is a multiple of 20 mm
                    hw_actual = hw-tf;

                    V_used = nf*Vf_layer + nw*Vw_layer;

                    % Making sure the webs and glue tabs fit inside the box
                    if 2*(tw+bg) >= bw || tw+tg >= hw_actual
                        continue;
                    end

                    for angle = angles
                        for drph = 0:20:600;
                            if angle == 0 && drph ~= 0
                                continue; % Avoiding repeated constant-depth designs
                            end
                            mhw = hw_actual + min(180, max(0, (dist-drph)*tan(angle)));

                            if any(mhw-hw_actual > max_depth + 1e-9)
                                continue;
                            end

                            % Ensuring a 60 mm flat portion at both physical ends
                            if angle > 0 && drph < 60-(L_physical-L)/2
                                continue;
                            end

                            % Material area, including a reserve for other pieces
                            [A_used,~] = FindMaterialArea(x,mhw,bf,bw,tf,tw,t,L_physical,A_extra);
                            % Additional material used for both glue tabs
                            A_used = A_used + 2*bg*L_physical*tg/t;
                            if A_used > A_available
                                continue;
                            end
                            V_used = (A_used-A_extra)*t;
                            [FOS1,minFOS1,~,~,~,~] = ...
                                FindFOS(bf,bw,mhw,tf,tw,a,b_glue,V1,M1,P1,bg,tg);

                            if minFOS1 < 1
                                continue;
                            end

                            % Check if the bridge can survive the LC2 base case
                            [~,minFOS2] = FindFOS(bf,bw,mhw,tf,tw,...
                                a,b_glue,V2,M2,P2,bg,tg);

                            if minFOS2 < 1
                                continue;
                            end

                            % Optimize for the loading distribution of subsequent LC2 passes
                            [FOS_array,minFOS,mode,Pf,stress,~] = ...
                                FindFOS(bf,bw,mhw,tf,tw,a,b_glue,V3,M3,P3,bg,tg);

                            [S_top,S_bot,T_cent,T_glue] = deal(stress(1,:),stress(2,:),stress(3,:),stress(4,:));
                            fos = min(FOS_array,[],2).';

                            % Store results
                            row = row + 1;

                            if row > size(results,1)
                                results(end+100000,26) = 0;
                            end

                            results(row,:) = [bf,bw,hw,tf,tw,rad2deg(angle),drph,max(mhw),V_used,max(S_top),max(S_bot),max(T_cent),max(T_glue),fos,minFOS,Pf,mode,minFOS1,A_used];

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

T = array2table(results, 'VariableNames', {'bf','bw','hw','tf','tw','angle','drph','h_mid', 'V_used','S_top','S_bot','T_cent','T_glue','FOS_tens','FOS_comp','FOS_shear','FOS_glue','FOS_buck1','FOS_buck2','FOS_buck3','FOS_buckV','minFOS','Pf','ModeIndex','LC1_minFOS','AreaWithReserve'});

failure_modes = ["Flexural tension","Flexural compression","Matboard shear","Glue shear","Flange buckling","Overhang buckling","Web compression buckling","Web shear buckling"];

T.FailureMode = reshape(failure_modes(T.ModeIndex),[],1);

% For equally strong bridges, we should prefer the one using less material
T.Pf_rounded = round(T.Pf,2);

T = sortrows(T,{'Pf_rounded','AreaWithReserve'},...
    {'descend','ascend'});

disp(T(1:min(10,height(T)),:));
writetable(T, 'BridgeResults.csv');
save('BridgeResults.mat', 'T');

fprintf('Total runtime: %.2f minutes\n',toc/60);
fprintf('Total valid designs: %d\n',row);

if row > 0
    fprintf('Maximum failure load: %.2f N\n',T.Pf(1));
    disp(T(1,:));
end
