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
                    
                    
                    % Calculate Qcent and Qglue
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
