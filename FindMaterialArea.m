function [A_used,A_parts] = FindMaterialArea(x,mhw,bf,bw,tf,tw,t,L_physical,A_extra)
% Volume equations converted into equivalent flat matboard area

% A_extra is the area for tabs, diaphragms, splices and other pieces
L = x(end)-x(1);
L_extra = L_physical-L;
assert(L_extra >= 0,'Physical length must be at least the span');

% Assume equal extensions at each end, at the end section depths

V_flange = L_physical*bf*tf; % this accounts for multi-layered top flanges, doesn't support variable flange thickness
V_webs = 2 * tw * (trapz(x,mhw-tw) + L_extra/2 * (mhw(1)+mhw(end)-2*tw)); % V_webs = 2 (since we have 2 webs) * tw * A_one_web. We also account for the length of the bridge beyond the support-to-support distance
V_bottom = bw*tw*(sum(sqrt(diff(x).^2 + diff(mhw).^2))+L_extra);
A_parts = [V_flange,V_webs,V_bottom]/t;
A_used = sum(A_parts)+A_extra;

end
