function [y_bar,I,Qcent,Qglue,ytop,ybot,b_cent] = FindSectionProperties(bf,bw,mhw,tf,tw,bg,tg)

% Comes from variable optimizer. Bottom flange thickness = tw.

% Useful tip: nargin represents the # arguments given to a function

% Optional glue tab dimensions: (we can still call the function without
% specifying glue tabs)
% bg = width of each glue tab (excluding web)
% tg = thickness of each glue tab

if nargin < 6
    bg = 0;
end

if nargin < 7
    tg = tw;
end

% Area and centroid of each glue tab
Ag = bg*tg;
yg = mhw-tg/2;

% Calculate centroid
y_bar = (bf.*tf.*(mhw+tf/2) ...
    + 2*tw.*(mhw-tw).*(mhw+tw)/2 ...
    + bw*tw*(tw/2) ...
    + 2*Ag.*yg) ...
    ./ (bf.*tf + 2*tw.*(mhw-tw) + bw*tw + 2*Ag);

% Calculate I
I = (bw * tw^3)/12 ...
    + 2*(tw.*(mhw-tw).^3)/12 ...
    + (bf.*tf.^3)/12 ...
    + bw*tw.*(tw/2-y_bar).^2 ...
    + 2*(tw.*(mhw-tw)).*(((mhw-tw)/2+tw)-y_bar).^2 ...
    + bf.*tf.*((mhw+tf/2)-y_bar).^2;

% Additional contribution to I from both glue tabs
I = I + 2*(bg*tg^3/12 + Ag.*(yg-y_bar).^2);

% Calculate Q (considering material above the neutral axis)
Qcent = bf.*max(0,mhw+tf-max(mhw,y_bar)) ...
    .* ((mhw+tf+max(mhw,y_bar))/2-y_bar) ...
    + 2*tw.*max(0,mhw-max(tw,y_bar)) ...
    .* ((mhw+max(tw,y_bar))/2-y_bar) ...
    + bw.*max(0,tw-y_bar).*((tw+y_bar)/2-y_bar);

% Additional contribution to Qcent from both glue tabs
Qcent = Qcent + 2*bg.*max(0,mhw-max(mhw-tg,y_bar)) ...
    .* ((mhw+max(mhw-tg,y_bar))/2-y_bar);

Qglue = bf.*tf.*(mhw+tf/2-y_bar);

ytop = mhw + tf - y_bar;
ybot = y_bar;

% Assume the neutral axis passes through the webs, the next few lines will
% correct this assumption
b_cent = ones(size(y_bar))*2*tw;

% If the neutral axis passes through the glue tabs
b_cent(y_bar >= mhw-tg & y_bar < mhw) = 2*(tw+bg);

% If NA passes through the top flange
b_cent(y_bar >= mhw) = bf;

% If NA passes through the bottom flange
b_cent(y_bar <= tw) = bw;

end
