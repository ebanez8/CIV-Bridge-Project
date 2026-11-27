t = 1.27;
h = 80;

ybar = (2*12.5*t*(h+t/2) + 100*t*(h-t/2) + 75*t*(h-3*t/2) + 75*t*(h-5*t/2) + 2*5*t*(h-7*t/2) + 2*t*(h-4*t)*(h/2-t) + 75*t*(t/2))/(2*12.5*t + 100*t + 2*75*t + 2*5*t + 2*t*(h-4*t) + 75*t) %[output:1042b03b]

I = 2*(12.5*t^3/12) + (100*t^3/12) + 2*(75*t^3/12) + 2*(5*t^3/12) + 2*(t*(h-4*t)^3/12) + (75*t^3/12) + 2*12.5*t*(h+t/2-ybar)^2 + 100*t*(h-t/2-ybar)^2 + 75*t*(h-3*t/2-ybar)^2 + 75*t*(h-5*t/2-ybar)^2 + 2*5*t*(h-7*t/2-ybar)^2 + 2*t*(h-4*t)*(h/2-t-ybar)^2 + 75*t*(t/2-ybar)^2 %[output:0d46794d]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:1042b03b]
%   data: {"dataType":"textualVariable","outputData":{"name":"ybar","value":"55.2680"}}
%---
%[output:0d46794d]
%   data: {"dataType":"textualVariable","outputData":{"name":"I","value":"6.1872e+05"}}
%---
