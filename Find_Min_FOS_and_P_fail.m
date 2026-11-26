function [minFOS,Pf] = Find_Min_FOS_and_P_fail(FOS_array,P)
% input parameter: array of FOS in the order same as the document:
% 1. FOS_tension
% 2. FOS_compression
% 3. FOS_shear
% 4. FOS_glue
% 5. FOS_buck1
% 6. FOS_buck2
% 7. FOS_buck3
% 8. FOS_buckV

% input parameter P: the total weight of train in Newtons

% output two number: minimum FOS and the failure load P fail

    minFOS = min(FOS_array);
    Pf = P * minFOS;
end