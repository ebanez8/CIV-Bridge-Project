function [VF_MF_array] = Find_VFail_MFail(FOS_array,SFE,BME,capacity)
% This function takes in a matrix of FOS values (8 x number of discretized segments + 1), SFE (the maximum shear force values at every location along the bridge),
% and BME(the maximum internal bending moment values at every location along the bridge). It returns a matrix of the same size containing the shear
% and internal bending moment values of failure.
% If demand is zero, FOS can be Inf. Inf*0 is NaN, not zero.
FOS_tens = FOS_array(1,:);
FOS_comp = FOS_array(2,:);
FOS_shear = FOS_array(3,:);
FOS_glue = FOS_array(4,:);
FOS_buck1 = FOS_array(5,:);
FOS_buck2 = FOS_array(6,:);
FOS_buck3 = FOS_array(7,:);
FOS_buckV = FOS_array(8,:);
Mf_tens = FOS_tens .* BME;
Mf_comp = FOS_comp .* BME;
Vf_shear = FOS_shear .* SFE;
Vf_glue = FOS_glue .* SFE;
Mf_buck1 = FOS_buck1 .* BME;
Mf_buck2 = FOS_buck2 .* BME;
Mf_buck3 = FOS_buck3 .* BME;
Vf_buckV = FOS_buckV .* SFE;
VF_MF_array = [Mf_tens; Mf_comp; Vf_shear; Vf_glue; Mf_buck1; Mf_buck2; Mf_buck3; Vf_buckV];
% Use direct capacity only at the indeterminate points
if nargin == 4
    mask = isnan(VF_MF_array); % masks are arrays that identify which elements satisfy a specific condition
    VF_MF_array(mask) = capacity(mask);
end
end
