function [VF_MF_array] = Find_VFail_MFail(FOS_array, SFE, BME)

% This function takes in a matrix of FOS values (8 x number of discretized segments + 1), SFE (the maximum shear force values at every location along the bridge), 
% and BME(the maximum internal bending moment values at every location along the bridge). It returns matrices of the same size containing the shear
% and internal bending moment values of failure.

%% IMPORTANT - Regarding upstream calculations about FOS: If demand is zero, we can get FOS = infinity = NaN. This causes some calculated values below to be zero.
%% This doesn't reflect reality and we should account for edge cases (e.g. use Navier's or Jourawski's equation to calculate stresses at those points).

FOS_tens = FOS_array(1, :);
FOS_comp = FOS_array(2, :);
FOS_shear = FOS_array(3, :);
FOS_glue = FOS_array(4, :);
FOS_buck1 = FOS_array(5, :);
FOS_buck2 = FOS_array(6, :);
FOS_buck3 = FOS_array(7, :);
FOS_buckV = FOS_array(8, :);

Mf_tens = FOS_tens .* BME;
Mf_comp = FOS_comp .* BME;
Vf_shear = FOS_shear .* SFE;
Vf_glue = FOS_glue .* SFE;
Mf_buck1 = FOS_buck1 .* BME;
Mf_buck2 = FOS_buck2 .* BME;
Mf_buck3 = FOS_buck3 .* BME;
Vf_buckV = FOS_buckV .* SFE;

VF_MF_array = [Mf_tens; Mf_comp; Vf_shear; Vf_glue; Mf_buck1; Mf_buck2; Mf_buck3; Vf_buckV];

end