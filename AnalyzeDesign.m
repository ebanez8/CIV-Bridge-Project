function AnalyzeDesign(x,bf,bw,mhw,tf,tw,bg,tg,...
    a,b_glue,V_env,M_env,SFDi,BMDi,P,design_name)

% 3. Calculate Sectional Properties

[y_bar,I,Qcent,Qglue,ytop,ybot,b_cent] = ...
    FindSectionProperties(bf,bw,mhw,tf,tw,bg,tg);

% 4. Calculate Applied Stress
% 5. Material and Thin Plate Buckling Capacities
% 6. FOS
% 7. Min FOS and the failure load Pfail

[FOS_array,minFOS,mode,Pf,stress,capacity,stress_capacity] = ...
    FindFOS(bf,bw,mhw,tf,tw,a,b_glue,V_env,M_env,P,bg,tg);

failure_modes = [
    "Flexural tension"
    "Flexural compression"
    "Matboard shear"
    "Glue shear"
    "Middle flange buckling"
    "Overhang buckling"
    "Web compression buckling"
    "Web shear buckling"
    ];

% Find the minimum FOS and critical location for each failure mode
[FOS_min,critical_idx] = min(FOS_array,[],2);
Critical_x = reshape(x(critical_idx),[],1);

% Display the results
fprintf('\n===== %s =====\n',design_name);
fprintf('Train weight: %.2f N\n',P);

fprintf('Maximum shear force: %.4f N\n',max(V_env));
fprintf('Maximum bending moment: %.4f N.mm\n',max(M_env));

fprintf('Minimum FOS: %.4f\n',minFOS);
fprintf('Governing failure mode: %s\n',failure_modes(mode));
fprintf('Predicted failure load: %.4f N\n',Pf);

T_summary = table(failure_modes,FOS_min,Critical_x);
disp(T_summary);

% 8. Vfail and Mfail

VF_MF_array = Find_VFail_MFail(FOS_array,V_env,M_env,capacity);

% 9. Output plots of Vfail and Mfail

PlotCapacity(x,SFDi,BMDi,V_env,M_env,VF_MF_array,design_name);

% Export the FOS values at every location along the bridge

T_FOS = array2table([x(:),FOS_array.'],...
    'VariableNames',{'x','FOS_tens','FOS_comp',...
    'FOS_shear','FOS_glue','FOS_buck1',...
    'FOS_buck2','FOS_buck3','FOS_buckV'});

% Export intermediate calculations

T_intermediate = array2table(...
    [x(:),V_env(:),M_env(:),y_bar(:),I(:),...
    Qcent(:),Qglue(:),ytop(:),ybot(:),b_cent(:),...
    stress.',stress_capacity.',VF_MF_array.'],...
    'VariableNames',{'x','V_env','M_env','y_bar',...
    'I','Qcent','Qglue','ytop','ybot','b_cent',...
    'S_top','S_bot','T_cent','T_glue',...
    'S_tens','S_comp','T_max','T_gmax',...
    'S_buck1','S_buck2','S_buck3','T_buck',...
    'Mf_tens','Mf_comp','Vf_shear','Vf_glue',...
    'Mf_buck1','Mf_buck2','Mf_buck3','Vf_buckV'});

% Save the results to CSV files
writetable(T_summary,design_name+"_Summary.csv");
writetable(T_FOS,design_name+"_FOS.csv");
writetable(T_intermediate,design_name+"_Intermediate.csv");

end
