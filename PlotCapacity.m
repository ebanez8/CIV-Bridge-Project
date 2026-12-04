function PlotCapacity(x,SFDi,BMDi,SFE,BME,VF_MF_array,design_name)

% Extracting the shear force and bending moment values of failure
Mf_tens = VF_MF_array(1,:);
Mf_comp = VF_MF_array(2,:);
Vf_shear = VF_MF_array(3,:);
Vf_glue = VF_MF_array(4,:);
Mf_buck1 = VF_MF_array(5,:);
Mf_buck2 = VF_MF_array(6,:);
Mf_buck3 = VF_MF_array(7,:);
Vf_buckV = VF_MF_array(8,:);

% Select some train locations to plot so the graph isn't too cluttered.
% this simplifies the visualizations but we are still accounting for all
% discrete positions in the calculations
train_ids = unique(round(linspace(1,size(SFDi,1),30)));

figure;
sgtitle(design_name);

% Output plots of Vfail and Mfail

% Matboard shear failure
subplot(2,3,1);
hold on; grid on;

plot(x,SFDi(train_ids,:).','Color',[0.7 0.7 0.7]);
plot(x,SFE,'k');
plot(x,-SFE,'k'); % not actual negative shear envelope. it is just a conservative bound symmetric to the positive calculated maxima
stairs(x,Vf_shear,'r','LineWidth',1.5); % stairs prevents interpolation
stairs(x,-Vf_shear,'r','LineWidth',1.5);

title('Matboard Shear Failure');
xlabel('x (mm)');
ylabel('Shear Force (N)');

% Glue shear failure
subplot(2,3,2);
hold on; grid on;

plot(x,SFDi(train_ids,:).','Color',[0.7 0.7 0.7]);
plot(x,SFE,'k');
plot(x,-SFE,'k');
plot(x,Vf_glue,'r','LineWidth',1.5);
plot(x,-Vf_glue,'r','LineWidth',1.5);

title('Glue Shear Failure');
xlabel('x (mm)');
ylabel('Shear Force (N)');

% Shear buckling
subplot(2,3,3);
hold on; grid on;

plot(x,SFDi(train_ids,:).','Color',[0.7 0.7 0.7]);
plot(x,SFE,'k');
plot(x,-SFE,'k');
plot(x,Vf_buckV,'r','LineWidth',1.5);
plot(x,-Vf_buckV,'r','LineWidth',1.5);

title('Shear Buckling');
xlabel('x (mm)');
ylabel('Shear Force (N)');

% Flexural tension and compression failure
subplot(2,3,4);
hold on; grid on;

plot(x,BMDi(train_ids,:).','Color',[0.7 0.7 0.7],...
    'HandleVisibility','off');
plot(x,BME,'k','DisplayName','BME');
plot(x,Mf_tens,'r','LineWidth',1.5,'DisplayName','Tension');
plot(x,Mf_comp,'b','LineWidth',1.5,'DisplayName','Compression');
legend('Location','best');

title('Flexural Failure');
xlabel('x (mm)');
ylabel('Bending Moment (N.mm)');

set(gca,'YDir','reverse');
set(gca,'XAxisLocation','top');

% Enclosed flange and overhang buckling
subplot(2,3,5);
hold on; grid on;

plot(x,BMDi(train_ids,:).','Color',[0.7 0.7 0.7],...
    'HandleVisibility','off');
plot(x,BME,'k','DisplayName','BME');
plot(x,Mf_buck1,'r','LineWidth',1.5,'DisplayName','Middle flange');
plot(x,Mf_buck2,'b','LineWidth',1.5,'DisplayName','Overhang');
legend('Location','best');

title('Flange Buckling');
xlabel('x (mm)');
ylabel('Bending Moment (N.mm)');

set(gca,'YDir','reverse');
set(gca,'XAxisLocation','top');

% Web compression buckling
subplot(2,3,6);
hold on; grid on;

plot(x,BMDi(train_ids,:).','Color',[0.7 0.7 0.7]);
plot(x,BME,'k');
plot(x,Mf_buck3,'r','LineWidth',1.5);

title('Web Compression Buckling');
xlabel('x (mm)');
ylabel('Bending Moment (N.mm)');

set(gca,'YDir','reverse');
set(gca,'XAxisLocation','top');

figure;
hold on; grid on;

% Shear force - left axis
yyaxis left;

plot(x,SFE,'b','LineWidth',1.5);

ylabel('Shear Force (N)');

% Bending moment - right axis
yyaxis right;

plot(x,BME,'r','LineWidth',1.5);

ylabel('Bending Moment (N.mm)');
set(gca,'YDir','reverse');

xlabel('x (mm)');
title('Combined SFD and BMD');

end

