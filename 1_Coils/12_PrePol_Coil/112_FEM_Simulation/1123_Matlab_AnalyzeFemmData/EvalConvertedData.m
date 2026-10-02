% ============================================================
% FEMM Postprocessing Script
% Reads converted FEMM Data and evaluates the field 
% ============================================================
clear all; close all; clc;

% --- USER SETTINGS ---
inputFile = 'FEM_Export.mat';
Isim = 20;  %A, set current for simulation
Iplot = 25; %A, wanted current for plot
stp = 0.1;	%mm, Interpolation Stepsize for B-Field

dCu = 1;    %mm, Copper Wire diameter
dFOV = 15.6; %mm, FOV Diameter



%% ANALYZING
% --- Load Data --- 
load(inputFile);

xPos = Data.xPos;
yPos = Data.yPos;
Bx = Data.Bx * 1000/Isim*Iplot;
By = Data.By * 1000/Isim*Iplot;
Babs = Data.Babs *1000/Isim*Iplot;


xSw = xPos(1,:);
ySw = yPos(:,1)';

% Koordinaten Spule
% dX = 1.1;
% dY = 1.1;
% nX = [5 9 5];
% nY = [5 3 5];
% cxAll = -9.9 + (0:(sum(nX)-1)) * dX;
% cyAll = 10.2 + (0:(max(nY)-1)) * dY;
% dCu = 1;
% dFOV = 15.6;
% 
% maskW = [...
%             1	1	1	1	1	0	0	0	0	0	0	0	0	0	1	1	1	1	1 ;...
%             1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1 ;...
%             1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1 ;...
%             1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1 ;...
%             1	1	1	1	1	0	0	0	0	0	0	0	0	0	1	1	1	1	1 ;...
%         ];


% Rotate field (in wanted)
Bx = Bx';
By = By';
Babs=Babs';
temp = xSw;
xSw = ySw;
ySw = temp; clear temp;

% Mirror the calculated half solution for full solution
Temp = flipud(Babs(2:end,:));
Babs =  [Temp;Babs];
Temp = -1*flipud(Bx(2:end,:));
Bx =  [Temp;Bx];
Temp = flipud(By(2:end,:));
By =  [Temp;By];

Temp = -1*fliplr(ySw(2:end));
ySw = [Temp ySw];


% Interpolation
ySwq = ySw(1):stp:ySw(end);
xSwq = xSw(1):stp:xSw(end);
[xSwqMsh,ySwqMsh] = meshgrid(xSwq,ySwq);

Babsq = interp2(xSw,ySw,Babs,xSwqMsh,ySwqMsh);
Bxq = interp2(xSw,ySw,Bx,xSwqMsh,ySwqMsh);
Byq = interp2(xSw,ySw,By,xSwqMsh,ySwqMsh);

% Inhomogeneity (masked Data)
maskFOV = zeros(size(Babsq));
maskFOV(xSwqMsh.^2+ySwqMsh.^2<=(dFOV/2).^2)=1;
maskFOV(maskFOV==0)=NaN;
BabsqTemp = Babsq.*maskFOV;
dB = (max(BabsqTemp,[],'all','omitnan') - min(BabsqTemp,[],'all','omitnan'))/mean(BabsqTemp,'all','omitnan')*100; %in Prozent


% Plot
fh = figure();
fh.WindowState = 'maximized';

tiledlayout(1,3,"TileSpacing","compact","Padding","compact");
ax=nexttile;
hold on;
imagesc(xSwq,ySwq,Babsq,'AlphaData', ~isnan(Babsq));
contour(xSwqMsh,ySwqMsh,Babsq,10,'w--');
title('B_P');
colorbar;
xlabel("Radius(mm)");
ylabel("z (mm)");
cb = colorbar;
cb.Label.String = 'Field (mT)';
axis equal; axis tight

ax=nexttile;
hold on;
imagesc(xSwq,ySwq,Bxq,'AlphaData', ~isnan(Bxq));
title('B_X');
colorbar;
xlabel("Radius(mm)");
ylabel("z (mm)");
cb = colorbar;
cb.Label.String = 'Field (mT)';
 axis equal; axis tight

ax=nexttile;
hold on;
imagesc(xSw,ySw,By,'AlphaData', ~isnan(By));
imagesc(xSwq,ySwq,Byq,'AlphaData', ~isnan(Byq));
title('B_Y');
colorbar;
xlabel("Radius(mm)");
ylabel("z (mm)");
cb = colorbar;
cb.Label.String = 'Field (mT)';
axis equal; axis tight



