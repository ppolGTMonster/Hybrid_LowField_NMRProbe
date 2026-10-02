% ============================================================
% FEMM Postprocessing Script
% Reads field data from a finished FEMM simulation
% and saves the results on a defined XY grid to a CSV file.
% ============================================================

addpath('functions\');
clear; clc;

% --- USER SETTINGS ---
femmFile = 'D:\3_Local_Projekte\_PaperGitHub\Hybrid_LowField_NMRProbe\1_Coils\12_PrePol_Coil\112_FEM_Simulation\1122_finalCoil\polarization_coil_final.ans';    % Path to your FEMM .ans file
outputFile = 'FEM_Export.mat';
stpsize = 1;
xRange = 0:stpsize:20;             % in mm
yRange = -20:stpsize:20;           % in mm
% ============================================================

% Start FEMM (if not already open)
openfemm;
opendocument(femmFile);

% Switch to post-processor mode
% mi_close;                    % Close any pre-processor windows
% opendocument(femmFile);      % Open results again if needed
mo_showdensityplot(0,0,1,0,'bmag');  % Optional visualization

% Prepare output data
B = [];

% --- Loop through grid points ---
fprintf('Reading field data from FEMM...\n');
for xi = 1:1:length(xRange)
    for yi = 1:1:length(yRange)

        xPos = xRange(xi);
        yPos = yRange(yi);   


        % Get magnetic field (Bx, By), flux density magnitude, etc.
        vals = mo_getpointvalues(xPos, yPos);
        % vals = [A, Bx, By, |B|, Hx, Hy, |H|, Je, Js, A_re, A_im]
        Bx = vals(2);
        By = vals(3);
        Babs = sqrt(Bx^2 + By^2);
        
        % Store results in table-like array
        B = [B; xPos, yPos, Bx, By, Babs];
    end
end

% Close FEMM
mo_close;
closefemm;


xPos = B(:,1);
yPos = B(:,2);
Bx = B(:,3);
By = B(:,4);
Babs = B(:,5);

numX = numel(xRange);
numY = numel(yRange);

xPos = reshape(xPos,[numY,numX]);
yPos = reshape(yPos,[numY,numX]);
Bx = reshape(Bx,[numY,numX]);
By = reshape(By,[numY,numX]);
Babs = reshape(Babs,[numY,numX]);


Data.xPos=xPos;
Data.yPos = yPos;
Data.Bx=Bx;
Data.By=By;
Data.Babs=Babs;

Data.B = B;
Data.order={'x(mm)','y(mm)','Bx(T)','By(T)','Babs(T)'};

save(outputFile,"Data");