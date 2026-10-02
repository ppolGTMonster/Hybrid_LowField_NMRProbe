%%%%%%%%%%
% Script to split the provided example data ('3mT_BpAmp_Exp34.mat') since Github limits the filesize of single elements
% This is not needed to replicate the experiments!
%%%%%%%%%%

clc; clear all;

file = 'LowField\B0_3mT_Bp_Amp\3mT_BpAmp_Exp34-backup.mat';

load(file);

% Save as individual rows
for i = 1:size(data, 1)
    rowData = data(i, :);  % Extract row
    filename = [extractBefore(file,'-backup.mat') '-R' num2str(i) '.mat'];
    save(filename, 'rowData');  % Save rowData to file
end

