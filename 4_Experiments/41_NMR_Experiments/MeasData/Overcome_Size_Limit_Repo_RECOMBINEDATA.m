%%%%%%%%%%
% Script to recombine the provided example data ('3mT_BpAmp_Exp34.mat') since Github limits the filesize of single elements
% This is not needed to replicate the experiments!
%%%%%%%%%%
clc; clear all;

folder = 'LowField\B0_3mT_Bp_Amp\';

files = dir([folder '*-R*.mat']);
numRows = size(files,1);

% Sort for rising number
rID = [];
for i=1:numRows    
    rID(end+1,:) = str2double(extractBetween(files(i).name,'R','.mat'));
end
[out,idx] = sort(rID);

loadName={};
for i=1:length(idx)
    
    id = idx(i);
    loadName{end+1} = [folder files(id).name];
end
loadName=loadName';


%% Load splitted Data
data = {};
for i = 1:numRows
    load(loadName{i});
    data = cat(1,data,rowData);
end

%% Save recombined data
save([folder '3mT_BpAmp_Exp34.mat'], 'data');