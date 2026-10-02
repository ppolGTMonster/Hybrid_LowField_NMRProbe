function[str] = loadFIDData(file,datapath,Gain)
% Load Data
[~,Gain]  = convertGain(Gain);
str.Gain = Gain;

load([datapath file]);
str.data=data;
end