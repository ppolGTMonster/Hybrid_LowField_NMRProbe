function [time_data,text_data] = importLabViewData(path)
%opens and reads binary data with text-file parameters saved from labview

textpath = strrep(path,'.bin','.txt'); % gets/creates filepath of *.txt-file from selected *.bin-file
textpath = erase(textpath, "_saTD");
delimiter = '\t'; % set delimiter for reading the *.txt-file
formatSpec = '%s%s'; % format for each line of text in *.txt file
fileID = fopen(textpath,'r'); %open *.txt-file.
dataArray = textscan(fileID, formatSpec, 'Delimiter', delimiter,  'ReturnOnError', false); % Read columns of data according to format and save in array from *.txt-file
fclose(fileID); % close the *.txt file
text_data = [dataArray{1:end}]; % create text output variable

% reformatting
%delete rows without entry in second column (text)
row_has_empty = any(cellfun(@isempty, text_data), 2);  %find them
text_data(row_has_empty,:) = [];   %delete them
text_data2 = cellfun(@(x)str2double(x),text_data(:,2),'UniformOutput',false); % convert second column to numeric
%skip conversion to numeric for rows with strings
row_has_string = any(cellfun(@isnan, text_data2), 2);  %find them
text_data2(row_has_string) = text_data(row_has_string,2); %replace them with original value
text_data(:,2) = text_data2;
text_data = cell2struct(text_data(:,2:end),matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(text_data(:,1))), 1 ); % generate structure from cell. make valid names, then make unique names, then convert to struct

text_data.Fs = text_data.SampleRate;
text_data.NumEchos = 0;
text_data.t_echo_2 = 0;
text_data.t_B1wait_ms_ = 1;
text_data.alt = 0;
text_data.swSteps = 1;
text_data.frequency = 500000;

clearvars filename delimiter formatSpec fileID dataArray ans row_has_empty row_has_string text_data2; % clear temporary variables

% load and read data from binary file
%find parameters to calculate output size
NoSamples = text_data.NumberOfSamples;
if isfield(text_data, 'swSteps') == 1
    NoSteps1 = text_data.swSteps;
elseif isfield(text_data, 'NumSteps') == 1
    NoSteps1 = text_data.NumSteps;
end
if isfield(text_data, 'NumSteps2') == 1
    NoSteps2 = text_data.NumSteps2;
else
    NoSteps2 = 1;
end
if isfield(text_data, 'NOfEchos') == 1
    NoEchos = text_data.NOfEchos;
else
    NoEchos = 1;
end
if isfield(text_data, 'Sweep variable') == 1
    if text_data.SweepVariable == 'none'
        text_data.swSteps = 1;
    end
end


text_data.Averages = 1;

output_size = NoSamples*text_data.Averages;
fid = fopen(path,'r','ieee-be'); % Open the binary file
data_pre = fread(fid,output_size*2,'double',0,'b');

if length(data_pre) == output_size*2
    time_data = data_pre(1:2:end) + 1i*data_pre(2:2:end);
else
    time_data = data_pre;
end

fclose(fid); % close binary file after use

end