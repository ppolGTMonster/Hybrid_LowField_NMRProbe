function[meas_data,meas_info] = Import_FIDData(datapath, file_IDs, saveFlag)

global ADCSamples;

if strcmp(datapath(end),'\')==false
    datapath=[datapath '\'];
end

TD_data = '*.bin';

files = dir([datapath TD_data]);    % Import all .bin Data (in Labview .bin = Meas Data / .txt = Infos from Meas Setup) 
name_list = {files(:).name};       

meas_data= [];

list_loaded_IDs = [];

for i=1:length(name_list)
    
    [retVal, list_loaded_IDs] = help_CheckIfInFileID(name_list{i},list_loaded_IDs,file_IDs);
    
    if  retVal == true
        [meas_volt,meas_info] = importLabViewData([datapath name_list{i}]); % Change here the import function - if you have other style of data
        
        % Convert to usefull Array 
        numAcq = meas_info.Averages;
        matrixsize = [size(meas_volt,1)/numAcq numAcq];
        
        meas_volt = reshape(meas_volt,matrixsize);
        meas_data(:,end+1) = meas_volt;
        
        dS = 1/meas_info.SampleRate;
        time = (1:1:meas_info.NumberOfSamples)' *dS;
        
        meas_info.SampleTime = dS;
        meas_info.time = time;
        
        break;
    end
end




for i=1:length(name_list)  
    
    [retVal, list_loaded_IDs] = help_CheckIfInFileID(name_list{i},list_loaded_IDs,file_IDs);
    
    if  retVal == true
        [meas_volt,~] = importLabViewData([datapath name_list{i}]);
        
        % Convert to usefull Array 
        meas_volt = reshape(meas_volt,matrixsize);
        meas_data(:,end+1) = meas_volt;
  
    end     
end

end


function[retVal,list_loaded_IDs] = help_CheckIfInFileID(filename,list_loaded_IDs,file_IDs)

index = str2double(filename(1:3));

if ismember(index, file_IDs)
    if ~ismember(index,list_loaded_IDs)
        retVal=true;
        list_loaded_IDs(end+1 ) = index;
    else
        retVal = false;        
    end
    
else
    retVal = false;
end
end
