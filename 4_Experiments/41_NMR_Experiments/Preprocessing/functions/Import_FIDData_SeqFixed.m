function[meas_data,meas_info] = Import_FIDData_SeqFixed(datapath,file_IDs,saveFlag,exceptID,ADC_StartTime)

meas_data = [];

for i=1:length(file_IDs)    
    file_IDs_temp = [file_IDs(i)];
    
    % try
        [meas_data_temp,meas_info_temp] = Import_FIDData(datapath, file_IDs_temp, saveFlag);       
        
        if any(exceptID==file_IDs(i))            
           %    meas_data_temp = meas_data_temp*NaN;   
        end        
        meas_data(:,end+1) = meas_data_temp;
        if i==1
             meas_info = meas_info_temp;        
        end 
    % catch
    %     disp(['     File ID ' num2str(file_IDs_temp) ' cannot be loadad']);        
    % end  

   
end

idx = findClosestIndex(meas_info.time,ADC_StartTime)-1;

meas_info.time = meas_info.time(idx:end);
meas_info.NumberOfSamples = length(meas_info.time);
meas_data = meas_data(idx:end);
end
