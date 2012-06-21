% l1b_ReadBinaryData : Reader for binary L1B data
% 
% l1bData = l1b_ReadBinaryData(handles,flags) 
% is a structure containing the Data Sets (selected by the variable flags )
% of the L1B data file found in the directory $L1BP/working/JobOrderName 
% 
% handles is a structure containing the path for L1B simulator and the name
% of the scenario : 
% handles.Path_L1_processor = '/home/denneuli/SIMULATORS/l1b1.3';
% handles.JobOrderName = 'testL2A_CrossTalk';
% 
% Examples : 
% l1bData = l1b_ReadBinaryData(handles,'ALL') will read all the Data Set.
% l1bData = ReadL1BData(handles,'Geo_ADS') will read only the
%                           Geolocation Data Set
% l1bData = l1b_ReadBinaryData(handles,'US_DSR','WV_DSR') will read the Useful
% Signal Data Set and the Wind Velocity Data Set
%  
% Flags can take the values : 
% 'Geo_ADS','PCD_ADS','GWD_ADS','Meas_ADS','CCD_GADS','US_DSR','WV_DSR',
% 'ALL' 
% 
% If no field JobOrderName is found in the structure handles, the program 
% will open a dialog box to select a file
%

 
% HISTORY
% 
% 20 Dec 2005   M-L Denneulin       Original code
% 23 Jan 2006   M-L Denneulin       Modification of format for several ADSR to be compliant with the DLR
%                                   version 1.2 of the L1B processor      
% Nov 2006      M-L Denneulin       Modify the structure of the program to
%                                   be able to read only a part of the file
%                                   Modification of format to be compliant
%                                   with the IODD of the L1 processor v1.04
%                                   (ADM-IC-52-1666-3.1 du 30 Oct 2006)
% 15 Nov 2006   M-L Denneulin       Correction of a bug in Ground Wind Detection ADS    
% 30 Nov 2006   D Tan               Post-FAT PCD_ADS and Meas_ADS.
% 18 Dec 2006   D Tan               Reduce NumFrequencySteps from 60 to 40

function [l1bData, handles] = l1b_ReadBinaryData(handles,varargin);

SimPathL1b = handles.Path_L1_processor;

% Initialize structure
l1bData = [];

if ~isfield(handles,'JobOrderName'),
    tmp = pwd;
    cd(fullfile(SimPathL1b,'working'));
    [filename,filepath] = uigetfile({'*_1B_*.DBL'},'Select a file...');
    drawnow;
    cd(tmp);
    if isequal(filename,0) | isequal(filepath,0),
        fprintf('no file selected\n');
        return;
    end
    pathcell= strread(filepath,'%s','delimiter','/');
    scenario = pathcell{end};
    handles.JobOrderName = scenario;
else
    filepath = fullfile(SimPathL1b,'working',handles.JobOrderName);
    scenario = handles.JobOrderName;
end

l1bFile = dir(fullfile(filepath,'*_1B_*.DBL'));
filename = l1bFile(1).name;

% List all the L1B file in the directory $L1BP/working/JobOrderName
%l1bFile = dir(fullfile(SimPathL1b,'working',JobOrderName,'*_1B_*.DBL'));
%l1bDataFile = l1bFile(1).name

    
%  Open the selected L1B data file in mode 'read' ('r') and 'big endian ordering' ('b')
fid = fopen(fullfile(filepath,filename),'r','b');

if fid==-1,
%     [filename, filepath] = uigetfile({'*_1B_*.DBL'},'Select A file...',fullfile(SimPathL1b,'working'));
%     fid = fopen(fullfile(filepath, filename));
%     if fid==-1,
        fprintf('Error : cannot open selected file\n');
        return;
%     end
end

fprintf('Read L1B data ');
fprintf('Scenario : %s\n',scenario);
fprintf('File : %s\n\n', filename);

% read MPH and SPH
nbByteMPH = 1247;
MPH = fread(fid, nbByteMPH, '*char');
nbByteSPH = str2num(MPH(1114:1124)');
if nbByteSPH~=6005,
    fprintf('Error when reading MPH\n');
    return;
end
SPH = fread(fid, nbByteSPH, '*char');

SPH1=SPH(1:1685);
DSD=SPH(1686:end);
Nmax = str2num(SPH1(351:361)');
nbDSR = str2num(DSD(198:208)');
for k = 1:15,
    DSD_DS=DSD([1:288]+(k-1)*288);
    nbDSR(k)=str2num(DSD_DS(198:208)');
    DS_Offset(k) = str2num(DSD_DS(134:154)');
end

fprintf('Number of BRC : %03d \n',nbDSR(1));
fprintf('Number of Measurements per BRC : %03d\n', Nmax);
% Save the number of measurement and number of DSR for future uses.
l1bData.Nmax =  Nmax;
l1bData.nbDSR = nbDSR;


for i=1:length(varargin),
    DSR_to_read = varargin{i};
    switch DSR_to_read
        case 'Geo_ADS'
            fprintf('Read Geolocation Annotation Data Set\n');
            [status,Geolocation_ADS] = l1b_Read_Geo_DSR(fid,nbDSR(1),Nmax,DS_Offset(1));
            if status==0,
                l1bData.Geolocation_ADS = Geolocation_ADS;
            end
        
        case 'PCD_ADS'
            fprintf('Read Product Confidence ADS \n');
            [status,Product_Confidence_Data_ADS] = l1b_Read_PCD_ADS(fid,nbDSR(2), Nmax, DS_Offset(2));
            if status==0,
                l1bData.Product_Confidence_Data_ADS = Product_Confidence_Data_ADS;
            end
        
        case 'GWD_ADS'
            fprintf('Read Ground Wind Detection ADS\n')
            [status,Ground_Wind_Detection_ADS] = l1b_Read_GWD_ADS(fid,nbDSR(3),Nmax, DS_Offset(3));
            if status==0,
                l1bData.Ground_Wind_Detection_ADS = Ground_Wind_Detection_ADS;
            end
        
        case 'Meas_ADS'
            fprintf('Read Measurement ADS\n')
            [status,Measurement_ADS] = l1b_Read_Meas_ADS(fid,nbDSR(4),Nmax, DS_Offset(4));
            if status==0,
                l1bData.Measurement_ADS = Measurement_ADS;
            end
        
        case 'CCD_GADS'
            fprintf('Read Calibration and Characterisation GADS\n')
            [status,Calibration_Char_Data_GADS] = l1b_Read_CCD_ADS(fid, DS_Offset(5));
            if status==0,
                l1bData.Calibration_Char_Data_GADS = Calibration_Char_Data_GADS;
            end
        
        case 'US_MDS'
            fprintf('Read Useful Signal MDS \n')   
            [status,Useful_Signal_MDS] = l1b_Read_US_MDS(fid,nbDSR(6),Nmax, DS_Offset(6));
            if status==0,
                l1bData.Useful_Signal_MDS = Useful_Signal_MDS;
            end
        
        case 'WV_MDS'
            fprintf('Read Wind Velocity MDS \n');
            [status,Wind_Velocity_MDS] = l1b_Read_WV_ADS(fid,nbDSR(7),Nmax,DS_Offset(7));
            if status==0,
                l1bData.Wind_Velocity_MDS = Wind_Velocity_MDS;
            end
        
        case 'ALL'
            fprintf('Read Geolocation Annotation Data Set\n');
            [status,Geolocation_ADS] = l1b_Read_Geo_DSR(fid,nbDSR(1),Nmax,DS_Offset(1));
            if status==0,
                l1bData.Geolocation_ADS = Geolocation_ADS;
            end
            
            fprintf('Read Product Confidence ADS \n');
            [status,Product_Confidence_Data_ADS] = l1b_Read_PCD_ADS(fid,nbDSR(2), Nmax, DS_Offset(2));
            if status==0,
                l1bData.Product_Confidence_Data_ADS = Product_Confidence_Data_ADS;
            end
            
            fprintf('Read Ground Wind Detection ADS\n')
            [status,Ground_Wind_Detection_ADS] = l1b_Read_GWD_ADS(fid,nbDSR(3),Nmax, DS_Offset(3));
            if status==0,
                l1bData.Ground_Wind_Detection_ADS = Ground_Wind_Detection_ADS;
            end
            
            fprintf('Read Measurement AD\nS')
            [status,Measurement_ADS] = l1b_Read_Meas_ADS(fid,nbDSR(4),Nmax, DS_Offset(4));
            if status==0,
                l1bData.Measurement_ADS = Measurement_ADS;
            end
            
            fprintf('Read Calibration and Characterisation GADS\n')
            [status,Calibration_Char_Data_GADS] = l1b_Read_CCD_ADS(fid, DS_Offset(5));
            if status==0,
                l1bData.Calibration_Char_Data_GADS = Calibration_Char_Data_GADS;
            end
            
            fprintf('Read Useful Signal MDS \n')   
            [status,Useful_Signal_MDS] = l1b_Read_US_MDS(fid,nbDSR(6),Nmax, DS_Offset(6));
            if status==0,
                l1bData.Useful_Signal_MDS = Useful_Signal_MDS;
            end
            
            fprintf('Read Wind Velocity MDS \n');
            [status,Wind_Velocity_MDS] = l1b_Read_WV_ADS(fid,nbDSR(7),Nmax,DS_Offset(7));
            if status==0,
                l1bData.Wind_Velocity_MDS = Wind_Velocity_MDS;
            end
            
            
        otherwise
            fprintf('No DSR read');
    end
end

fclose (fid);
end % function


function [status,Geolocation_ADS] = l1b_Read_Geo_DSR(fid,nbDSR_Geo,Nmax, DS_Offset_Geo)

Geolocation_ADS = [];

status = fseek(fid,DS_Offset_Geo, 'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_Geo,
    Geolocation_ADS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Geolocation_ADS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    % OBSERVATION AOCS
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Observation_Centroid_Time = fread(fid, 3,'*int32');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.X_Position = fread(fid, 1,'*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Y_Position = fread(fid, 1,'*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Z_Position = fread(fid, 1,'*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.X_Velocity = fread(fid, 1, '*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Y_velocity = fread(fid, 1, '*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Z_velocity = fread(fid, 1, '*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Roll_Angle = fread(fid, 1, '*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Pitch_Angle = fread(fid, 1, '*float64');
    Geolocation_ADS.DSR(idsr).Observation_AOCS.Yaw_Angle = fread(fid, 1, '*float64');
    %spare
    fseek(fid,8,'cof');
    % LIST OF MEASUREMENT AOCS
    for imeas = 1:Nmax,
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Measurement_Centroid_Time(1) = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Measurement_Centroid_Time(2:3) = fread(fid, 2,'*uint32');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).X_Position = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Y_Position = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Z_Position = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).X_Velocity = fread(fid, 1, '*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Y_Velocity = fread(fid, 1, '*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Z_Velocity = fread(fid, 1, '*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Roll_Angle = fread(fid, 1, '*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Pitch_Angle = fread(fid, 1, '*float64');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_AOCSs.Measurement_AOCS(imeas).Yaw_Angle = fread(fid, 1, '*float64');
        fseek(fid, 8, 'cof');
    end

    % OBSERVATION GEOLOCATION
    %	Observation Mie Geolocation
    for ibin = 1:25,
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Longitude_of_Height_Bin = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Latitude_of_Height_Bin = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Altitude_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Topocentric_Azimuth_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Topocentric_Elevation_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Target_to_Sun_Visibility_Flag = fread(fid, 1,'*int16');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Mie_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Satellite_Range_of_Height_Bin = fread(fid, 1, '*float64');
    end
    % Observation Rayleigh Geolocation
    for ibin = 1:25,
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Longitude_of_Height_Bin = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Latitude_of_Height_Bin = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Altitude_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Topocentric_Azimuth_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Topocentric_Elevation_of_Height_Bin = fread(fid, 1,'*float64');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Target_to_Sun_Visibility_Flag = fread(fid, 1,'*int16');
        Geolocation_ADS.DSR(idsr).Observation_Geolocation.Observation_Rayleigh_Geolocation.List_of_Observation_Geolocation_of_Height_Bins.Observation_Geolocation_of_Height_Bin(ibin).Satellite_Range_of_Height_Bin = fread(fid, 1, '*float64');
    end
    % Geolocation of DEM intersection
    Geolocation_ADS.DSR(idsr).Observation_Geolocation.Geolocation_of_DEM_Intersection.Latitude_of_DEM_Intersection = fread(fid, 1,'*int32');
    Geolocation_ADS.DSR(idsr).Observation_Geolocation.Geolocation_of_DEM_Intersection.Longitude_of_DEM_Intersection = fread(fid, 1,'*int32');
    Geolocation_ADS.DSR(idsr).Observation_Geolocation.Geolocation_of_DEM_Intersection.Altitude_of_DEM_Intersection = fread(fid, 1,'*float64');

    % Los Velocity
    Geolocation_ADS.DSR(idsr).Observation_Geolocation.Line_of_Sight_Velocity = fread(fid, 1,'*float64');
    %spare3 = fread(fid, 64, '*ubit1');

    % Geoid separation
    Geolocation_ADS.DSR(idsr).Observation_Geolocation.Geoid_Separation = fread(fid, 1, '*float64');
    fseek(fid,8,'cof');


    % LIST OF MEASUREMENT GEOLOCATION
    for imeas = 1:Nmax,
        % Measurement Mie Geolocation
        for ibin = 1:25,
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Mie_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Longitude_of_Height_Bin = fread(fid, 1,'*int32');
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Mie_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Latitude_of_Height_Bin = fread(fid, 1,'*int32');
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Mie_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Altitude_of_Height_Bin = fread(fid, 1,'*float64');
        end
        % Measurement Rayleigh Geolocation
        for ibin = 1:25,
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Rayleigh_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Longitude_of_Height_Bin = fread(fid, 1,'*int32');
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Rayleigh_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Latitude_of_Height_Bin = fread(fid, 1,'*int32');
            Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Rayleigh_Geolocation.List_of_Geolocation_Height_Bins.Geolocation_Height_Bin(ibin).Altitude_of_Height_Bin = fread(fid, 1,'*float64');
        end
        % Geolocation of DEM intersection
        Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Geolocation_of_DEM_Intersection.Latitude_DEM_Intersection = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Geolocation_of_DEM_Intersection.Longitude_DEM_Intersection = fread(fid, 1,'*int32');
        Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Geolocation_of_DEM_Intersection.Altitude_DEM_Intersection = fread(fid, 1,'*float64');
        %Geolocation_ADS.DSR(idsr).MeasGeolocation(imeas).DemGeolocation.TopoAzDemIntersec = fread(fid, 1,'*float64');
        %Geolocation_ADS.DSR(idsr).MeasGeolocation(imeas).DemGeolocation.TopoElevDemIntersec = fread(fid, 1,'*float64');

        % AOCS Los Velocity
        Geolocation_ADS.DSR(idsr).List_of_Measurement_Geolocations.Measurement_Geolocation(imeas).Line_of_Sight_Velocity = fread(fid, 1,'*float64');
        fseek(fid,8,'cof');

    end

end % for idsr
end % function


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%% Product Confidence %%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [status,Product_Confidence_Data_ADS] = l1b_Read_PCD_ADS(fid,nbDSR_PCD,Nmax, DS_Offset_PCD)

Product_Confidence_Data_ADS = [];

status = fseek(fid,DS_Offset_PCD,'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_PCD,
    
    Product_Confidence_Data_ADS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    Product_Confidence_Data_ADS.DSR(idsr).N = fread(fid, 1, '*uint16');
    Product_Confidence_Data_ADS.DSR(idsr).P = fread(fid, 1, '*uint16');
    %spare
    fseek(fid, 8,'cof');

    % OBSERVATION PCD
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Measurement_Laser_Freq_Unlocked = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Reference_Pulse_Laser_Freq_Unlocked = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Sat_Not_on_Target_Measurements = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Corrupt_Mie_Measurements = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Corrupt_Rayleigh_Measurements = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Corrupt_Mie_Reference_Pulses = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Corrupt_Rayleigh_Reference_Pulses = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Avg_Laser_Frequency_Offset = fread(fid, 1,'*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Avg_UV_Energy = fread(fid, 1,'*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Laser_Frequency_Offset_Std_Dev = fread(fid, 1,'*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.UV_Energy_Std_Dev = fread(fid, 1,'*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Invalid_Mie_Peak = fread(fid, 1,'*int32');


    %    List of Observation Alt Bin PCD
    for ibin = 1:25,
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).ErrorQuantifier.ErrorQuantifierMie = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).ErrorQuantifier.ErrorQuantifierRay = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).ErrorQuantifier.ErrorQuantifierRayA = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).ErrorQuantifier.ErrorQuantifierRayB = fread(fid, 1,'*float64');

        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Wind_Velocity_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Rayleigh_Wind_Velocity_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Useful_Signal_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Rayleigh_Useful_Signal_Channel_A_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Rayleigh_Useful_Signal_Channel_B_Std_Dev = fread(fid, 1,'*float64');
        % Mie core Characteristic
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.PeakPosition = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.FWHM = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Amplitude = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Offset = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.ErrorFlag = fread(fid, 1, '*uint8');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.ResidualError = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.NumIterations = fread(fid, 1, '*uint8');


        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Scattering_Ratio_Mie = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Mie_Signal_to_Noise_Ratio = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Rayleigh_Signal_to_Noise_Ratio_Channel_A = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.List_of_Observation_Alt_Bin_PCDs.Observation_Alt_Bin_PCD(ibin).Rayleigh_Signal_to_Noise_Ratio_Channel_B = fread(fid, 1, '*float64');
    end % for ibin

    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Mie_Invalid_Measurements = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Mie_Invalid_Reference_Pulse = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Rayleigh_Invalid_Measurements = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Num_Rayleigh_Invalid_Reference_Pulse = fread(fid, 1,'*int32');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Mie_Mean_Emitted_Frequency = fread(fid, 1, '*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Mie_Emitted_Frequency_Std_Dev = fread(fid, 1, '*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Ray_Mean_Emitted_Frequency = fread(fid, 1, '*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.Ray_Emitted_Frequency_Std_Dev = fread(fid, 1, '*float64');
    Product_Confidence_Data_ADS.DSR(idsr).Observation_PCD.MultiMode_Ratio_Quality_Flag = fread(fid,1 ,'*uint8');          %l1b 1.04
    %spare
    fseek(fid,4,'cof');

    % LIST OF MEASUREMENT PCD
    for imeas = 1:Nmax,
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Num_Mie_Invalid_Reference_Pulse = fread(fid, 1,'*int32');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Num_Rayleigh_Invalid_Reference_Pulse = fread(fid, 1,'*int32');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Avg_Laser_Frequency_Offset  = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Avg_UV_Energy = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Laser_Frequency_Offset_Std_Dev = fread(fid, 1, '*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).UV_Energy_Std_Dev = fread(fid, 1, '*float64');
        
        % List of Measurement ALtitude bins PCD
        for ibin = 1:25,
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Measurement_Invalid = fread(fid, 1,'*uint8');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Rayleigh_Measurement_Invalid = fread(fid, 1,'*uint8');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Invalid_Peak_Mie = fread(fid, 1,'*uint8');

            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Peak_Position = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.FWHM = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Amplitude = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Offset = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Error_Flag = fread(fid, 1, '*uint8');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Residual_Error = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Core_Characteristic.Num_Iterations = fread(fid, 1, '*uint8');

            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Scattering_Ratio_Mie = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Mie_Signal_to_Noise_Ratio = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Rayleigh_Signal_to_Noise_Ratio_Channel_A = fread(fid, 1, '*float64');
            Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).List_of_Meas_Alt_Bin_PCDs.Meas_Alt_Bin_PCD(ibin).Rayleigh_Signal_to_Noise_Ratio_Channel_B = fread(fid, 1, '*float64');
        end

        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Velocity_of_Attitude_Uncertainty_Error = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Mie_Mean_Emitted_Frequency = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Mie_Emitted_Frequency_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Reference_Pulse_FWHM = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Rayleigh_Mean_Emitted_Frequency = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).Rayleigh_Emitted_Frequency_Std_Dev = fread(fid, 1,'*float64');
        Product_Confidence_Data_ADS.DSR(idsr).List_of_Measurement_PCDs.Measurement_PCD(imeas).UV_Energy_Quality_Flag = fread(fid, 1, '*uint8');   % l1b v1.04
        %spare
        fseek(fid, 8,'cof');
    end % for Nmax
    %spare
    fseek(fid, 8,'cof');
end % for idsr
end % function


% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%% Ground Wind Detection ADS%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
function [status,Ground_Wind_Detection_ADS] = l1b_Read_GWD_ADS(fid,nbDSR_GWD,Nmax, DS_Offset_GWD)

Ground_Wind_Detection_ADS = [];

status = fseek(fid,DS_Offset_GWD,'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_GWD,
    ftell(fid)
    Ground_Wind_Detection_ADS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Ground_Wind_Detection_ADS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    Ground_Wind_Detection_ADS.DSR(idsr).Mie_Ground_Correction_Velocity = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Rayleigh_Ground_Correction_Velocity = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Updated_Mie_Ground_Correction_Velocity = fread(fid, 1,'*uint8');
    Ground_Wind_Detection_ADS.DSR(idsr).Updated_Rayleigh_Ground_Correction_Velocity = fread(fid, 1,'*uint8');
    Ground_Wind_Detection_ADS.DSR(idsr).Mie_Average_Ground_Wind_Bin_Altitude = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Ray_Average_Ground_Wind_Bin_Altitude = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Mie_Average_Ground_Wind_Bin_Thickness_Above_DEM = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Rayleigh_Average_Ground_Wind_Bin_Thickness_Above_DEM = fread(fid, 1 ,'*float64');

    % Validation criteria
    Ground_Wind_Detection_ADS.DSR(idsr).Validation_Criteria.Min_Num_Mie_Ground_Echo_Measurement_Bins = fread(fid, 1,'*uint8');
    Ground_Wind_Detection_ADS.DSR(idsr).Validation_Criteria.Min_Num_Rayleigh_Ground_Echo_Measurement_Bins = fread(fid, 1,'*uint8');
    Ground_Wind_Detection_ADS.DSR(idsr).Validation_Criteria.Num_Mie_Ground_Bins = fread(fid, 1,'*uint8');
    Ground_Wind_Detection_ADS.DSR(idsr).Validation_Criteria.Num_Rayleigh_Ground_Bins = fread(fid, 1,'*uint8');
    fseek(fid, 8, 'cof');

    % LIST OF MEASUREMENTS GROUND WIND DETECTIONS
    for imeas = 1:Nmax,
        % Mie Measurement Ground Wind bin
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Mie_Measurement_Ground_Wind_Bin.Ground_Wind_Detected =...
            fread(fid, 1, '*uint8');
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Mie_Measurement_Ground_Wind_Bin.Ground_Bin_Number =...
            fread(fid, 1, '*uint8');
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Mie_Measurement_Ground_Wind_Bin.Ground_Bin_Thickness_Above_DEM =...
            fread(fid, 1 ,'*float64');
        % Rayleigh Measurement Ground Wind bin
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Rayleigh_Measurement_Ground_Wind_Bin.Ground_Wind_Detected =...
            fread(fid, 1, '*uint8');
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Rayleigh_Measurement_Ground_Wind_Bin.Ground_Bin_Number =...
            fread(fid, 1, '*uint8');
        Ground_Wind_Detection_ADS.DSR(idsr).List_of_Measurement_Ground_Wind_Detections.Measurement_Ground_Wind_Detections(imeas).Rayleigh_Measurement_Ground_Wind_Bin.Ground_Bin_Thickness_Above_DEM =...
            fread(fid, 1 ,'*float64');
    end %for imeas

    Ground_Wind_Detection_ADS.DSR(idsr).Mie_Ground_Correction_Weighting_Factor = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Rayleigh_Ground_Correction_Weighting_Factor = fread(fid, 1 ,'*float64');
    Ground_Wind_Detection_ADS.DSR(idsr).Mie_Channel_Total_Zero_Wind_Correction = fread(fid, 1,'*int32');                   %l1b 1.04
    Ground_Wind_Detection_ADS.DSR(idsr).Rayleigh_Channel_Total_Zero_Wind_Correction = fread(fid, 1,'*int32');              %l1b 1.04
    Ground_Wind_Detection_ADS.DSR(idsr).HBE_Mie_Ground_Correction_Velocity = fread(fid, 1,'*float64');                     %l1b 1.04
    Ground_Wind_Detection_ADS.DSR(idsr).HBE_Rayleigh_Ground_Correction_Velocity = fread(fid, 1,'*float64');                %l1b 1.04
    %spare
    fseek(fid, 16, 'cof');
end % for idsr
end % function

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%% Measurement ADS %%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [status,Measurement_ADS] = l1b_Read_Meas_ADS(fid,nbDSR_Meas,Nmax, DS_Offset_Meas)

Measurement_ADS = [];

status = fseek(fid,DS_Offset_Meas,'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_Meas,
    Measurement_ADS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Measurement_ADS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    Measurement_ADS.DSR(idsr).Num_of_Reference_Pulses = fread(fid, 1, '*uint32');
    %spare
    fseek(fid,4,'cof');
    % LIST OF MIE REFERENCE PULSES
    for imeas = 1:Nmax,
        Measurement_ADS.DSR(idsr).List_of_Mie_Reference_Pulse.Mie_Reference_Pulse(imeas).col = fread(fid, 20, '*uint16');
    end
    % LIST OF RAYLEIGH REFERENCE PULSES CHANNEL A
    for imeas=1:Nmax,
        Measurement_ADS.DSR(idsr).List_of_Rayleigh_Reference_Pulse_A.Rayleigh_Reference_Pulse_A(imeas).col = fread(fid, 1,'*float64');
    end
    % LIST OF RAYLEIGH REFERENCE PULSES CHANNEL B
    for imeas=1:Nmax,
        Measurement_ADS.DSR(idsr).List_of_Rayleigh_Reference_Pulse_B.Rayleigh_Reference_Pulse_B(imeas).data = fread(fid, 1,'*float64');
    end
    % MIE MEASUREMENT DATA
    for imeas=1:Nmax,
        Measurement_ADS.DSR(idsr).List_of_Mie_Measurement_Data.Mie_Measurement_Data(imeas).data = fread(fid, [20,25], '*uint16');
    end
    % MIE TIME DELAYS
    for ibin=1:24,
        Measurement_ADS.DSR(idsr).Mie_Time_Delays.List_of_Bin_Layer_Integration_Time.Bin_Layer_Integration_Time(ibin).time = fread(fid, 1, '*int32');
    end
    Measurement_ADS.DSR(idsr).Mie_Time_Delays.Background_Integration_Time = fread(fid, 1, '*int32');

    % RAYLEIGH TIME DELAYS
    for ibin=1:24,
        Measurement_ADS.DSR(idsr).Rayleigh_Time_Delays.List_of_Bin_Layers_Integration_Time.Bin_Layers_Integration_Time(ibin).time = fread(fid, 1, '*int32');
    end
    Measurement_ADS.DSR(idsr).Rayleigh_Time_Delays.Background_Integration_Time = fread(fid, 1, '*int32');

    % LIST OF MEASUREMENT VALIDITY INDICATOR
    for imeas = 1:Nmax,
        Measurement_ADS.DSR(idsr).List_of_Measurement_Validity_Indicators.Measurement_Validity_Indicators(imeas).Measurement_Data_Present = fread(fid, 1, '*uint8');
        Measurement_ADS.DSR(idsr).List_of_Measurement_Validity_Indicators.Measurement_Validity_Indicators(imeas).Mie_Measurement_Sp_Valid = fread(fid, 1, '*uint8');
        Measurement_ADS.DSR(idsr).List_of_Measurement_Validity_Indicators.Measurement_Validity_Indicators(imeas).Rayleigh_Measurement_Sp_Valid = fread(fid, 1, '*uint8');
        Measurement_ADS.DSR(idsr).List_of_Measurement_Validity_Indicators.Measurement_Validity_Indicators(imeas).Measurement_Laser_Freq_Locked = fread(fid, 1, '*uint8');
        Measurement_ADS.DSR(idsr).List_of_Measurement_Validity_Indicators.Measurement_Validity_Indicators(imeas).Spacecraft_Attitude_On_Target = fread(fid, 1, '*uint8');
    end

end %idsr

end % function
% 
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%% Calibration and Characterization GADS %%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [status,Calibration_Char_Data_GADS] = l1b_Read_CCD_ADS(fid, DS_Offset_CCD)

NumFrequencySteps=40;

Calibration_Char_Data_GADS = [];

status = fseek(fid,DS_Offset_CCD,'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

Calibration_Char_Data_GADS.MRC_First_Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
Calibration_Char_Data_GADS.MRC_First_Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
Calibration_Char_Data_GADS.MRC_Last_Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
Calibration_Char_Data_GADS.MRC_Last_Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
Calibration_Char_Data_GADS.RRC_First_Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
Calibration_Char_Data_GADS.RRC_First_Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
Calibration_Char_Data_GADS.RRC_Last_Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
Calibration_Char_Data_GADS.RRC_Last_Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
%%%%%%%% L1B CHARACTERIZATION DATA %%%%%%%%
%%%% Satellite Characterisation Data %%%%
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.Laser_Wavelength = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Mie_Error_Quantifier_K1 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Mie_Error_Quantifier_K2 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Mie_Error_Quantifier_K3 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Rayleigh_Error_Quantifier_Ka2 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Rayleigh_Error_Quantifier_Ka3 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Rayleigh_Error_Quantifier_Kb2 = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.ErrorQuantifiers.Rayleigh_Error_Quantifier_Kb3 = fread(fid, 1, '*float64');
for i=1:16,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.List_of_Tripod_Obscuration_Correction.Tripod_Obscuration_Correction(i).corr = fread(fid, 1, '*float64');
end
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.NF_Order = fread(fid,1, '*uint32');  %l1b 1.04
NFplus1 = Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.NF_Order + 1;
for i=1:NFplus1,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.List_of_Mie_Harmonic_Bias_Coefficient_A.Mie_Harmonic_Bias_Coefficient_A(i).Harmonic_Bias_Coefficient_A = fread(fid, 1, '*float64');
end
for i=1:NFplus1,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.List_of_Mie_Harmonic_Bias_Coefficient_B.Mie_Harmonic_Bias_Coefficient_B(i).Harmonic_Bias_Coefficient_B = fread(fid, 1, '*float64');
end
for i=1:NFplus1,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.List_of_Ray_Harmonic_Bias_Coefficient_A.Ray_Harmonic_Bias_Coefficient_A(i).Harmonic_Bias_Coefficient_A = fread(fid, 1, '*float64');
end
for i=1:NFplus1,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Satellite_Characterisation_Data.List_of_Ray_Harmonic_Bias_Coefficient_B.Ray_Harmonic_Bias_Coefficient_B(i).Harmonic_Bias_Coefficient_B = fread(fid, 1, '*float64');
end

%%%% Mie Response Calibration Data %%%%
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Calibration_Valid = fread(fid, 1, '*uint8');
%% List of mie frequency step results
for istep=1:NumFrequencySteps,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Offset = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Measurement_Response_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Reference_Pulse_Response_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Measurement_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Measurement_Error_Mie_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Reference_Pulse_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Reference_Pulse_Error_Mie_Response = fread(fid, 1, '*float64');
    % Frequency Step Data Statistics
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Valid_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Measurements_Usable = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Reference_Pulses_Usable = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Measurement_Laser_Freq_Unlocked = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Reference_Pulse_Laser_Freq_Unlocked = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Sat_Not_on_Target_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Corrupt_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.List_of_Mie_Frequency_Step_Results.Mie_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Corrupt_Reference_Pulses = fread(fid, 1, '*int32');
end
%% Mie Measurement Response Calibration
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Measurement_Response_Calibration.Measurement_Mean_Sensitivity = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Measurement_Response_Calibration.Measurement_Zero_Frequency = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Measurement_Response_Calibration.Measurement_Error_Mie_Response_Std_Dev = fread(fid, 1, '*float64');

%% Mie Reference Pulse Response Calibration
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Reference_Pulse_Response_Calibration.Reference_Pulse_Mean_Sensitivity = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Reference_Pulse_Response_Calibration.Reference_Pulse_Zero_Frequency = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Mie_Reference_Pulse_Response_Calibration.Reference_Pulse_Error_Mie_Response_Std_Dev = fread(fid, 1, '*float64');

%% Measurement Calibration Validity
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Measurement_Calibration_Validity.Mean_Sensitivity_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Measurement_Calibration_Validity.Error_Response_Std_Dev_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Measurement_Calibration_Validity.Zero_Freq_Response_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Measurement_Calibration_Validity.Data_Monotonic = fread(fid, 1, '*uint8');

%% Reference Pulse Calibration Validity
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Mean_Sensitivity_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Error_Response_Std_Dev_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Zero_Freq_Response_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Mie_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Data_Monotonic = fread(fid, 1, '*uint8');

%%%% Rayleigh Response Calibration Data %%%%
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Calibration_Valid = fread(fid, 1, '*uint8');
%% List of rayleigh frequency step results
for istep=1:NumFrequencySteps,
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Offset = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Measurment_Response_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Reference_Pulse_Response_Valid = fread(fid, 1, '*uint8');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Measurement_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Measurement_Error_Rayleigh_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Reference_Pulse_Response = fread(fid, 1, '*float64');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Reference_Pulse_Error_Rayleigh_Response = fread(fid, 1, '*float64');
    % Frequency Step Data Statistics
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Valid_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Measurements_Usable = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Reference_Pulses_Usable = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Measurement_Laser_Freq_Unlocked = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Reference_Pulse_Laser_Freq_Unlocked = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Sat_Not_on_Target_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Corrupt_Measurements = fread(fid, 1, '*int32');
    Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.List_of_Rayleigh_Frequency_Step_Results.Rayleigh_Frequency_Step_Result(istep).Frequency_Step_Data_Statistic.Num_Corrupt_Reference_Pulses = fread(fid, 1, '*int32');
end
%% Rayleigh Measurement Response Calibration
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Measurement_Response_Calibration.Measurement_Mean_Sensitivity = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Measurement_Response_Calibration.Measurement_Zero_Frequency = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Measurement_Response_Calibration.Measurement_Error_Rayleigh_Response_Std_Dev = fread(fid, 1, '*float64');

%% Rayleigh Reference Pulse Response Calibration
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Reference_Pulse_Response_Calibration.Reference_Pulse_Mean_Sensitivity = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Reference_Pulse_Response_Calibration.Reference_Pulse_Zero_Frequency = fread(fid, 1, '*float64');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Rayleigh_Reference_Pulse_Response_Calibration.Reference_Pulse_Error_Rayleigh_Response_Std_Dev = fread(fid, 1, '*float64');

%% Measurement Calibration Validity
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Measurement_Calibration_Validity.Mean_Sensitivity_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Measurement_Calibration_Validity.Error_Response_Std_Dev_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Measurement_Calibration_Validity.Zero_Freq_Response_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Measurement_Calibration_Validity.Data_Monotonic = fread(fid, 1, '*uint8');

%% Reference Pulse Calibration Validity
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Mean_Sensitivity_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Error_Response_Std_Dev_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Zero_Freq_Response_Valid = fread(fid, 1, '*uint8');
Calibration_Char_Data_GADS.L1B_Characterisation_Data.Rayleigh_Response_Calibration_Data.Reference_Pulse_Calibration_Validity.Data_Monotonic = fread(fid, 1, '*uint8');

end % function




% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%% Useful Signal MDS %%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [status,Useful_Signal_MDS] = l1b_Read_US_MDS(fid,nbDSR_US,Nmax, DS_Offset_US)

Useful_Signal_MDS = [];

status = fseek(fid, DS_Offset_US, 'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_US,
    Useful_Signal_MDS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Useful_Signal_MDS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    % Observation Useful Signals
    for ibin = 1:25,
        Useful_Signal_MDS.DSR(idsr).Observation_Useful_Signal.List_of_Mie_Altitude_Bin_Useful_Signal_Infos.Mie_Altitude_Bin_Useful_Signal_Info(ibin).Data_Quality_Flag = fread(fid, 8, '*ubit1');
        Useful_Signal_MDS.DSR(idsr).Observation_Useful_Signal.List_of_Mie_Altitude_Bin_Useful_Signal_Infos.Mie_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal = fread(fid, 1, '*float64');
    end %for index
    for ibin = 1:25,
        Useful_Signal_MDS.DSR(idsr).Observation_Useful_Signal.List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Data_Quality_Flag = fread(fid, 8, '*ubit1');
        Useful_Signal_MDS.DSR(idsr).Observation_Useful_Signal.List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal_Channel_A = fread(fid, 1, '*float64');
        Useful_Signal_MDS.DSR(idsr).Observation_Useful_Signal.List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal_Channel_B = fread(fid, 1, '*float64');
    end %for index

    % List of Measurement Useful Signals
    for imeas = 1: Nmax,
        for ibin = 1:25,
            Useful_Signal_MDS.DSR(idsr).List_of_Measurement_Useful_Signal.Measurement_Useful_Signal(imeas).List_of_Mie_Altitude_Bin_Useful_Signal_Infos.Mie_Altitude_Bin_Useful_Signal_Info(ibin).Data_Quality_Flag = fread(fid, 8, '*ubit1');
            Useful_Signal_MDS.DSR(idsr).List_of_Measurement_Useful_Signal.Measurement_Useful_Signal(imeas).List_of_Mie_Altitude_Bin_Useful_Signal_Infos.Mie_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal = fread(fid, 1, '*float64');
        end %for index
        for ibin = 1:25,
            Useful_Signal_MDS.DSR(idsr).List_of_Measurement_Useful_Signal.Measurement_Useful_Signal(imeas).List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Data_Quality_Flag = fread(fid, 8, '*ubit1');
            Useful_Signal_MDS.DSR(idsr).List_of_Measurement_Useful_Signal.Measurement_Useful_Signal(imeas).List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal_Channel_A = fread(fid, 1, '*float64');
            Useful_Signal_MDS.DSR(idsr).List_of_Measurement_Useful_Signal.Measurement_Useful_Signal(imeas).List_of_Rayleigh_Altitude_Bin_Useful_Signal_Infos.Rayleigh_Altitude_Bin_Useful_Signal_Info(ibin).Useful_Signal_Channel_B = fread(fid, 1, '*float64');
        end %for ibin
    end % for imeas

end %for idsr

end % function
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%% Wind Velocity MDS %%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function  [status,Wind_Velocity_MDS] = l1b_Read_WV_ADS(fid,nbDSR_WV,Nmax,DS_Offset_WV)

Wind_Velocity_MDS = [];

status = fseek(fid,DS_Offset_WV,'bof');
if status~=0,
    fprintf('Error while reading file\n');
    return;
end

for idsr = 1:nbDSR_WV,
    Wind_Velocity_MDS.DSR(idsr).Start_of_Observation_Time(1) = fread(fid, 1,'*int32');
    Wind_Velocity_MDS.DSR(idsr).Start_of_Observation_Time(2:3) = fread(fid, 2,'*uint32');
    Wind_Velocity_MDS.DSR(idsr).Line_of_Sight_Wind_Flag = fread(fid, 1,'*int8');

    %%%%%%%% Observation Wind Profile %%%%%%%%
    Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.Mie_Reference_Pulse_Quality_Flag = fread(fid, 8, '*ubit1');
    Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.Rayleigh_Reference_Pulse_Quality_Flag = fread(fid, 8, '*ubit1');

    % List of Mie Altitude Bin Wind
    for ibin = 1:24,
        Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.List_of_Mie_Altitude_Bin_Wind_Infos.Mie_Altitude_Bin_Wind_Info(ibin).Bin_Quality_Flag = fread(fid, 8, '*ubit1');
        Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.List_of_Mie_Altitude_Bin_Wind_Infos.Mie_Altitude_Bin_Wind_Info(ibin).Wind_Velocity = fread(fid, 1, '*float64');
    end

    % List of Rayleigh Bin Wind
    for ibin = 1:24,
        Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.List_of_Rayleigh_Altitude_Bin_Wind_Infos.Rayleigh_Altitude_Bin_Wind_Info(ibin).Bin_Quality_Flag = fread(fid, 8, '*ubit1');
        Wind_Velocity_MDS.DSR(idsr).Observation_Wind_Profile.List_of_Rayleigh_Altitude_Bin_Wind_Infos.Rayleigh_Altitude_Bin_Wind_Info(ibin).Wind_Velocity = fread(fid, 1, '*float64');
    end

    %%%%%% List of Measurement Wind Profile %%%%%%%%%%
    for imeas = 1:Nmax,
        Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).Mie_Reference_Pulse_Quality_Flag = fread(fid, 8, '*ubit1');
        Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).Rayleigh_Reference_Pulse_Quality_Flag = fread(fid, 8, '*ubit1');

        % List of Mie Altitude Bin Wind Infos
        for ibin = 1:24,
            Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).List_of_Mie_Altitude_Bin_Wind_Infos.Mie_Altitude_Bin_Wind_Info(ibin).Bin_Quality_Flag = fread(fid, 8, '*ubit1');
            Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).List_of_Mie_Altitude_Bin_Wind_Infos.Mie_Altitude_Bin_Wind_Info(ibin).Wind_Velocity = fread(fid, 1, '*float64');
        end
        % List of Ray Altitude Bin Wind Infos
        for ibin = 1:24,
            Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).binQualityFlag(ibin).data = fread(fid, 8, '*ubit1');
            Wind_Velocity_MDS.DSR(idsr).List_of_Measurement_Wind_Profile.Measurement_Wind_Profile(imeas).List_of_Rayleigh_Altitude_Bin_Wind_Infos.Rayleigh_Altitude_Bin_Wind_Info(ibin).Wind_Velocity = fread(fid, 1, '*float64');
        end
    end

end %for idsr
end %function
% 

