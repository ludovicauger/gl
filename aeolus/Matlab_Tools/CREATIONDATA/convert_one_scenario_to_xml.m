% to run the conversion using this script give the following commands:
%
% startup matlab in this directory
% convert_one_scenario_to_xml
%

DefinePaths

mieflag = 'all';
%mieflag = 'cloud';
%mieflag = 'none';

% take all defined scenes
%scene = 'LiteScene_A_and_EcmwfColloc_3.6km';
%scene = 'RadioSonde_and_RMA'
scene = 'AllZeros'
scene = 'Calipso_Segment2_and_EcmwfColloc'

fprintf(1,'%s[%s]\n','converting scene: ',scene);
scenarioPath = fullfile(DataPath,scene);
fprintf(1,'%s = %s\n','scenarioPath',scenarioPath);
%[startTimeKnmi,nbProfile] = ...
    ConvertTxtScenarioToXML(scene,scenarioPath,mieflag);

removemissing='true';
%removemissing='false';
[startTimeKnmi,nbProfile] = ...
   ConvertTxtScenarioToXML(scene,scenarioPath,mieflag,removemissing);
