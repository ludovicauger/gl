%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       MATLAB CODE TO READ L2B PROCESSOR OUTPUTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% HISTORY
%
% 04/2006 P. Poli    Original code.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DOCUMENTATION
%
% The function ReadMPH decodes the string of characters
% making up the Main Product Header (MPH).
%
% The output is a structure containing the elements of 
% the MPH.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Matlab code starts here.
% [

function [MPH] = ReadMPH(MPH_chain)

MPH1=MPH_chain(1:1247);

% decode variables contained in SPH

MPH.Product=(MPH1(9+[1:62])');
MPH.Proc_Stage=(MPH1(84+[1:1])');
MPH.Ref_Doc=(MPH1(95+[1:23])');
%MPH.Spare_1
MPH.Acquisition_Station=(MPH1(182+[1:20])');
MPH.Proc_Center=(MPH1(217+[1:6])');
MPH.Proc_Time=(MPH1(236+[1:27])');
MPH.Software_Ver=(MPH1(279+[1:14])');
%MPH.Spare_2
MPH.Sensing_Start=(MPH1(351+[1:27])');
MPH.Sensing_Stop=(MPH1(394+[1:27])');
%MPH.Spare_3
MPH.Phase=(MPH1(470+[1:1])');
MPH.Cycle=str2num(MPH1(478+[1:4])');
MPH.Rel_Orbit=str2num(MPH1(493+[1:6])');
MPH.Abs_Orbit=str2num(MPH1(510+[1:6])');
MPH.State_Vector_Time=(MPH1(536+[1:27])');
MPH.Delta_UT1=str2num(MPH1(575+[1:8])');
MPH.X_Position=str2num(MPH1(598+[1:12])');
MPH.Y_Position=str2num(MPH1(625+[1:12])');
MPH.Z_Position=str2num(MPH1(652+[1:12])');
MPH.X_Velocity=str2num(MPH1(679+[1:12])');
MPH.Y_Velocity=str2num(MPH1(708+[1:12])');
MPH.Z_Velocity=str2num(MPH1(737+[1:12])');
MPH.Vector_Source=(MPH1(770+[1:2])');
%MPH.Spare_4
MPH.Utc_Sbt_Time=(MPH1(829+[1:27])');
MPH.Sat_Binary_Time=str2num(MPH1(874+[1:11])');
MPH.Clock_Step=str2num(MPH1(897+[1:11])');
%MPH.Spare_5
MPH.Leap_Utc=(MPH1(956+[1:27])');
MPH.Leap_Sign=str2num(MPH1(995+[1:4])');
MPH.Leap_Err=(MPH1(1009+[1:1])');
%MPH.Spare_6
MPH.Product_Err=(MPH1(1064+[1:1])');
MPH.Tot_Size=str2num(MPH1(1075+[1:21])');
MPH.Sph_Size=str2num(MPH1(1113+[1:11])');
MPH.Num_Dsd=str2num(MPH1(1140+[1:11])');
MPH.Dsd_Size=str2num(MPH1(1161+[1:11])');
MPH.Num_Data_Sets=str2num(MPH1(1194+[1:11])');
%MPH.Spare_7

% ]
% Matlab code ends here.

