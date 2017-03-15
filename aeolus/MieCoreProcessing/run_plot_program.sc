#!/usr/bin/env csh

PlotMieCoreAtmDBScanResult \
   -f MieCoreAtmDBScanResult_ALL_LITE_SCENES.dat \
   -var1 Windspeed_Error \
   -var2 SNR \
#   -gt ValFlag 0.5 \
   -gt SNR 8. 
#   -sr SNR 420. 450. \
#   -slt Windspeed_Error -20.


# -var2 LOS_Wind_shear
