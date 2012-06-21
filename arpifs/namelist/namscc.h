!*    NAMELIST NAMSCC  - OBSERVATION SCREENING CONTROL PARAMETERS

!        HEIKKI JARVINEN     ECMWF     15/03/1996
!        ELISABETH GERARD    ECMWF     15/01/1999 (Modification)
!            SSM/I wind speed and total column water vapour 
!            have their own thinning parameter.


NAMELIST/NAMSCC/&
&LSCDPR ,LSCRE4D,  LTARGDROP, &
&RMIND_TOV, RFIND_TOV, RMIND_SSMI, RFIND_SSMI_PWC,&
&RFIND_SSMI_WSP, RMIND_SATOB, RFIND_SATOB, RFIND_AIREP,&
&RMIND_SATAM, RFIND_SATAM ,&
&RMIND_SATOB, RFIND_SATOB, RFIND_AIREP ,&
&RMIND_RAD1C, RFIND_RAD1C, FL_MAXSPEED ,&
&RMIND_SCATT_ERS, RFIND_SCATT_ERS, NTHINSCA

!     ------------------------------------------------------------------




