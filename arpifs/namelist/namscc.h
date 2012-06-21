!*    NAMELIST NAMSCC  - OBSERVATION SCREENING CONTROL PARAMETERS

!        HEIKKI JARVINEN     ECMWF     15/03/1996
!        ELISABETH GERARD    ECMWF     15/01/1999 (Modification)
!            SSM/I wind speed and total column water vapour 
!            have their own thinning parameter.

#ifdef DOC

!     NAME                        MEANING
!     ----                        -------

!     LSCDPR    SCREENING DIAGNOSTIC PRINTOUT (DEFAULT = .FALSE.)
!               - CONTROLS THE AMOUNT OF PRINTOUT IN SCREENING RUN
!     LSCRE4D     L    OBSERVATION SCREENING IN 4D-MODE (DEFAULT .F. = 3D-MODE)
!     LSIGL       L    USE SIGNIFICANT LEVEL DATA (R/S+PILOT) - NOT Z! (T)
!     LSUMUPTOVS  L    SUM UP 211 AND 212 TOVS TO 7 LAYERS (F)
!     LTARGDROP   L    RELAX BACKGROUND CHECK FOR TARGETED DROPSONDES
!     LFIRST      L    DO A FIRST GUESS CHECK

!     RFIND_AIREP- Average distance ( meters ) between AIREP obs
!     RMIND_TOV  - Minimum distance ( meters ) between TOVS obs
!     RFIND_TOV  - Average distance ( meters ) between TOVS obs
!     RMIND_SSMI - Minimum distance ( meters ) between SSMI obs
!     RMIND_SATOB - Minimum distance ( meters ) between SATOB obs
!     RFIND_SATOB - Average distance ( meters ) between SATOB obs
!     RFIND_SSMI_PWC - Average distance (meters) between SSMI obs 
!                      for total column water vapour
!     RFIND_SSMI_WSP - Average distance (meters) between SSMI obs 
!                      for wind speed
!     RMIND_RAD1C - Minimum distance ( meters ) between RAD1C obs
!     RFIND_RAD1C - Average distance ( meters ) between RAD1C obs
!     RFIND_AIREP - Average distance (degrees) between AIREP obs

#endif
NAMELIST/NAMSCC/&
&LSCDPR ,LSCRE4D, LSIGL, LSUMUPTOVS, LTARGDROP, LFIRST,&
&RMIND_TOV, RFIND_TOV, RMIND_SSMI, RFIND_SSMI_PWC,&
&RFIND_SSMI_WSP, RMIND_SATOB, RFIND_SATOB, RFIND_AIREP,&
&RMIND_SATAM, RFIND_SATAM ,&
&RMIND_SATOB, RFIND_SATOB, RFIND_AIREP ,&
&RMIND_RAD1C, RFIND_RAD1C

!     ------------------------------------------------------------------




