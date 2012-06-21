MODULE YOMSCC

#include "tsmbkind.h"

USE YOMTVRAD

IMPLICIT NONE

SAVE


!*     YOMSCC - OBSERVATION SCREENING CONTROL PARAMETERS
!                     SETUP IN SUBROUTINE*SUOBS/NAMELIST*NAMSCC

!        HEIKKI JARVINEN   ECMWF     15/3/96
!        ELISABETH GERARD  ECMWF     15/01/1999 (Modification)
!            SSM/I wind speed and total column water vapour
!            have their own thinning parameter.


!     NAME      TYPE                  MEANING
!     ----      ----                  -------

!     LSCDPR      L    SCREENING DIAGNOSTIC PRINTOUT (DEFAULT = .FALSE.)
!                      - CONTROLS THE AMOUNT OF PRINTOUT IN SCREENING RUN
!     LSCRE4D     L    OBSERVATION SCREENING IN 4D-MODE (DEFAULT .F. = 3D-MODE)
!     LSRERUN     L    RE-RUNNING IFS WITH A SECOND-HAND CMA-FILE (F)
!     LTARGDROP   L    RELAX BACKGROUND CHECK FOR TARGETED DROPSONDES

!     RMIND_TOV  - Minimum distance ( degrees ) between TOVS obs
!     RFIND_TOV  - Average distance ( degrees ) between TOVS obs
!     RMIND_SSMI - Minimum distance ( degrees ) between SSMI obs
!     RMIND_SATOB - Minimum distance ( degrees ) between SATOB obs
!     RFIND_SATOB - Average distance ( degrees ) between SATOB obs
!     RMIND_RAD1C  - Minimum distance (degrees) between RAD1C obs
!     RFIND_RAD1C  - Average distance (degrees) between RAD1C obs
!     RFIND_SSMI_PWC - Average distance (degrees) between SSMI obs 
!                      for total column water vapour
!     RFIND_SSMI_WSP - Average distance (degrees) between SSMI obs 
!                      for surface wind speed
!     RMIND_SATAM - Minimum distance (degrees) between SATAM obs
!     RFIND_SATAM - Average distance (degrees) between SATAM obs
!     RFIND_AIREP - Average distance (degrees) between AIREP obs
!     RMIND_SCATT_ERS - Minimum distance (degrees) between SCAT obs
!     RFIND_SCATT_ERS - Average distance (degrees) between SCAT obs
!     NTHINSCA    I    Thinning parameter for ERS scatterometer
!     FL_MAXSPEED - Maximum speed expected for aircrafts in km/hour
!                   (used to remove unrealistic AIREP reports)


LOGICAL LSCDPR
LOGICAL LSCRE4D
LOGICAL LSRERUN
LOGICAL LTARGDROP

REAL_B :: RMIND_TOV
REAL_B :: RFIND_TOV
REAL_B :: RMIND_RAD1C(0:MXSENSOR)
REAL_B :: RFIND_RAD1C(0:MXSENSOR)
REAL_B :: RMIND_SSMI
REAL_B :: RFIND_SSMI_PWC
REAL_B :: RFIND_SSMI_WSP
REAL_B :: RMIND_SATOB
REAL_B :: RFIND_SATOB
REAL_B :: RMIND_SATAM
REAL_B :: RFIND_SATAM
REAL_B :: RFIND_AIREP
REAL_B :: RMIND_SCATT_ERS
REAL_B :: RFIND_SCATT_ERS
REAL_B :: FL_MAXSPEED

INTEGER_M :: NTHINSCA

!-----------------------------------------------------------------------

END MODULE YOMSCC
