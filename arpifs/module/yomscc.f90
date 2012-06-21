MODULE YOMSCC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!*     YOMSCC - OBSERVATION SCREENING CONTROL PARAMETERS
!                     SETUP IN SUBROUTINE*SUOBS/NAMELIST*NAMSCC

!        HEIKKI JARVINEN   ECMWF     15/3/96


!     NAME      TYPE                  MEANING
!     ----      ----                  -------

!     LSCDPR      L    SCREENING DIAGNOSTIC PRINTOUT (DEFAULT = .FALSE.)
!                      - CONTROLS THE AMOUNT OF PRINTOUT IN SCREENING RUN
!     LSCRE4D     L    OBSERVATION SCREENING IN 4D-MODE (DEFAULT .F. = 3D-MODE)
!     LSRERUN     L    RE-RUNNING IFS WITH A SECOND-HAND CMA-FILE (F)
!     LSIGL       L    USE SIGNIFICANT LEVEL DATA (R/S AND PILOT), not Z! (T)
!     LSUMUPTOVS  L    SUM UP 211 AND 212 TOVS TO 7 LAYERS (F)

!     RFIND_AIREP- Average distance ( meters )  between AIREP obs
!     RMIND_TOV  - Minimum distance ( meters ) between TOVS obs
!     RFIND_TOV  - Average distance ( meters ) between TOVS obs
!     RMIND_SSMI - Minimum distance ( meters ) between SSMI obs
!     RFIND_SSMI - Average distance ( meters ) between SSMI obs
!     RMIND_SATOB - Minimum distance ( meters ) between SATOB obs
!     RFIND_SATOB - Average distance ( meters ) between SATOB obs


LOGICAL LSCDPR
LOGICAL LSCRE4D
LOGICAL LSRERUN
LOGICAL LSIGL
LOGICAL LSUMUPTOVS

REAL_B :: RFIND_AIREP
REAL_B :: RMIND_TOV
REAL_B :: RFIND_TOV
REAL_B :: RMIND_SSMI
REAL_B :: RFIND_SSMI
REAL_B :: RMIND_SATOB
REAL_B :: RFIND_SATOB

!-----------------------------------------------------------------------

END MODULE YOMSCC
