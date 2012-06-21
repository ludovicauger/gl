SUBROUTINE SUBFGS

!**** *SUBFGS* - Routine to SUBSTRACT FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUBFGS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        F. RABIER  *ECMWF* (copied from ADDFGS)

!     Modifications.
!     --------------
!        Original : 94-06-24
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing
!        Modified : 97-11-13 JN.Thepaut - introducing NFD2D 
!        Modified : 97-05-23 L. Dragulanescu -- 3DVAR ALADIN
!        Modified : 98-07-06 E.Andersson- TOVS control variable

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NCNTVAR  ,LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMVRTL  , ONLY : L801TL
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ   ,LNPROJ
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2
USE YEMSP    , ONLY : SPA1     ,SP5A1
USE YOMVAR   , ONLY : LTOVSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVX5
USE YOMANCS  , ONLY : RMDI


IMPLICIT NONE


INTEGER_M :: ISTEP

!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE TRAJECTORY at initial time FROM THE SP3 ARRAYS
!           ------------------------------------------------------------

ISTEP = NSTEP
NSTEP=NSTART
IF (L801TL) THEN
  NSTEP = NSTART - NITNMI
ENDIF
CALL STEPO('B00000000')
NSTEP = ISTEP

!     3-D FIELDS

SPA3(:,:,:) = SPA3(:,:,:) - SP5A3(:,:,:)

!     2-D FIELDS

IF(NPSP == 1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)
ENDIF

!     1-D FIELDS (MEAN WIND)

IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) - SP5A1(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF(LTOVSCV) THEN
  WHERE(TOVSCVX5(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVX5(:,:)
  ENDIF

!     ------------------------------------------------------------------

  RETURN
  END SUBROUTINE SUBFGS


