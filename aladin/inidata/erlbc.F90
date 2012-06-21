SUBROUTINE ERLBC(KFILE)

!**** *ERLBC* - Read LBC
!     Purpose :  read lateral boundary data and write them to the
!     -------    compacted file within a time-step (level CNT4)

!** Interface :
!   ----------
!              *CALL* *ERLBC
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ELSIRF   : Read  data from Aladin files
!            ELSWA3   : Write lateral boundary compacted file
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-14
!        Modified : 95-06-08  F90-LD
!        Modified : 96-05-22  V.I. & L.D. clean coupling
!        R. El Khatib : 99-04-07 ELSRWBUF => ELSWA3
!        Modified : 03-05-07  R. Brozkova, upper air data
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D 
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPA3AUXBC
USE YOMAUX   , ONLY : LVDAUX   ,NSVDAUX  ,SPA3AUX
IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KFILE ! UNDETERMINED INTENT

LOGICAL :: LLFIRST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
END INTERFACE

#include "elsirf.intfb.h"
#include "elswa3.intfb.h"

!----------------------------------------------------------------------
!*    1.a  Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------
IF (LHOOK) CALL DR_HOOK('ERLBC',0,ZHOOK_HANDLE)
ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))
ALLOCATE(SPA2BC(NSPEC2,NS2D))
ALLOCATE(SPA1BC(NFLEVG,2))
IF (LVDAUX) THEN
  ALLOCATE(SPA3AUXBC(NFLSUR,NSPEC2,NSVDAUX))
ENDIF

!----------------------------------------------------------------------
!*    2.a Save the content of SPA3, SPA2, SPA1:
!    -----------------------------------------------------

SPA3BC = SPA3
SPA2BC = SPA2
SPA1BC = SPA1
IF (LVDAUX) THEN
  SPA3AUXBC(:,:,:)=SPA3AUX(:,:,:)
ENDIF

!----------------------------------------------------------------------
!*    3. Read and write boundary file
!    --------------------------------

LLFIRST=.FALSE.

CALL ELSIRF(KFILE,LLFIRST)

CALL ELSWA3

!----------------------------------------------------------------------
!*    4.a Restore common SPA3, SPA2, SPA1
!    -----------------------------------

SPA3 = SPA3BC
SPA2 = SPA2BC
SPA1 = SPA1BC
IF (LVDAUX) THEN
  SPA3AUX(:,:,:)=SPA3AUXBC(:,:,:)
  DEALLOCATE(SPA3AUXBC)
ENDIF

DEALLOCATE(SPA3BC)
DEALLOCATE(SPA2BC)
DEALLOCATE(SPA1BC)

IF (LHOOK) CALL DR_HOOK('ERLBC',1,ZHOOK_HANDLE)
END SUBROUTINE ERLBC
