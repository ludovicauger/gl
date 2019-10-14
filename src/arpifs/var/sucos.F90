SUBROUTINE SUCOS(YDMP,YDDIMF,YDJOT)

!**** *SUCOS*   - Routine to initialize cost functions

!     Purpose.
!     --------
!           Initialize cost functions (jc, jg, jo and ref. j)
!**   Interface.
!     ----------
!        *CALL* *SUCOS

!     Externals.
!     ----------
!        SUJC - INITIALISE JC
!        SUJR - INITIALISE JR

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      V. Guidard and C. Fischer 05-11-03: introduction of LEJK
!      Y.Tremolet    29-May-2008 Print Jo table by bins
!      A. Geer       22-Nov-2010 Event summary table 
!      N. Bormann    01-Aug-2016 CVarBC
!     ------------------------------------------------------------------

USE YOMDIMF  , ONLY : TDIMF
USE YOMMP    , ONLY : TMP
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : NCONF    ,LSIMOB,  LOBS
USE YOMCOSJB , ONLY : FJBCOST
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCOSJO , ONLY : FJOS, FJCVARBC
USE YOMCMA   , ONLY : NMXOTP
USE YOMJQ    , ONLY : FJQCOST
USE YEMJK   , ONLY : LEJK

IMPLICIT NONE
TYPE(TMP),      INTENT(IN)    :: YDMP
TYPE(TDIMF),    INTENT(INOUT) :: YDDIMF
TYPE(JO_TABLE), INTENT(INOUT) :: YDJOT

INTEGER(KIND=JPIM) :: JOTP,JCTP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sujc.intfb.h"
#include "sujr.intfb.h"

!      -----------------------------------------------------------

!*       1.    SETUP OF JC
IF (LHOOK) CALL DR_HOOK('SUCOS',0,ZHOOK_HANDLE)
IF(NCONF/100 == 1) CALL SUJC(YDDIMF)

!*       2.    SETUP OF JB
FJBCOST=0.0_JPRB

!*       3.    SETUP OF JO
IF(.NOT.LSIMOB.AND.LOBS) THEN
  FJOS(:) = 0.0_JPRB
  FJCVARBC = 0.0_JPRB

  DO JOTP=1,NMXOTP
    DO JCTP=1,YDJOT%JOT(JOTP)%SIZE
      YDJOT%JOT(JOTP)%JOST(JCTP)%COST(:,:)=0.0_JPRB
      YDJOT%JOT(JOTP)%JOST(JCTP)%COUNT(:,:)=0
      YDJOT%JOT(JOTP)%JOST(JCTP)%COUNTALL(:,:)=0
      YDJOT%JOT(JOTP)%JOST(JCTP)%OBSERR(:)=0.0_JPRB
      YDJOT%JOT(JOTP)%JOST(JCTP)%BGERR(:)=0.0_JPRB
      YDJOT%JOT(JOTP)%JOST(JCTP)%OBIMPACT(:,:)=0.0_JPRB
      YDJOT%JOT(JOTP)%JOST(JCTP)%STATUS(:,:)=0
      YDJOT%JOT(JOTP)%JOST(JCTP)%EVENT1(:,:)=0
    ENDDO
  ENDDO

ENDIF

!*       4.    SETUP OF SPECTRAL OBS J
IF(LSIMOB.OR.LEJK)THEN
  CALL SUJR(YDMP)
ENDIF

!*       5.    SETUP OF JQ
FJQCOST=0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCOS',1,ZHOOK_HANDLE)
END SUBROUTINE SUCOS
