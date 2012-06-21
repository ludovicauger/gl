SUBROUTINE GPMPFC_GMVS( &
 ! - INPUT -------------------------------------------------------------
 & CDCONF,LDNHSITER,KST,KEN,KFLAG,PGM,&
 ! - INPUT/OUTPUT ------------------------------------------------------
 & PSPT0L,PSPT0M,PSPT9L,PSPT9M,&
 ! - INPUT-TEST --------------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL ,LFULLIMP

#ifdef DOC
!**** *GPMPFC_GMVS* - Apply map factor to convert 
!                     reduced variables -> geographical variables if kflag=0
!                     or
!                     geographical variables -> reduced variables if kflag=1
!                     for GMVS variables.

!     Purpose.
!     --------
!           Multiply or divide by map factor.

!**   Interface.
!     ----------
!        *CALL* *GPMPFC_GMVS(...)

!        Explicit arguments :
!        --------------------

!      INPUT:
!      ------
!       CDCONF    - configuration of work.
!       LDNHSITER - .T.: iterative step in NH
!       KST       - start of work
!       KEN       - depth of work
!       KFLAG     - 0 -> multiply, 1-> divide
!       PGM       - map factor

!      INPUT/OUTPUT:
!      -------------
!       P.T0.     - timestep t for GMVS variables (log(prehyds))
!       P.T9.     - timestep t-dt for GMVS variables (log(prehyds))

!      INPUT-TEST:
!      -----------
!       CDLOCK    - contains the name of the current subroutine;
!                   is used to check the number of dummy arguments.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE) after GPMPFC and GPSPV.

!     Modifications.
!     --------------
!      Original : Dec 2003
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDNHSITER 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLAG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9M(NPROMA) 
CHARACTER(LEN=11) ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLCT,LL9
REAL(KIND=JPRB) :: ZGM(NPROMA)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GPMPFC_GMVS',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GPMPFC_GMVS') CALL ABOR1('GPMPFC_GMVS: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

LLCT=(LFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF == 'S')
LL9=(.NOT.LTWOTL.AND..NOT.LDNHSITER).OR.LLCT

IF(KFLAG == 0) THEN
  ZGM(KST:KEN) = PGM(KST:KEN)
ELSEIF(KFLAG == 1) THEN
  ZGM(KST:KEN) = 1.0_JPRB/PGM(KST:KEN)
ELSE
  CALL ABOR1('GPMPFC_GMVS: ILLEGAL KFLAG')
ENDIF

DO JROF=KST,KEN
  PSPT0L(JROF)=PSPT0L(JROF)*ZGM(JROF)
  PSPT0M(JROF)=PSPT0M(JROF)*ZGM(JROF)
ENDDO
IF (LL9) THEN
  DO JROF=KST,KEN
    PSPT9L(JROF)=PSPT9L(JROF)*ZGM(JROF)
    PSPT9M(JROF)=PSPT9M(JROF)*ZGM(JROF)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPMPFC_GMVS',1,ZHOOK_HANDLE)
END SUBROUTINE GPMPFC_GMVS
