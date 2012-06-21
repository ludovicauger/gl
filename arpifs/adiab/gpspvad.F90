SUBROUTINE GPSPVAD( &
 ! - INPUT --------------------------------------------------------------
 & CDCONF,LDNHSITER,LDLADNMI,KST,KEND,&
 ! - INPUT-OUTPUT -------------------------------------------------------
 & PSPT0,PSPT0L,PSPT0M,PSPT9,&
 & PRE0,PRE0L,PRE0M,PRE9,&
 ! - INPUT-TRAJECTORY ---------------------------------------------------
 & PSPT5L,PSPT5M,PRE5,PRE95,&
 ! - INPUT-TEST ---------------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL  ,LFULLIMP ,LNHDYN
USE YOMSIMPHL, ONLY : LSIMPH

#ifdef DOC
!     ------------------------------------------------------------------
!**** *GPSPVAD* - 

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GPSPVAD(...)*

!        Explicit arguments :
!        --------------------

!        abbreviation "prehyds" means "hydrostatic surface pressure".

!        INPUT:
!        ------
!        CDCONF             : configuration of work.
!        LDNHSITER          : .T.: iterative step in NH
!        LDLADNMI           : .T.: adiabatic NMI
!        KST                : start of work
!        KEND               : depth of work

!        INPUT-OUTPUT:
!        -------------
!        PSPT0,PSPT0L,PSPT0M: log(prehyds) and derivatives at t.
!        PSPT9              : log(prehyds) at t-dt.
!        PRE0,PRE0L,PRE0M   : prehyds and derivatives at t.
!        PRE9               : prehyds at t-dt.

!        INPUT-TRAJECTORY:
!        -----------------
!        PSPT5L,PSPT5M      : cf. PSPT0L,PSPT0M.
!        PRE5               : cf. PRE0.
!        PRE95              : cf. PRE9.

!        INPUT-TEST:
!        -----------
!        CDLOCK             : contains the name of the current subroutine;
!                             is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
       
!     Author.
!     -------
!      C. Fischer : 02-06-27  * METEO-FRANCE *

!     Modifications.
!     --------------
!        M.Hamrud  01-Oct-2003 : CY28 Cleaning
!        K. Yessad (Dec 2003)  : mult/div by GM has moved in GPMPFC_GMVS.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDNHSITER 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE9(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE95(NPROMA,0:NFLEVG) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLCT,LL9,LLPRE9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GPSPVAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GPSPVAD') CALL ABOR1('GPSPVAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

LLCT=(LFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF == 'S')
LL9=(.NOT.LTWOTL.AND..NOT.LDNHSITER).OR.LLCT
LLPRE9=LL9.AND.((LSIMPH.AND..NOT.LDLADNMI).OR.LNHDYN)

DO JROF=KST,KEND
  PRE0(JROF,NFLEVG)=PRE0(JROF,NFLEVG)+PSPT5M(JROF)*PRE0M(JROF)
  PSPT0M(JROF)=PSPT0M(JROF)+PRE5(JROF,NFLEVG)*PRE0M(JROF)
  PRE0M(JROF)=0.0_JPRB
  PRE0(JROF,NFLEVG)=PRE0(JROF,NFLEVG)+PSPT5L(JROF)*PRE0L(JROF)
  PSPT0L(JROF)=PSPT0L(JROF)+PRE5(JROF,NFLEVG)*PRE0L(JROF)
  PRE0L(JROF)=0.0_JPRB
  PSPT0(JROF)=PSPT0(JROF)+PRE5(JROF,NFLEVG)*PRE0(JROF,NFLEVG)
  PRE0(JROF,NFLEVG)=0.0_JPRB
ENDDO
IF (LLPRE9) THEN
  DO JROF=KST,KEND
    PSPT9(JROF)=PSPT9(JROF)+PRE95(JROF,NFLEVG)*PRE9(JROF,NFLEVG)
    PRE9(JROF,NFLEVG)=0.0_JPRB
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSPVAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPSPVAD
