SUBROUTINE GP_SPVAD( &
 ! - INPUT --------------------------------------------------------------
 & LDLADNMI,KST,KEND,&
 ! - INPUT-OUTPUT -------------------------------------------------------
 & PSPT0,PSPT0L,PSPT0M,PSPT9,&
 & PRE0,PRE0L,PRE0M,PRE9,&
 ! - INPUT-TRAJECTORY ---------------------------------------------------
 & PSPT5L,PSPT5M,PRE5,PRE95,&
 ! - INPUT-TEST ---------------------------------------------------------
 & CDLOCK)  

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL  ,LNHDYN
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMSIMPHL, ONLY : LSIMPH

!------------------------------------------------------------------------------
!**** *GP_SPVAD* - 

! Purpose
! -------

! Interface
! ---------
!   abbreviation "prehyds" means "hydrostatic surface pressure".

!   INPUT:
!   ------
!   LDLADNMI           : .T.: adiabatic NMI
!   KST                : start of work
!   KEND               : depth of work

!   INPUT-OUTPUT:
!   -------------
!   PSPT0,PSPT0L,PSPT0M: log(prehyds) and derivatives at t.
!   PSPT9              : log(prehyds) at t-dt.
!   PRE0,PRE0L,PRE0M   : prehyds and derivatives at t.
!   PRE9               : prehyds at t-dt.

!   INPUT-TRAJECTORY:
!   -----------------
!   PSPT5L,PSPT5M      : cf. PSPT0L,PSPT0M.
!   PRE5               : cf. PRE0.
!   PRE95              : cf. PRE9.

!   INPUT-TEST:
!   -----------
!   CDLOCK             : contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

! Externals
! ---------

! Method
! ------

! Reference
! ---------
       
! Author
! ------
!   27-Jun-2002 C. Fischer (METEO-FRANCE)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!      Dec-2003 K. Yessad  mult/div by GM has moved in GPMPFC_GMVS.
!   09-Jun-2004 J. Masek   NH cleaning (LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
! End Modifications
!------------------------------------------------------------------------------

IMPLICIT NONE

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
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLPRE9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_SPVAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GP_SPVAD') CALL ABOR1('GP_SPVAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF (.NOT.((LSIMPH.AND..NOT.LDLADNMI).OR.LNHDYN)) THEN
  LLPRE9=.FALSE.
ELSE
  IF (LTWOTL) THEN
    LLPRE9=(NCURRENT_ITER > 0 .AND. LPC_FULL)
  ELSE
    LLPRE9=(NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)
  ENDIF
ENDIF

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

IF (LHOOK) CALL DR_HOOK('GP_SPVAD',1,ZHOOK_HANDLE)
END SUBROUTINE GP_SPVAD
