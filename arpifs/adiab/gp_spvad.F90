SUBROUTINE GP_SPVAD( &
 ! - INPUT --------------------------------------------------------------
 & KST,KEND,&
 ! - INPUT-OUTPUT -------------------------------------------------------
 & PSPT0,PSPT0L,PSPT0M,PSPT9,&
 & PRE0,PRE0L,PRE0M,PRE9,&
 ! - INPUT-TRAJECTORY ---------------------------------------------------
 & PSPT5L,PSPT5M,PRE5,PRE95)

!------------------------------------------------------------------------------
!**** *GP_SPVAD* - 

! Purpose
! -------

! Interface
! ---------
!   abbreviation "prehyds" means "hydrostatic surface pressure".

!   INPUT:
!   ------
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
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (Nov 2012): simplify testings.
!   K. Yessad (July 2014): Move some variables.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LTWOTL, LNHDYN
USE YOMDYNA  , ONLY : LPC_FULL
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYN   , ONLY : YRDYN
USE YOMSIMPHL, ONLY : YRSIMPHL

!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE0M(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRE9(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5M(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE95(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLPRE9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_SPVAD',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & LSIMPH=>YRSIMPHL%LSIMPH)
!     ------------------------------------------------------------------

IF (.NOT.(LSIMPH.OR.LNHDYN)) THEN
  LLPRE9=.FALSE.
ELSE
  IF (LTWOTL) THEN
    LLPRE9=(NCURRENT_ITER > 0 .AND. LPC_FULL)
  ELSE
    LLPRE9=.TRUE.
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

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GP_SPVAD',1,ZHOOK_HANDLE)
END SUBROUTINE GP_SPVAD
