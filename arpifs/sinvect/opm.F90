SUBROUTINE OPM(PX,PY)

!**** *OPM*  - Matrix M in Lanczos code (A*x=l*M*x)

!     Purpose.
!     --------
!           For input PX gives the output PY=M*PX

!**   Interface.
!     ----------
!        *CALL* *OPM(PX,PY)

!        Explicit arguments :
!        --------------------
!        PX   : input vector (do NOT modify inside the subroutine)
!        PY   : output vector

!     Implicit arguments : none
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     SPTRLCZTL,SPTRLCZAD,SIM4D,SUSCAL,   

!     Reference.
!     ----------
!        Lanczos code

!     Author.
!     -------
!        Roberto Buizza  *ECMWF*

!     Modifications.
!     --------------
!        Original :       92-02-25
!        Jan Barkmeijer : 96-10-21 option to evaluate the Hessian
!        M.Hamrud       : 98-01-10 Extend use of parallel vectors
!        Y.Tremolet     : 02-08-08 control_vectors and clean up
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LSIMOB
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPQ
USE YOMCVA   , ONLY : SCALPSQRT_DV,RSCALPSQRT_DV
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,COEQTERM ,&
            &LSPTRLC0, NOPMSTOP ,VAZX0    ,VAZG0    ,LJACDAV
USE YOMJG    , ONLY : LSUBFG
USE YOMCAIN  , ONLY : CAIN, CAININ
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(IN)    :: PX
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: PY

REAL_B :: ZF, ZPS
INTEGER_M :: ISTOPJ ,ICONF, IDUM
TYPE(CONTROL_VECTOR) :: ZVAZY,ZVAZH

!     ------------------------------------------------------------------

!*    1. Compute y=Mx for Lanczos algorithm
!     -------------------------------------

!---------------------------------------------------------
WRITE(NULOUT,*) 'SUBROUTINE OPM'
IF (LJACDAV) THEN
  ICONF =NCONF
  ISTOPJ=NSTOP
  NSTOP=NOPMSTOP
ENDIF

CALL ALLOCATE_CTLVEC(ZVAZY)
CALL ALLOCATE_CTLVEC(ZVAZH)
!---------------------------------------------------------   

PY=PX

!     -------------------------------------------------------------------

IF (NLANTYPE==6 .OR. NLANTYPE==8) THEN

!     - spectral truncation

!*  copy of the input vector

  ZVAZY=PX

  IF (LJACDAV.AND.LSPTRLC0) THEN
    CALL SPTRLCZ(ZVAZY,NWTRMIN0,NWTRMAX0)
  ENDIF

! setting q to zero

  IF (LJACDAV .AND. ABS(COEQTERM)<TINY(COEQTERM)) THEN
    CALL CAIN (ZVAZY)
    SPQ(:,:)=_ZERO_
    CALL CAININ (ZVAZY)
  ENDIF 

! nconf=131 is essential

  IF (LJACDAV) THEN
    NCONF=131
    CALL SUSCAL
    LSIMOB=.FALSE.
    LSUBFG=.TRUE.
  ENDIF

! scale to avoid rounding error problems

  ZPS = SQRT(DOT_PRODUCT (ZVAZY,ZVAZY))
  IF (ZPS > SQRT(TINY(ZPS))) ZVAZY%data=ZVAZY%data/ZPS

  ZVAZY%data=ZVAZY%data*RSCALPSQRT_DV%data

!* compute the second gradient ZVAZH needed for the Hessian

  ZVAZY%data = ZVAZY%data + VAZX0%data

  IDUM=-999
  CALL SIM4D(4,IDUM,ZVAZY,ZF,ZVAZH,NSIM4D)

! VAZG0 is the gradient at VAZX0

  ZVAZH%data=ZPS*(ZVAZH%data-VAZG0%data)

  PY%data=_HALF_*ZVAZH%data*SCALPSQRT_DV%data

  IF (LJACDAV .AND. ABS(COEQTERM)<TINY(COEQTERM)) THEN
    CALL CAIN (PY)
    SPQ(:,:)=_ZERO_
    CALL CAININ (PY)
  ENDIF

  IF(LJACDAV .AND. LSPTRLC0) THEN
    CALL SPTRLCZ(PY,NWTRMIN0,NWTRMAX0)
  ENDIF

ENDIF

!-------------------------------------
! return namelist value to nstop and NCONF
IF (LJACDAV) THEN
  NSTOP=ISTOPJ
  NCONF=ICONF
!-------------------------------------
! problems with high values of nsim4d
! QC (LVARQCG) starts with nsim4d=30

  NSIM4D=20
ENDIF

CALL DEALLOCATE_CTLVEC(ZVAZY)
CALL DEALLOCATE_CTLVEC(ZVAZH)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE OPM
!     ------------------------------------------------------------------

