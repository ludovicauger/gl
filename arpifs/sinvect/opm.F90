SUBROUTINE OPM(KDIM,PX,PY)

!**** *OPM*  - Matrix M in Lanczos code (A*x=l*M*x)


!     Purpose.
!     --------
!           For input PX gives the output PY=M*PX

!**   Interface.
!     ----------
!        *CALL* *OPM(KDIM,PX,PY)

!        Explicit arguments :
!        --------------------
!        KDIM : dimension of the problem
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
!     ESPTRLCZTL,ESPTRLCZAD,SIM4D,SUESCAL,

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
!        C.Fischer: 02-09-11 Merge Aladin LAM with global IFS version
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LSIMOB   ,LELAM
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPQ
USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT,SCALPSQRT_DV
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,COEQTERM ,&
            &LSPTRLC0, NOPMSTOP ,VAZX0    ,VAZG0    ,LJACDAV
USE YOMJG    , ONLY : LSUBFG
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



TYPE(DISTRIBUTED_VECTOR),INTENT(IN)  :: PX
TYPE(DISTRIBUTED_VECTOR),INTENT(OUT) :: PY

REAL_B :: ZVAZX(KDIM),ZF,ZVAZG(KDIM)
INTEGER_M :: ISTOPJ ,ICONF
TYPE(DISTRIBUTED_VECTOR) :: ZVAZY,ZVAZH

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ISTART

!     LOCAL REAL SCALARS
REAL_B :: ZPS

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

CALL ALLOCATE_VECTOR(ZVAZY,KDIM)
CALL ALLOCATE_VECTOR(ZVAZH,KDIM)
ISTART=ZVAZY%LOCAL_START
IEND=ZVAZY%LOCAL_END
!---------------------------------------------------------   

PY%local(:)=PX%local(:)

!     -------------------------------------------------------------------

IF (NLANTYPE==6 .OR. NLANTYPE==8) THEN

!     - spectral truncation


!*  copy of the input vector

  ZVAZY%local(:)=PX%local(:)

  IF (LJACDAV.AND.LSPTRLC0) THEN
    ZVAZX(:)=ZVAZY
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZTL(ZVAZX,ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    ZVAZY=ZVAZG(:)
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
    IF (.NOT.LELAM) THEN
      CALL SUSCAL
    ELSE
      CALL SUESCAL
    ENDIF
    LSIMOB=.FALSE.
    LSUBFG=.TRUE.
  ENDIF

! scale to avoid rounding error problems

  ZPS = SQRT(DOT_PRODUCT (ZVAZY,ZVAZY))
  IF (ZPS > SQRT(TINY(ZPS))) ZVAZY%local(:)=ZVAZY%local(:)/ZPS

  WHERE(SCALPSQRT_DV%LOCAL(:) /= 0)
    ZVAZY%local(:)=ZVAZY%local(ISTART:IEND)/SCALPSQRT_DV%local(:)
  ELSEWHERE
    ZVAZY%local(:)=_ZERO_
  ENDWHERE

!* compute the second gradient ZVAZH needed for the Hessian

  ZVAZY%local(:) = ZVAZY%local(:) + VAZX0%local(:)

  CALL SIM4D(4,KDIM,ZVAZY,ZF,ZVAZH,NSIM4D)

! VAZG0 is the gradient at VAZX0

  ZVAZH%LOCAL(:)=ZPS*(ZVAZH%LOCAL(:)-VAZG0%LOCAL(:))

  PY%local(:)=_HALF_*ZVAZH%local(:)*SCALPSQRT_DV%local(:)

  IF (LJACDAV .AND. ABS(COEQTERM)<TINY(COEQTERM)) THEN
    CALL CAIN (PY)
    SPQ(:,:)=_ZERO_
    CALL CAININ (PY)
  ENDIF

  IF(LJACDAV .AND. LSPTRLC0) THEN
    ZVAZG(:)=PY
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZAD(ZVAZG,ZVAZX,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZAD(ZVAZG,ZVAZX,NWTRMIN0,NWTRMAX0)
    ENDIF
    PY=ZVAZX(:)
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

CALL DEALLOCATE_VECTOR(ZVAZY)
CALL DEALLOCATE_VECTOR(ZVAZH)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE OPM
!     ------------------------------------------------------------------

