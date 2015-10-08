SUBROUTINE OPM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PX,YD_PY,YDVARBC)

!**** *OPM*  - Matrix M in Lanczos code (A*x=l*M*x)

!     Purpose.
!     --------
!           For input PX gives the output PY=M*PX

!**   Interface.
!     ----------
!        *CALL* *OPM(...)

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
!      Roberto Buizza  *ECMWF*
!      Original :       92-02-25

!     Modifications.
!     --------------
!      Y.Tremolet     : 02-08-08 control_vectors and clean up
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher 15-Feb-2013 SCALP_STRUCT
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LSIMOB
USE YOMRIP   , ONLY : YRRIP
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPA3
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANTYPE, NWTRMIN0, NWTRMAX0, COEQTERM ,&
 & LSPTRLC0, NOPMSTOP, YVAZX0, YVAZG0, LJACDAV  
USE YOMJG    , ONLY : JB_STRUCT
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS,ONLY: CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)         :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PX 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PY 
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZF, ZPS
INTEGER(KIND=JPIM) :: ISTOPJ ,ICONF, IDUM
TYPE(CONTROL_VECTOR) :: YL_ZVAZY,YL_ZVAZH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "sim4d.intfb.h"
#include "sptrlcz.intfb.h"
#include "suscal.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OPM',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NSTOP=>YRRIP%NSTOP)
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

CALL ALLOCATE_CTLVEC(YL_ZVAZY)
CALL ALLOCATE_CTLVEC(YL_ZVAZH)
!---------------------------------------------------------   

YD_PY=YD_PX

!     -------------------------------------------------------------------

IF (NLANTYPE==6 .OR. NLANTYPE==8) THEN

!     - spectral truncation

!*  copy of the input vector

  YL_ZVAZY=YD_PX

  IF (LJACDAV.AND.LSPTRLC0) THEN
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZY,NWTRMIN0,NWTRMAX0)
  ENDIF

! setting q to zero

  IF (LJACDAV .AND. ABS(COEQTERM)<TINY(COEQTERM)) THEN
    CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVAZY,YDVARBC)
    SPA3%Q(:,:)=0.0_JPRB
    CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVAZY,YDVARBC)
  ENDIF 

! nconf=131 is essential

  IF (LJACDAV) THEN
    NCONF=131
    CALL SUSCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,SCALP_STRUCT,YDVARBC,JB_STRUCT)
    LSIMOB=.FALSE.
    JB_STRUCT%JB_DATA%LSUBBG=.TRUE.
  ENDIF

! scale to avoid rounding error problems

  ZPS = SQRT(DOT_PRODUCT (YL_ZVAZY,YL_ZVAZY))
  IF (ZPS > SQRT(TINY(ZPS))) YL_ZVAZY%DATA=YL_ZVAZY%DATA/ZPS

  YL_ZVAZY%DATA=YL_ZVAZY%DATA*SCALP_STRUCT%YRSCALPSQRT%DATA

!* compute the second gradient ZVAZH needed for the Hessian

  YL_ZVAZY%DATA = YL_ZVAZY%DATA + YVAZX0%DATA

  IDUM=-999
  CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,4,IDUM,YL_ZVAZY,ZF,YL_ZVAZH,NSIM4D,YDVARBC)

! YVAZG0 is the gradient at YVAZX0

  YL_ZVAZH%DATA=ZPS*(YL_ZVAZH%DATA-YVAZG0%DATA)

  YD_PY%DATA=0.5_JPRB*YL_ZVAZH%DATA*SCALP_STRUCT%YSCALPSQRT%DATA

  IF (LJACDAV .AND. ABS(COEQTERM)<TINY(COEQTERM)) THEN
    CALL CAIN(YDGEOMETRY,YDGFL,YD_PY,YDVARBC)
    SPA3%Q(:,:)=0.0_JPRB
    CALL CAININ(YDGEOMETRY,YDGFL,YD_PY,YDVARBC)
  ENDIF

  IF(LJACDAV .AND. LSPTRLC0) THEN
    CALL SPTRLCZ(YDGEOMETRY,YD_PY,NWTRMIN0,NWTRMAX0)
  ENDIF

ENDIF

!-------------------------------------
! return namelist value to NSTOP and NCONF
IF (LJACDAV) THEN
  NSTOP=ISTOPJ
  NCONF=ICONF
!-------------------------------------
! problems with high values of nsim4d
! QC (LVARQCG) starts with nsim4d=30

  NSIM4D=20
ENDIF

CALL DEALLOCATE_CTLVEC(YL_ZVAZY)
CALL DEALLOCATE_CTLVEC(YL_ZVAZH)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('OPM',1,ZHOOK_HANDLE)
END SUBROUTINE OPM
!     ------------------------------------------------------------------

