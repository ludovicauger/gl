SUBROUTINE EWRITE_JBCTLVEC_GRIB(YDGEOMETRY,CDFILE,YDCV)

  !     Purpose.
  !     --------
  !        Save jb_control vector in GRIB file.

  !     Author.
  !     -------

  !     Modifications.
  ! ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE JB_CONTROL_VECTORS_BASE_MOD
  USE SPECTRAL_FIELDS_MOD
  IMPLICIT NONE
  ! ------------------------------------------------------------------
  !* arguments
  TYPE(GEOMETRY),          INTENT(INOUT) :: YDGEOMETRY
  CHARACTER(LEN=*)    , INTENT(IN) :: CDFILE
  TYPE(JB_CONTROL_VECTOR), INTENT(IN) :: YDCV
  ! ------------------------------------------------------------------
  TYPE(SPECTRAL_FIELD) :: YLSP
  INTEGER(KIND=JPIM) :: JJ,II,IL,ISECLOC(44)
  CHARACTER(LEN=1) :: CLMODE
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM), ALLOCATABLE :: IGRB(:) 

#include "ewrite_spec_grib.intfb.h"
  ! ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWRITE_JBCTLVEC_GRIB',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,&
       & YDMP=>YDGEOMETRY%YRMP,YDLAP=>YDGEOMETRY%YRLAP)
  ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL,NFLEVG=>YDDIMV%NFLEVG,&
       & MYMS=>YDLAP%MYMS,MYLEVS=>YDMP%MYLEVS,NUMP=>YDDIM%NUMP,&
       & NALLMS=>YDMP%NALLMS,NPSURF=>YDMP%NPSURF,&
       & NPTRLL=>YDMP%NPTRLL,NPTRMS=>YDMP%NPTRMS,NUMLL=>YDMP%NUMLL)
    ! ------------------------------------------------------------------
    ! Ensemble Initial condition
    ! -----------------
  IF (YDCV%LELAM) THEN
     WRITE(NULOUT,*)'EWRITE_JBCTLVEC_GRIB: GRIB for LAM enscv'
     WRITE(NULOUT,*)'EWRITE_JBCTLVEC_GRIB: YDCV%NS3D=',YDCV%NS3D,' YDCV%NS2D=',YDCV%NS2D
     ALLOCATE(IGRB(YDCV%NS3D+YDCV%NS2D))
     DO II=1,YDCV%NS3D+YDCV%NS2D
        IGRB(II)=II
     ENDDO
     CALL ALLOCATE_SPEC(YLSP,NFLEVL,NFLEVG,NUMP,MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
          & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YDCV%NS3D,YDCV%NS2D,IGRB)    
     YLSP=YDCV%DATA
     CALL EWRITE_SPEC_GRIB(YDGEOMETRY,CDFILE,YLSP)
     CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
  ! ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EWRITE_JBCTLVEC_GRIB',1,ZHOOK_HANDLE)
! ------------------------------------------------------------------
END SUBROUTINE EWRITE_JBCTLVEC_GRIB
