SUBROUTINE EWRITE_SPEC_GRIB(YDGEOMETRY,CDFILE,YDSPEC)

  !     Purpose.
  !     --------
  !       write YDSPEC in grib file.

  !     Author.
  !     -------

  !     Modifications.
  !     --------------
  ! ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMCT0 , ONLY : LELAM
  USE MPL_MODULE, ONLY: MPL_BARRIER
  USE YOMLUN, ONLY : NULOUT
  USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

  IMPLICIT NONE
  ! ------------------------------------------------------------------
  !* arguments
  TYPE(GEOMETRY),          INTENT(IN) :: YDGEOMETRY
  CHARACTER(LEN=*)    , INTENT(IN) :: CDFILE
  TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPEC
  ! ------------------------------------------------------------------
  INTEGER(KIND=JPIM) :: I3D,I2D,I1D,IM
  INTEGER(KIND=JPIM), ALLOCATABLE :: IGRB3D(:),IGRB2D(:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  REAL(KIND=JPRB),ALLOCATABLE :: ZGP3(:,:,:,:),ZGP2(:,:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: ZSP2R(:,:)
  !     ------------------------------------------------------------------
#include "einv_trans.h"
#include "ewritestd.intfb.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWRITE_SPEC_GRIB',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDMP=>YDGEOMETRY%YRMP)
  ASSOCIATE(NPROMA=>YDDIM%NPROMA,NGPBLKS=>YDDIM%NGPBLKS, &
       & NPSP=>YDMP%NPSP,NBSETLEV=>YDMP%NBSETLEV,NBSETSP=>YDMP%NBSETSP)
    !     ------------------------------------------------------------------
  I1D=YDSPEC%NS1D
  I2D=YDSPEC%NS2D
  I3D=YDSPEC%NS3D
  WRITE(NULOUT,*) 'EWRITE_SPEC_GRIB: NO GRIB FOR NS1D=',I1D
  WRITE(NULOUT,*) 'EWRITE_SPEC_GRIB: SUM(ABS(YDSPEC%SP1D))=',SUM(ABS(YDSPEC%SP1D))

  !* not sure that you should put NPROMA,NGPBLKS here
  !* Allocate
  ALLOCATE(ZGP3(NPROMA,YDSPEC%NFLEVG,I3D,NGPBLKS))
  ALLOCATE(ZGP2(NPROMA,I2D,NGPBLKS))
  ALLOCATE(ZSP2R(I2D,YDSPEC%NSPEC2))
  ALLOCATE(IGRB3D(I3D))
  ALLOCATE(IGRB2D(I2D))

  !* Convert to GP space
  ALLOCATE(IVSETSC2(I2D))
  IVSETSC2(1:I2D)=NBSETSP

  ZSP2R=0.0_JPRB
  IF (NPSP==1) THEN
     DO IM=1,YDSPEC%NSPEC2
        ZSP2R(:,IM)=YDSPEC%SP2D(IM,:)
     ENDDO
  ENDIF
  CALL EINV_TRANS(PSPSC3A=YDSPEC%SP3D,PSPSC2=ZSP2R,&
       & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
       & PGP3A=ZGP3,PGP2=ZGP2)

  !* GRIB indices
  IGRB3D(1:I3D)=YDSPEC%NGRIB3(1:I3D)
  IGRB2D(1:I2D)=YDSPEC%NGRIB2(1:I2D)

  !* Write in GRIB
  CALL MPL_BARRIER(CDSTRING='EWRITE_SPEC_GRIB')
  CALL EWRITESTD(YDGEOMETRY,I3D,I2D,IGRB3D,IGRB2D,ZGP3,ZGP2,TRIM(CDFILE))
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EWRITE_SPEC_GRIB',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE EWRITE_SPEC_GRIB
