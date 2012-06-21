SUBROUTINE WRMODERR

!   Purpose.
!   --------
!     Save model error control variable in GRIB format.
!     This subroutine is not very efficient, it should get better
!     when we get proper GRIB headers, FDB, etc... for model error.
!     It also contains lots of prints for diagnostics.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-01-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
!        Y.Tremolet    15-Jul-2004 Add prints for diagnostics
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB, JPIM
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: NUPTRA
USE YOMDYN  , ONLY: TSTEP
USE YOMCST  , ONLY: RPI
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NCOMP_MODERR, &
                     & NSERR, NVE3D, NVE2D, NGRBMERRCV, NPRTMODERR, &
                     & SPFGMODERR, GPFGMODERR, SPMODERR, GPMODERR
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=12) :: CLFILE
TYPE(spectral_field) :: YLSPEC, YLSPFG
INTEGER(KIND=JPIM) :: jj, isecloc(44)
REAL(KIND=JPRB) :: zh, zz1, zz2, zz3
CHARACTER(LEN=20) :: clfmt='(A,I2,A,2X,F10.4)'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spgp2spec.intfb.h"
#include "write_spec_grib.intfb.h"
#include "sqrtq.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMODERR',0,ZHOOK_HANDLE)

! Forcing in physical space is time-step dependant,
! it has to be re-normalised to 1 hour error.
zh=3600.0/TSTEP

isecloc(:)  = -999
isecloc(37) = 25
isecloc(39) = 35
isecloc(43) = NCOMP_MODERR
isecloc(44) = NTYPE_MODERR

CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
CALL ALLOCATE_SPEC(YLSPFG,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)

DO jj=1,NCOMP_MODERR
  isecloc(42)=jj

  CALL SPGP2SPEC(SPFGMODERR(jj),GPFGMODERR(jj),YLSPFG)
  IF (NTYPE_MODERR>=2) CALL SELF_MUL(YLSPFG,zh)
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(YLSPFG,'WRMODERR FG')

  CALL SPGP2SPEC(SPMODERR(jj)  ,GPMODERR(jj)  ,YLSPEC)
  IF (NTYPE_MODERR>=2) CALL SELF_MUL(YLSPEC,zh)
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(YLSPEC,'WRMODERR INCR')

  CALL SELF_ADD(YLSPEC,YLSPFG)
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(YLSPEC,'WRMODERR AN')

  write(nulout,*)'WRMODERR: norm MODERR per hour'
  CALL SPECTRAL_NORM_LEVS(YLSPEC,'WRMODERR')

  CLFILE(1:12)='spmoderrXXYY'
  WRITE(CLFILE( 9:10),'(I2.2)')NUPTRA
  WRITE(CLFILE(11:12),'(I2.2)')jj
  write(nulout,*)'WRMODERR: Writing model error to file ',CLFILE
  CALL WRITE_SPEC_GRIB(CLFILE,YLSPEC,KSECLOC=isecloc)

  IF (NPRTMODERR>=2) THEN
    zz1=DOT_PRODUCT(YLSPEC,YLSPFG)
    zz2=DOT_PRODUCT(YLSPEC,YLSPEC)
    zz3=DOT_PRODUCT(YLSPFG,YLSPFG)
    IF (zz2>0.0_JPRB .AND. zz3>0.0_JPRB) THEN
      zz1=zz1/SQRT(zz2*zz3)
      write(nulout,clfmt)'Model Space Similarity AN,FG ',jj,':',zz1
      zz1=ACOS(zz1)*180._JPRB/RPI
      write(nulout,clfmt)'Model Space Angle AN,FG ',jj,':',zz1
      zz1=SQRT(zz2/zz3)
      write(nulout,clfmt)'Model Space Norms AN/FG ',jj,':',zz1
    ELSE
      zz1=-999.0_JPRB
      write(nulout,clfmt)'Model Space Similarity AN,FG ',jj,':',zz1
      write(nulout,clfmt)'Model Space Angle AN,FG ',jj,':',zz1
      write(nulout,clfmt)'Model Space Norms AN/FG ',jj,':',zz1
    ENDIF

    CALL SQRTQ(YLSPEC)
    CALL SQRTQ(YLSPFG)
    zz1=DOT_PRODUCT(YLSPEC,YLSPFG)
    zz2=DOT_PRODUCT(YLSPEC,YLSPEC)
    zz3=DOT_PRODUCT(YLSPFG,YLSPFG)
    IF (zz2>0.0_JPRB .AND. zz3>0.0_JPRB) THEN
      zz1=zz1/SQRT(zz2*zz3)
      write(nulout,clfmt)'Control Space Similarity AN,FG ',jj,':',zz1
      zz1=ACOS(zz1)*180._JPRB/RPI
      write(nulout,clfmt)'Control Space Angle AN,FG ',jj,':',zz1
      zz1=SQRT(zz2/zz3)
      write(nulout,clfmt)'Control Space Norms AN/FG ',jj,':',zz1
    ELSE
      zz1=-999.0_JPRB
      write(nulout,clfmt)'Control Space Similarity AN,FG ',jj,':',zz1
      write(nulout,clfmt)'Control Space Angle AN,FG ',jj,':',zz1
      write(nulout,clfmt)'Control Space Norms AN/FG ',jj,':',zz1
    ENDIF
  ENDIF
ENDDO

CALL DEALLOCATE_SPEC(YLSPEC)
CALL DEALLOCATE_SPEC(YLSPFG)

IF (LHOOK) CALL DR_HOOK('WRMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE WRMODERR
