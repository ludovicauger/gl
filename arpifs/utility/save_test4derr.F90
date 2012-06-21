SUBROUTINE SAVE_TEST4DERR(PLNSPREF)

!     Purpose.
!     --------
!       Saves model error on grid for tests.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    01-Apr-2005
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMCT0  , ONLY: NCONF
USE YOMCT3  , ONLY: NSTEP
USE YOMVAR  , ONLY: NUPTRA
USE YOMDYN  , ONLY: TSTEP
USE YOMGRB  , ONLY: NGRBD,NGRBVO,NGRBU,NGRBV,NGRBLNSP,NGRBSP
USE TESTVAR , ONLY: interp_test, ygrb_testinc, ltestsppa
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NCOMP_MODERR, &
                     & NSERR, NVE3D, NVE2D, NGRBMERRCV, &
                     & SPFGMODERR, GPFGMODERR, SPMODERR, GPMODERR
USE INDEXFIND, ONLY: INDXFIND
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN) :: PLNSPREF(:,:)

TYPE(spectral_field)  :: YLSPEC, YLSPFG
TYPE(GRIDPOINT_FIELD) :: YLGRID
CHARACTER(LEN=22) :: clfile
INTEGER(KIND=JPIM) :: isp,jb,jc,jj,ilen,isecloc(44),indd,indv
INTEGER(KIND=JPIM), ALLOCATABLE :: igrb(:)
REAL(KIND=JPRB) :: zh
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "write_grid_grib.intfb.h"
#include "spgp2spec.intfb.h"
#include "spec2grid.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DERR',0,ZHOOK_HANDLE)

IF (NSTEP==0.AND.NCONF==131) THEN

! Forcing in physical space is time-step dependant,
! it has to be re-normalised to 1 hour error.
  zh = 3600.0_JPRB/TSTEP

  isecloc(:)  = -999
  isecloc(37) = 25
  isecloc(39) = 35
  isecloc(43) = NCOMP_MODERR
  isecloc(44) = NTYPE_MODERR

  ALLOCATE(igrb(NVE3D+NVE2D))
  igrb=NGRBMERRCV
! Save U and V, not DIV and VOR
  indd=INDXFIND(igrb,NGRBD)
  indv=INDXFIND(igrb,NGRBVO)
  IF (indd>0.AND.indv>0) THEN
    igrb(indd)=NGRBU
    igrb(indv)=NGRBV
  ENDIF

  CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  CALL ALLOCATE_SPEC(YLSPFG,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  CALL ALLOCATE_GRID(YLGRID,NVE3D,NVE2D,igrb)
  isp=INDXFIND(YLGRID%ngrib2,NGRBLNSP)

  DO jc=1,NCOMP_MODERR
    isecloc(42)=jc

    CALL SPGP2SPEC(SPMODERR(jc),GPMODERR(jc),YLSPEC)
!   Adding should be done in GP space for fields in GPMODERR.
    IF (NCONF==131) THEN
      CALL SPGP2SPEC(SPFGMODERR(jc),GPFGMODERR(jc),YLSPFG)
      CALL SELF_ADD(YLSPEC,YLSPFG)
    ENDIF
    IF (NTYPE_MODERR>=2) CALL SELF_MUL(YLSPEC,zh)

    CALL SPEC2GRID(YLSPEC,YLGRID)

    IF (LTESTSPPA) THEN
      DO jb=1,YLGRID%NGPBLKS
        ilen=MIN(YLGRID%NPROMA, YLGRID%NGPTOT-(jb-1)*YLGRID%NPROMA)
        DO jj=1,ilen
          YLGRID%GP2D(jj,isp,jb)=EXP( PLNSPREF(jj,jb)+YLGRID%GP2D(jj,isp,jb) ) &
                              & -EXP( PLNSPREF(jj,jb) )
        ENDDO
      ENDDO
      YLGRID%NGRIB2(isp)=NGRBSP
    ENDIF

    clfile(1:22)='TEST4DINC/moderrXXggYY'
    WRITE(clfile(17:18),'(I2.2)')jc
    WRITE(clfile(21:22),'(I2.2)')NUPTRA
    write(nulout,*)'SAVE_TEST4DERR: writing to file ',clfile

    CALL WRITE_GRID_GRIB(clfile,YLGRID,ygrb_testinc,interp_test, &
                       & PGPSP=PLNSPREF,KSECLOC=isecloc)

    IF (LTESTSPPA) YLGRID%NGRIB2(isp)=NGRBLNSP
  ENDDO

  CALL DEALLOCATE_GRID(YLGRID)
  CALL DEALLOCATE_SPEC(YLSPEC)
  CALL DEALLOCATE_SPEC(YLSPFG)
  DEALLOCATE(igrb)
ENDIF

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DERR',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_TEST4DERR
