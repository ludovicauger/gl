SUBROUTINE SAVE_TEST4DINC(kstep)

!     Purpose.
!     --------
!       Saves field for test of TL approximation.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    06-08-01
!       Y.Tremolet  20-11-03 Moved out of TESTVAR module
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    07-Jun-2004 Re-wrote for GMV/GFL
!        Y.Tremolet    17-Feb-2005 Conserving interp., change file names
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMCT0  , ONLY: NCONF, LOBSC1
USE YOMVAR  , ONLY: NUPTRA, LMODERR
USE YOMDYN  , ONLY: TSTEP
USE YOMGRB  , ONLY: NGRBU, NGRBV, NGRBT, NGRBQ, NGRBLNSP, NGRBSP
USE TESTVAR , ONLY: lstep_testinc, interp_test, ygrb_testinc, ltestsppa
USE YOMGMV  , ONLY: GMV, GMVS, YT0, GMV5S, YT5
USE YOMGFL  , ONLY: GFL
USE YOM_YGFL, ONLY: YQ
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP 

TYPE(GRIDPOINT_FIELD) :: YLGRID
REAL(KIND=JPRB), ALLOCATABLE :: ZLNSPREF(:,:)
CHARACTER(LEN=26) :: clfile
INTEGER(KIND=JPIM) :: igrib(5),jl,jb,ih,im,is,jj,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "write_grid_grib.intfb.h"
#include "save_test4derr.intfb.h"
#include "prtime.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DINC',0,ZHOOK_HANDLE)

IF (lstep_testinc(kstep)) THEN
  IF (NCONF==131) THEN
    clfile(1:26)='TEST4DINC/minXXggXXXXhXXXX'
    WRITE(clfile(14:15),'(I2.2)')NUPTRA
  ELSEIF (NCONF==1) THEN
    IF (LOBSC1) THEN
    clfile(1:26)='TEST4DINC/traXXggXXXXhXXXX'
      WRITE(clfile(14:15),'(I2.2)')NUPTRA
    ELSE
      clfile(1:26)='TEST4DINC/fcastggXXXXhXXXX'
    ENDIF
  ELSE
    CALL ABOR1('SAVE_TEST4DINC: NCONF neither 1 nor 131')
  ENDIF
  is=kstep*NINT(TSTEP)
  ih=is/3600
  is=is-3600*ih
  im=is/60
  is=is-60*im
  WRITE(clfile(18:21),'(I4.4)')ih
  WRITE(clfile(23:24),'(I2.2)')im
  WRITE(clfile(25:26),'(I2.2)')is

  igrib(1)=NGRBU
  igrib(2)=NGRBV
  igrib(3)=NGRBT
  igrib(4)=NGRBQ
  IF (ltestsppa) THEN
    igrib(5)=NGRBSP
  ELSE
    igrib(5)=NGRBLNSP
  ENDIF

  CALL ALLOCATE_GRID(YLGRID,4,1,igrib)

  ALLOCATE(ZLNSPREF(YLGRID%NPROMA,YLGRID%NGPBLKS))
  IF (NCONF==131) THEN
    ZLNSPREF(:,:)=GMV5S(:,YT5%MSP,:)
  ELSE
    ZLNSPREF(:,:)=GMVS(:,YT0%MSP,:)
  ENDIF

  DO jb=1,YLGRID%NGPBLKS
    ilen=MIN(YLGRID%NPROMA, YLGRID%NGPTOT-(jb-1)*YLGRID%NPROMA)
    DO jl=1,YLGRID%NFLEVG
      YLGRID%GP3D(:,jl,1,jb)=GMV(:,jl,YT0%MU,jb)
      YLGRID%GP3D(:,jl,2,jb)=GMV(:,jl,YT0%MV,jb)
      YLGRID%GP3D(:,jl,3,jb)=GMV(:,jl,YT0%MT,jb)
      YLGRID%GP3D(:,jl,4,jb)=GFL(:,jl, YQ%MP,jb)
    ENDDO
    YLGRID%GP2D(:,1,jb)=GMVS(:,YT0%MSP,jb)
  ENDDO
  CALL HUGIFY_ENDGRID(YLGRID)

  IF (LTESTSPPA) THEN
    IF (NCONF==131) THEN
      DO jb=1,YLGRID%NGPBLKS
        ilen=MIN(YLGRID%NPROMA, YLGRID%NGPTOT-(jb-1)*YLGRID%NPROMA)
        DO jj=1,ilen
          YLGRID%GP2D(jj,1,jb)=YLGRID%GP2D(jj,1,jb)*EXP(ZLNSPREF(jj,jb))
        ENDDO
      ENDDO
    ELSE
      DO jb=1,YLGRID%NGPBLKS
        ilen=MIN(YLGRID%NPROMA, YLGRID%NGPTOT-(jb-1)*YLGRID%NPROMA)
        DO jj=1,ilen
          YLGRID%GP2D(jj,1,jb)=EXP(YLGRID%GP2D(jj,1,jb))
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  CALL PRTIME('SAVE_TEST4DINC')
  write(nulout,*)'SAVE_TEST4DINC: writing to file ',clfile
  CALL WRITE_GRID_GRIB(clfile,YLGRID,ygrb_testinc,interp_test, &
                     & PGPSP=ZLNSPREF)
  CALL DEALLOCATE_GRID(YLGRID)

  IF (LMODERR) CALL SAVE_TEST4DERR(ZLNSPREF)

  IF (ALLOCATED(ZLNSPREF)) DEALLOCATE(ZLNSPREF)
ENDIF

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DINC',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_TEST4DINC
