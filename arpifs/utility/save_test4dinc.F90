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
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMCT0  , ONLY: NCONF
USE YOMVAR  , ONLY: NUPTRA
USE YOMDYN  , ONLY: TSTEP
USE YOMGRB  , ONLY: NGRBU, NGRBV, NGRBT, NGRBQ, NGRBLNSP
USE TESTVAR , ONLY: nstep_testinc
USE YOMGMV  , ONLY: GMV, GMVS, YT0
USE YOMGFL  , ONLY: GFL
USE YOM_YGFL, ONLY: YQ
USE GRIB_HEADER_DEF
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP 

TYPE(GRIDPOINT_FIELD) :: YLGRID
TYPE(GRIB_HEADER), SAVE :: yltesthead
CHARACTER(LEN=22) :: clfile
LOGICAL :: lcubic=.true.
LOGICAL :: ll1hour
INTEGER(KIND=JPIM) :: igrib(5),jl,jb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "write_grid_grib.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DINC',0,ZHOOK_HANDLE)

ll1hour = (NINT(kstep*tstep)==3600)

IF (kstep==0) THEN
  CALL allocate_grib_header(yltesthead)
  clfile='lowres_gg'
  CALL init_grib_header(clfile,.true.,yltesthead)
ENDIF

IF (MOD(kstep,nstep_testinc)==0 .OR. ll1hour) THEN
  IF (NCONF==131) THEN
    clfile(1:22)='TEST4DINC/minXXggYYYhr'
  ELSEIF (NCONF==1) THEN
    clfile(1:22)='TEST4DINC/traXXggYYYhr'
  ELSE
    CALL ABOR1('SAVE_TEST4DINC: NCONF neither 1 nor 131')
  ENDIF
  WRITE(clfile(14:15),'(I2.2)')NUPTRA
  WRITE(clfile(18:20),'(I3.3)')NINT(kstep*tstep/3600.)

  igrib(1)=NGRBU
  igrib(2)=NGRBV
  igrib(3)=NGRBT
  igrib(4)=NGRBQ
  igrib(5)=NGRBLNSP

  CALL ALLOCATE_GRID(YLGRID,4,1,igrib)

  DO jb=1,YLGRID%NGPBLKS
    DO jl=1,YLGRID%NFLEVG
      YLGRID%GP3D(:,jl,1,jb)=GMV(:,jl,YT0%MU,jb)
      YLGRID%GP3D(:,jl,2,jb)=GMV(:,jl,YT0%MV,jb)
      YLGRID%GP3D(:,jl,3,jb)=GMV(:,jl,YT0%MT,jb)
      YLGRID%GP3D(:,jl,4,jb)=GFL(:,jl, YQ%MP,jb)
    ENDDO
    YLGRID%GP2D(:,1,jb)=GMVS(:,YT0%MSP,jb)
  ENDDO
  CALL HUGIFY_ENDGRID(YLGRID)

  write(nulout,*)'SAVE_TEST4DINC: writing to file ',clfile
  CALL WRITE_GRID_GRIB(clfile,YLGRID,yltesthead,lcubic)

  CALL DEALLOCATE_GRID(YLGRID)
ENDIF

IF (LHOOK) CALL DR_HOOK('SAVE_TEST4DINC',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_TEST4DINC
