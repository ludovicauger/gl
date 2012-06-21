SUBROUTINE SAVE_TESTVAR(PGP,kdim,ku,kv,kt,kq,ksp,kstep)

!     Purpose.
!     --------
!       Saves field for test of TL approximation.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    06-08-01
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: NCONF
USE YOMVAR, ONLY: NUPTRA
USE YOMDIM, ONLY: NFLEVG, NPROMA, NGPBLKS
USE YOMGEM, ONLY: NGPTOTG
USE YOMLUN, ONLY: NULOUT
USE grib_header_def
USE TESTVAR, ONLY: nsmax_testvar, nstep_testvar

IMPLICIT NONE

REAL_B, INTENT(IN) :: PGP(NPROMA,kdim,NGPBLKS)
INTEGER_M, INTENT(IN) :: kdim,ku,kv,kt,kq,ksp,kstep

INTEGER_M :: ic, iflds
CHARACTER(LEN=12) :: cfile
TYPE(GRIB_HEADER) :: test_grib
INTEGER_M :: mtype_grid(5)
LOGICAL, SAVE :: lexec=.false.
LOGICAL :: lcubic=.true.
REAL_B,ALLOCATABLE :: ZGRID(:,:,:)

!-----------------------------------------------------------------------

IF (kstep==nstep_testvar) THEN
  IF (lexec) CALL ABOR1('SAVE_TESTVAR executed twice')
  lexec=.true.

  CALL INIT_GRIB_TEST   ! local subroutine

  IF (NCONF==131) THEN
    cfile(1:12)='testvar_lin0'
  ELSEIF (NCONF==1) THEN
    cfile(1:12)='testvar_ref0'
  ELSE
    CALL ABOR1('SAVE_TESTVAR: NCONF neither 1 nor 131')
  ENDIF
  IF (NUPTRA>0) THEN
    ic=ichar('0')+NUPTRA
    cfile(12:12)=char(ic)
  ENDIF
 
  iflds=4*NFLEVG+1
  ALLOCATE(ZGRID(NPROMA,iflds,NGPBLKS))
  ZGRID(:,         1:  NFLEVG,:)=PGP(:,ku:ku+NFLEVG-1,:)
  ZGRID(:,  NFLEVG+1:2*NFLEVG,:)=PGP(:,kv:kv+NFLEVG-1,:)
  ZGRID(:,2*NFLEVG+1:3*NFLEVG,:)=PGP(:,kt:kt+NFLEVG-1,:)
  ZGRID(:,3*NFLEVG+1:4*NFLEVG,:)=PGP(:,kq:kq+NFLEVG-1,:)
  ZGRID(:,4*NFLEVG+1,:)=PGP(:,ksp,:)

  WRITE(nulout,*)'SAVE_TESTVAR: writing ',cfile, &
    &  ' nstep_testvar,nsmax_testvar=',nstep_testvar,nsmax_testvar
  CALL WRITE_GRID_GRIB(cfile,test_grib,mtype_grid,4,1,zgrid,lcubic)

  DEALLOCATE(ZGRID)
ENDIF

RETURN

!-----------------------------------------------------------------------

CONTAINS

SUBROUTINE INIT_GRIB_TEST

USE YOMGRB, ONLY: NGRBU, NGRBV, NGRBT, NGRBQ, NGRBLNSP
IMPLICIT NONE

CHARACTER(LEN=9) :: cfile

CALL allocate_grib_header(test_grib,NFLEVG)

cfile='lowres_gg'
CALL init_grib_header(cfile,.true.,test_grib)

! Now fix it...
! -------------
test_grib%nsec1(3)=255    ! Merci Beaudouin
test_grib%nsec1(6)=129    ! Parameter (temp, geopot...)
test_grib%nsec1(7)=109    ! Type of level (109=ML)
test_grib%nsec1(8)=1      ! Value of level
test_grib%nsec1(9)=1      ! Same as 8
test_grib%nsec1(13)=test_grib%nsec1(13)+test_grib%nsec1(16)  ! Ref hour
test_grib%nsec1(39)=9     ! Forecast
test_grib%nsec1(16)=kstep ! Step

! For grid:
! ---------
!test_grib%nsec4(:)=0
!test_grib%nsec4(1)=ngptotg
!test_grib%nsec4(2)=16
!test_grib%nsec4(3)=0

mtype_grid(1)=NGRBU
mtype_grid(2)=NGRBV
mtype_grid(3)=NGRBT
mtype_grid(4)=NGRBQ
mtype_grid(5)=NGRBLNSP

END SUBROUTINE INIT_GRIB_TEST

!-----------------------------------------------------------------------

END SUBROUTINE SAVE_TESTVAR
