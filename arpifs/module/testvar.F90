MODULE TESTVAR

#include "tsmbkind.h"

USE YOMCT0, ONLY: NCONF, LFPOS, LELAM
USE YOMVAR, ONLY: NUPTRA
USE YOMDIM, ONLY: NFLEVG, NPROMA, NGPBLKS, NFLEVL, NSPEC2
USE YOMGEM, ONLY: NGPTOTG
USE YOMMP , ONLY: NBSETLEV, NBSETSP
USE YOMDYN, ONLY: TSTEP
USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBU, NGRBV, NGRBT, NGRBQ, NGRBLNSP
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS

IMPLICIT NONE

PRIVATE
PUBLIC nsmax_testvar, time_testvar, nstep_testvar, ltestspec, SAVE_TESTVAR

REAL_B, SAVE :: time_testvar      ! Interval between outputs (hours)
INTEGER_M, SAVE :: nstep_testvar  ! Interval between outputs (steps)
INTEGER_M, SAVE :: nsmax_testvar  ! Spectral resolution for output
LOGICAL, SAVE :: ltestspec        ! Spectral output (grid point otherwise)

INTEGER_M, SAVE :: igribgg(5), igribsp3(4), igribsp2(1)
TYPE(GRIB_HEADER), SAVE :: test_grib

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SAVE_TESTVAR(PGP,kdim,ku,kv,kt,kq,ksp,kstep)

!     Purpose.
!     --------
!       Saves field for test of TL approximation.
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       Original    06-08-01
!        O.Spaniel    : 03-04-15 cleaning-ordering of declaration
!       C. Fischer  03-04-01 adapted calling sequences to Aladin impacts
! --------------------------------------

INTEGER_M, INTENT(IN) :: kdim,ku,kv,kt,kq,ksp,kstep
REAL_B, INTENT(IN) :: PGP(NPROMA,kdim,NGPBLKS)

INTEGER_M :: iflds, ii
CHARACTER(LEN=20) :: cfile
LOGICAL :: lcubic=.true.
LOGICAL :: llfpos
REAL_B,ALLOCATABLE :: ZGRID(:,:,:)
REAL_B,ALLOCATABLE :: ZSPVOR(:,:), ZSPDIV(:,:), ZSP(:,:)
REAL_B,ALLOCATABLE :: ZSPEC(:,:,:), ZSPSP(:), ZSP1D(:,:)
TYPE(SPECTRAL_FIELD) :: spectest
INTEGER_M :: IVSETSC(1+2*NFLEVG)

INTERFACE
#include "dir_trans.h"
END INTERFACE

! --------------------------------------

llfpos=LFPOS
LFPOS=.false.
IF (LELAM) CALL ABOR1(' TESTVAR: lelam case not implemented ')
IF (kstep==0) CALL INIT_GRIB_TEST  ! local subroutine

IF ( MOD(kstep,nstep_testvar)==0 ) THEN
  IF (NCONF==131) THEN
    cfile(1:20)='TESTVAR/minXXggYYYhr'
  ELSEIF (NCONF==1) THEN
    cfile(1:20)='TESTVAR/traXXggYYYhr'
  ELSE
    CALL ABOR1('SAVE_TESTVAR: NCONF neither 1 nor 131')
  ENDIF
  IF (LTESTSPEC) cfile(14:15)='sp'
  WRITE(cfile(12:13),'(I2.2)')NUPTRA
  WRITE(cfile(16:18),'(I3.3)')NINT(kstep*tstep/3600.)

  iflds=4*NFLEVG+1
  ALLOCATE(ZGRID(NPROMA,iflds,NGPBLKS))
  ZGRID(:,         1:  NFLEVG,:)=PGP(:,ku:ku+NFLEVG-1,:)
  ZGRID(:,  NFLEVG+1:2*NFLEVG,:)=PGP(:,kv:kv+NFLEVG-1,:)
  ZGRID(:,2*NFLEVG+1:3*NFLEVG,:)=PGP(:,kt:kt+NFLEVG-1,:)
  ZGRID(:,3*NFLEVG+1:4*NFLEVG,:)=PGP(:,kq:kq+NFLEVG-1,:)
  ZGRID(:,4*NFLEVG+1,:)=PGP(:,ksp,:)

  IF (LTESTSPEC) THEN
    CALL ALLOCATE_SPEC(spectest,nsmax_testvar,nsmax_testvar,4,1,0,igribsp3,igribsp2)
    ALLOCATE(ZSPVOR(NFLEVL,NSPEC2))
    ALLOCATE(ZSPDIV(NFLEVL,NSPEC2))
    ALLOCATE(ZSP(2*NFLEVL+1,NSPEC2))

    ii=0
    IVSETSC(ii+1:ii+NFLEVG)=NBSETLEV
    ii=ii+NFLEVG
    IVSETSC(ii+1:ii+NFLEVG)=NBSETLEV
    ii=ii+NFLEVG
    IVSETSC(ii+1)=NBSETSP

    CALL DIR_TRANS(PSPVOR=ZSPVOR, PSPDIV=ZSPDIV ,PSPSCALAR=ZSP, &
                 & KPROMA=NPROMA, PGP=ZGRID, KVSETUV=NBSETLEV, KVSETSC=IVSETSC)

    ALLOCATE(ZSPEC(NFLEVL,NSPEC2,4))
    ALLOCATE(ZSPSP(NSPEC2))
    ALLOCATE(ZSP1D(NFLEVL,0))

    ZSPEC(:,:,1)=ZSPVOR(:,:)
    ZSPEC(:,:,2)=ZSPDIV(:,:)
    ZSPEC(:,:,3)=ZSP(1:NFLEVL,:)
    ZSPEC(:,:,4)=ZSP(NFLEVL+1:2*NFLEVL,:)
    ZSPSP(:)=ZSP(2*NFLEVL+1,:)

    DEALLOCATE(ZSPVOR)
    DEALLOCATE(ZSPDIV)
    DEALLOCATE(ZSP)

    CALL copy_spa_spec(4,1,0,ZSPEC,ZSPSP,ZSP1D,spectest)
    CALL WRITE_SPEC_GRIB(cfile,spectest)

    DEALLOCATE(ZSPEC)
    DEALLOCATE(ZSPSP)
    DEALLOCATE(ZSP1D)
    CALL DEALLOCATE_SPEC(spectest)
  ELSE
    CALL WRITE_GRID_GRIB(cfile,test_grib,igribgg,4,1,zgrid,lcubic)
  ENDIF

  DEALLOCATE(ZGRID)
ENDIF

LFPOS=llfpos

RETURN
END SUBROUTINE SAVE_TESTVAR

! ------------------------------------------------------------------

SUBROUTINE INIT_GRIB_TEST
CHARACTER(LEN=9) :: chead

CALL allocate_grib_header(test_grib)
chead='lowres_gg'
CALL init_grib_header(chead,.true.,test_grib)

igribgg(1)=NGRBU
igribgg(2)=NGRBV
igribgg(3)=NGRBT
igribgg(4)=NGRBQ
igribgg(5)=NGRBLNSP

igribsp3(1)=NGRBVO
igribsp3(2)=NGRBD
igribsp3(3)=NGRBT
igribsp3(4)=NGRBQ
igribsp2(1)=NGRBLNSP

RETURN
END SUBROUTINE INIT_GRIB_TEST

! ------------------------------------------------------------------

END MODULE TESTVAR
