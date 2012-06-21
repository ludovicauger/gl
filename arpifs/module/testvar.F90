MODULE TESTVAR

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY: NCONF, LFPOS, LELAM
USE YOMVAR, ONLY: NUPTRA
USE YOMDIM, ONLY: NFLEVG, NPROMA, NGPBLKS, NFLEVL, NSPEC2
USE YOMMP , ONLY: NBSETLEV, NBSETSP
USE YOMDYN, ONLY: TSTEP
USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBU, NGRBV, NGRBT, NGRBQ, NGRBLNSP
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS
USE YOMGMV , ONLY : GMV,GMVS,YT0
USE YOMGFL , ONLY : GFL
USE YOM_YGFL , ONLY : YQ
IMPLICIT NONE

PRIVATE
PUBLIC nsmax_testvar, time_testvar, nstep_testvar, ltestspec, SAVE_TESTVAR

REAL(KIND=JPRB), SAVE :: time_testvar      ! Interval between outputs (hours)
INTEGER(KIND=JPIM), SAVE :: nstep_testvar  ! Interval between outputs (steps)
INTEGER(KIND=JPIM), SAVE :: nsmax_testvar  ! Spectral resolution for output
LOGICAL, SAVE :: ltestspec        ! Spectral output (grid point otherwise)

INTEGER(KIND=JPIM), SAVE :: igribgg(5), igribsp3(4), igribsp2(1)
TYPE(GRIB_HEADER), SAVE :: test_grib

#include "abor1.intfb.h"
#include "copy_spa2spec.intfb.h"
#include "write_grid_grib.intfb.h"
#include "write_spec_grib.intfb.h"

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SAVE_TESTVAR(kstep)

!     Purpose.
!     --------
!       Saves field for test of TL approximation.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    06-08-01
!        O.Spaniel    : 03-04-15 cleaning-ordering of declaration
!       C. Fischer  03-04-01 adapted calling sequences to Aladin impacts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! --------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kstep

INTEGER(KIND=JPIM) :: iflds, ii
CHARACTER(LEN=20) :: CL_CFILE
LOGICAL :: lcubic=.true.
LOGICAL :: llfpos
REAL(KIND=JPRB),ALLOCATABLE :: ZGRID(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPVOR(:,:), ZSPDIV(:,:), ZSP(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPEC(:,:,:), ZSPSP(:), ZSP1D(:,:)
TYPE(SPECTRAL_FIELD) :: YL_SPECTEST
INTEGER(KIND=JPIM) :: IVSETSC(1+2*NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "dir_trans.h"
END INTERFACE

! --------------------------------------

IF (LHOOK) CALL DR_HOOK('TESTVAR:SAVE_TESTVAR',0,ZHOOK_HANDLE)
llfpos=LFPOS
LFPOS=.false.
IF (LELAM) CALL ABOR1(' TESTVAR: lelam case not implemented ')
IF (kstep==0) CALL INIT_GRIB_TEST  ! local subroutine

IF ( MOD(kstep,nstep_testvar)==0 ) THEN
  IF (NCONF==131) THEN
    CL_CFILE(1:20)='TESTVAR/minXXggYYYhr'
  ELSEIF (NCONF==1) THEN
    CL_CFILE(1:20)='TESTVAR/traXXggYYYhr'
  ELSE
    CALL ABOR1('SAVE_TESTVAR: NCONF neither 1 nor 131')
  ENDIF
  IF (LTESTSPEC) CL_CFILE(14:15)='sp'
  WRITE(CL_CFILE(12:13),'(I2.2)')NUPTRA
  WRITE(CL_CFILE(16:18),'(I3.3)')NINT(kstep*tstep/3600.)

  iflds=4*NFLEVG+1
  ALLOCATE(ZGRID(NPROMA,iflds,NGPBLKS))
  ZGRID(:,         1:  NFLEVG,:)=GMV(:,:,YT0%MU,:)
  ZGRID(:,  NFLEVG+1:2*NFLEVG,:)=GMV(:,:,YT0%MV,:)
  ZGRID(:,2*NFLEVG+1:3*NFLEVG,:)=GMV(:,:,YT0%MT,:)
  ZGRID(:,3*NFLEVG+1:4*NFLEVG,:)=GFL(:,:,YQ%MP,:)
  ZGRID(:,4*NFLEVG+1,:)=GMVS(:,YT0%MSP,:)

  IF (LTESTSPEC) THEN
    CALL ALLOCATE_SPEC(YL_SPECTEST,nsmax_testvar,nsmax_testvar,4,1,0,igribsp3,igribsp2)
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

    CALL copy_spa2spec(4,1,0,ZSPEC,ZSPSP,ZSP1D,YL_SPECTEST)
    CALL WRITE_SPEC_GRIB(CL_CFILE,YL_SPECTEST)

    DEALLOCATE(ZSPEC)
    DEALLOCATE(ZSPSP)
    DEALLOCATE(ZSP1D)
    CALL DEALLOCATE_SPEC(YL_SPECTEST)
  ELSE
    CALL WRITE_GRID_GRIB(CL_CFILE,test_grib,igribgg,4,1,zgrid,lcubic)
  ENDIF

  DEALLOCATE(ZGRID)
ENDIF

LFPOS=llfpos

IF (LHOOK) CALL DR_HOOK('TESTVAR:SAVE_TESTVAR',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_TESTVAR

! ------------------------------------------------------------------

SUBROUTINE INIT_GRIB_TEST
CHARACTER(LEN=9) :: CL_CHEAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TESTVAR:INIT_GRIB_TEST',0,ZHOOK_HANDLE)
CALL allocate_grib_header(test_grib)
CL_CHEAD='lowres_gg'
CALL init_grib_header(CL_CHEAD,.true.,test_grib)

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

IF (LHOOK) CALL DR_HOOK('TESTVAR:INIT_GRIB_TEST',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_GRIB_TEST

! ------------------------------------------------------------------

END MODULE TESTVAR
