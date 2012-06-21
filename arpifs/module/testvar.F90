MODULE TESTVAR

!     Purpose.
!     --------
!       Setup for tests of variational assimilation components.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original    20-11-03
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NSMAX
USE YOMDYN  , ONLY: TSTEP
USE YOMLUN  , ONLY: NULOUT, NULNAM

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC SETUP_TESTVAR, &
 & ntestvar,ltltest,ladtest,lgrtest,lcvtest,ltestinc, &
 & nstop_tltest, nphys_tltest, &
 & nsmax_testinc, nstep_testinc, &
 & ltestadj  

LOGICAL :: ltltest   ! Run test of tangent linear model
LOGICAL :: ladtest   ! Run test of adjoint
LOGICAL :: lgrtest   ! Run gradient test
LOGICAL :: lcvtest   ! Run test of change of variable (inverse and adjoint)
LOGICAL :: ltestinc  ! Save fields for test of incremental 4D-Var
LOGICAL :: ltestadj  ! Test of adjoint is being run (internal switch)

INTEGER(KIND=JPIM) :: ntestvar       ! Controls when tests are performed:
                            ! 0 - No tests
                            ! 1 - Tests run before minimisation
                            ! 2 - Tests run after  minimisation
                            ! 1 - Tests run before and after minimisation

INTEGER(KIND=JPIM) :: nstop_tltest   ! Number of time-steps to run TL test for
INTEGER(KIND=JPIM) :: nphys_tltest   ! Type of physics used in TL test:
                            ! 0 - No physics in NL or TL models
                            ! 1 - Only physics available in TL model is used
                            !     NL model
                            ! 2 - All physics available in each model is used

INTEGER(KIND=JPIM) :: nsmax_testinc  ! Output resolution of incr. 4D-Var test
INTEGER(KIND=JPIM) :: nstep_testinc  ! Interval (in steps) of incr. 4D-Var test
REAL(KIND=JPRB) :: time_testinc      ! Interval (in hours) of incr. 4D-Var test

NAMELIST/NAMTESTVAR/ntestvar,ltltest,ladtest,lgrtest,lcvtest,ltestinc, &
 & nstop_tltest,nphys_tltest,nsmax_testinc,time_testinc  

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SETUP_TESTVAR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TESTVAR:SETUP_TESTVAR',0,ZHOOK_HANDLE)

ntestvar=0
ltltest =.false.
ladtest =.false.
lgrtest =.false.
lcvtest =.false.
ltestinc=.false.
ltestadj=.false.
nstop_tltest=-1
nphys_tltest=0

CALL POSNAM(NULNAM,'NAMTESTVAR')
READ(NULNAM,NAMTESTVAR)

WRITE(NULOUT,*)'NTESTVAR, LTESTINC= ',NTESTVAR, LTESTINC
WRITE(NULOUT,*)'LCVTEST, LTLTEST, LADTEST, LGRTEST= ', &
              & LCVTEST, LTLTEST, LADTEST, LGRTEST  

IF (ltltest) THEN
  WRITE(NULOUT,*)'NSTOP_TLTEST=',nstop_tltest,' NPHYS_TLTEST=',nphys_tltest
ENDIF

IF (ltestinc) THEN
  IF (nsmax_testinc>NSMAX) CALL ABOR1('SETUP_TESTVAR: nsmax_testinc>NSMAX')
  nstep_testinc=NINT(time_testinc*3600./TSTEP)
  WRITE(NULOUT,*)'TIME_TESTINC, NSTEP_TESTINC, NSMAX_TESTINC=', &
   & time_testinc, nstep_testinc, nsmax_testinc  
ENDIF

IF (LHOOK) CALL DR_HOOK('TESTVAR:SETUP_TESTVAR',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP_TESTVAR

! ------------------------------------------------------------------

END MODULE TESTVAR
