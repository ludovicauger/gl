SUBROUTINE IFS_INIT(CDEXPV)

! Initialization of IFS invoked from OOPS
! Initialises global modules, constants etc. and message passing





USE PARKIND1,   ONLY : JPRB, JPIM
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMCT0,     ONLY : LELAM, LGRIB_API, LOBS
USE YOMCT3,     ONLY : NSTEP
USE YOMLUN,     ONLY : NULNAM, NULOUT
USE YOMMP0,     ONLY : MYPROC, NPROC, NPRINTLEV,LOUTPUT
USE YOMNUD,     ONLY : LNUDG
USE YOMRIP0,    ONLY : NINDAT, NSSSSS
USE YOMOBS,     ONLY : LVDFTRAJ
USE GRIB_HANDLES_MOD, ONLY : READ_GRIB_SAMPLES
USE YOMARG,     ONLY : CNMEXP
USE INTDYN_MOD, ONLY : SUINTDYN
USE ENKF_MIX  , ONLY : SETUP_ENKF
USE YEMLBC_INIT,ONLY : SUELBC_INIT
USE SATS_MIX  , ONLY : SUSATS
USE MPL_MODULE, ONLY : MPL_NPROC, MPL_MYRANK
#ifdef WITH_FCKIT
USE FCKIT_LOG_MODULE, ONLY : LOG
#endif
#ifdef WITH_ATLAS
USE ATLAS_MODULE       , ONLY : ATLAS_LIBRARY
#endif

IMPLICIT NONE

CHARACTER (LEN=4), INTENT(IN), OPTIONAL :: CDEXPV

CHARACTER (LEN=35) ::  CLINE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suarg.intfb.h"
#include "suct0.intfb.h"
#include "suect0.intfb.h"
#include "suct1.intfb.h"
#include "sucst.intfb.h"
#include "sucst_ifsaux.h"
#include "sujfh.intfb.h"
#include "sudyna.intfb.h"
#include "sulun.intfb.h"
#include "sump0.intfb.h"
#include "sumpini.intfb.h"
#include "sumpini_prt.intfb.h"
#include "sumsc.intfb.h"
#include "suoph0.intfb.h"
#include "surinc.intfb.h"
#include "surip0.intfb.h"
#include "sutrans0.intfb.h"
#include "suetrans0.intfb.h"
#include "suvar.intfb.h"
#include "suvwrk.intfb.h"
#include "sufp_ctl.intfb.h"
#include "suppvi.intfb.h"
#include "sutim.intfb.h"
#include "suetldiag.intfb.h"
#include "suini.intfb.h"
#include "suacv.intfb.h"

IF (LHOOK) CALL DR_HOOK('IFS_INIT',0,ZHOOK_HANDLE)

CLINE='----------------------------------'

IF (PRESENT(CDEXPV)) CNMEXP = CDEXPV

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

NPROC=MPL_NPROC()
MYPROC=MPL_MYRANK()

!*    Initialize YOMLUN (sets up NULOUT and other constatns)
CALL SULUN
#ifdef WITH_FCKIT
IF(LOUTPUT) THEN
  CALL LOG%SET_FORTRAN_UNIT(UNIT=NULOUT,STYLE=LOG%PREFIX)
!  IF(MYPROC == 1) CALL LOG%ADD_STDOUT(STYLE=LOG%PREFIX)
ELSE
  CALL LOG%RESET()
ENDIF
CALL LOG%INFO('LOGGER RE-CONFIGURED BY IFS_INIT')
#endif
WRITE(NULOUT,*) '--- End of logical units setup ------',CLINE

!*    Prints quantities computed in SUMPINI (printings must be done after calling SULUN).
CALL SUMPINI_PRT

!*    Initialize machine-specific constants
WRITE(NULOUT,*) '--- Set up machine-specific constants',CLINE
CALL SUMSC(NULOUT)

!*   (Start) Initialize Universal constants
CALL SUCST_IFSAUX

!*    Get command line arguments
WRITE(NULOUT,*) '--- Set up command line arguments ---',CLINE
CALL SUARG

!*    Initialize level 0 control common
WRITE(NULOUT,*) '--- Set up control common 0 ---------',CLINE
CALL SUCT0(NULOUT)
IF (LELAM)  CALL SUECT0(NULOUT)

!*    Initialize level 1 control common
WRITE(NULOUT,*) '--- Set up control common 1 ---------',CLINE
CALL SUCT1

!*    Initialize full post processing module (data shared by all objects)
WRITE(NULOUT,*) '------ Set up F-post processing module ',CLINE
CALL SUFP_CTL

!*    Initialize vertical interpolator (used both by obs operators and post-processing)
WRITE(NULOUT,*) '---- Set up vertical interpolator ---',CLINE
CALL SUPPVI

! YOMCT3
NSTEP      = 0

! YOMOBS
LVDFTRAJ = .FALSE.

CALL SUACV(NULOUT)

! Initialize MASS VF Option
WRITE(NULOUT,*) '--- Set up MASS VF Option ---------',CLINE
CALL SUJFH

!*    Initialize dynamics: part A
WRITE(NULOUT,*) '--- Set up dynamics part A ---------',CLINE
CALL SUDYNA(NULOUT)

!*    Initialize message passing interface
WRITE(NULOUT,*) '--- Set up message passing interface ',CLINE
CALL SUMP0(NULOUT,NULNAM)

!*    Initialize control of variational assimilation
WRITE(NULOUT,*) '---- Set up variational assimilation ',CLINE
CALL SUVAR(NULOUT)

!*    Initialize rwrk path names
WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
CALL SUVWRK(NULOUT)

!*    DISABLED: Initialize nudging
LNUDG = .FALSE.
!WRITE(NULOUT,*) '------ Set up nudging ',CLINE
!CALL SUNUD(NULOUT)

!*    Initialize model time
WRITE(NULOUT,*) '------ Set up model time (YOMRIP0) --',CLINE
CALL SURIP0(NULOUT)  ! all but LASTRF will be over-written

!*    Initialize control of DFI
WRITE(NULOUT,*) '------ Set up DFI initialization ',CLINE
CALL SUINI

!*    Initialize constants
WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)  ! Should not have anything time-related
                                            ! Will be over-written anyway

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files : names, FA --',CLINE
IF (PRESENT(CDEXPV)) THEN
  CALL SUOPH0(CDEXPV)
!ELSE
! already called by suarg with cnmexp
!  CALL SUOPH0(CNMEXP)
ENDIF

!*    Initialize transform package
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
IF (LELAM) THEN
  CALL SUETRANS0('SETUP')
ELSE
  CALL SUTRANS0('SETUP')
ENDIF

!* Initialize YOMRINC (bit odd here but ...) MH
CALL SURINC

! Read GRIB API samples (templates)

IF(LGRIB_API) THEN
  CALL READ_GRIB_SAMPLES
ENDIF

!*    Initialize some structures used in the adiabatic model or some GP.. routines
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------'
CALL SUINTDYN

!*    Initialize computer time
WRITE(NULOUT,*) '------ Set up computer time ---------',CLINE
CALL SUTIM(NULOUT)

!*    Initialize control of different TL/AD diagnostics
CALL SUETLDIAG

!*     Initialize Atlas
#ifdef WITH_ATLAS
CALL ATLAS_LIBRARY%INITIALISE( COMM=MPL_COMM )
#endif

!*    Initialize Ensemble Kalman Filter options
WRITE(NULOUT,*) '--- Set up ENKF options ---------',CLINE
CALL SETUP_ENKF

!*    Initialize Augmented control variable options
WRITE(NULOUT,*) '--- Set up ENKF options ---------',CLINE
CALL SUACV(NULOUT)

!*    Initialize forcing by coarser model: part A
WRITE(NULOUT,*) '--- Set up forcing by coarser model part A ---------',CLINE
CALL SUELBC_INIT

!*    Initialize Satellites sensors
IF (.NOT.LOBS) THEN
  WRITE(NULOUT,*) '------ Set up satellites sensors -------',CLINE
  CALL SUSATS 
! For now, if (LOBS) SUSATS is still called in GETSATID
ENDIF

IF (LHOOK) CALL DR_HOOK('IFS_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE IFS_INIT
