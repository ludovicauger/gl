!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

SUBROUTINE IFS_INIT(CDEXPV)

USE PARKIND1,   ONLY : JPRB, JPIM
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMCT0,     ONLY : LELAM, LR2D, NPRINTLEV
USE YOMCT3,     ONLY : NSTEP
USE YOMLUN,     ONLY : NULNAM, NULOUT, NULERR
USE YOMMP0,     ONLY : MYPROC, NPROC
USE YOMRIP,     ONLY : NINDAT, NSSSSS
USE YOMARG,     ONLY : CUNMEXP
USE INTDYN_MOD, ONLY : SUINTDYN
USE MPL_MODULE, ONLY : MPL_NPROC, MPL_MYRANK

IMPLICIT NONE

CHARACTER (LEN=4), INTENT(IN) :: CDEXPV

CHARACTER (LEN=35) ::  CLINE
LOGICAL :: LLOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ifs_constants.intfb.h"
#include "su0phy.intfb.h"
#include "suarg.intfb.h"
#include "suct0.intfb.h"
#include "sucst.intfb.h"
#include "sudyna.intfb.h"
#include "sufa.intfb.h"
#include "sulun.intfb.h"
#include "sumcc.intfb.h"
#include "sump0.intfb.h"
#include "sumpini.intfb.h"
#include "sumsc.intfb.h"
#include "sunud.intfb.h"
#include "surip.intfb.h"
#include "sutrans0.intfb.h"
#include "suvar.intfb.h"
#include "suvwrk.intfb.h"

#include "sucst_ifsaux.h"

CLINE='----------------------------------'
LLOOPS=.true.

LHOOK=.true.
IF (LHOOK) CALL DR_HOOK('IFS_INIT',0,ZHOOK_HANDLE)

CUNMEXP = CDEXPV

NPROC=MPL_NPROC()
MYPROC = MPL_MYRANK()

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

!*    Initialize YOMLUN (sets up NULOUT and other constatns)
CALL SULUN
WRITE(NULOUT,*) '--- End of logical units setup ------',CLINE

!*    Initialize machine-specific constants
WRITE(NULOUT,*) '--- Set up machine-specific constants',CLINE
CALL SUMSC(NULOUT)

!*    Get command line arguments
WRITE(NULOUT,*) '--- Set up command line arguments ---',CLINE
CALL SUARG(LLOOPS)

!*    Initialize level 0 control common
WRITE(NULOUT,*) '--- Set up control common 0 ---------',CLINE
CALL SUCT0(NULOUT)

call ifs_constants
  
!*    Initialize dynamics: part A
WRITE(NULOUT,*) '--- Set up dynamics part A ---------',CLINE
CALL SUDYNA(NULOUT)

!*    Initialize message passing interface
WRITE(NULOUT,*) '--- Set up message passing interface ',CLINE
CALL SUMP0(NULOUT,NULNAM)

!*    Initialize control of variational assimilation
WRITE(NULOUT,*) '---- Set up variational assimilation ',CLINE
CALL SUVAR(NULOUT)

!*    Initialize GRIB packing options
WRITE(NULOUT,*) '--- Set up GRIB packing options ---',CLINE
CALL SUFA

!!!!*    Initialize GRIB coding parameters
!!!WRITE(NULOUT,*) '---- Set up files : GRIB parameters -',CLINE
!!!CALL SUGRIB

!*    Initialize rwrk path names
WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
CALL SUVWRK(NULOUT)

!*    Initialize nudging
WRITE(NULOUT,*) '------ Set up nudging ',CLINE
CALL SUNUD(NULOUT)

IF (.NOT.LR2D) THEN
  !*    Initialize special keys for the climate version
  WRITE(NULOUT,*) '---- Set up MCC climate model keys --',CLINE
  CALL SUMCC(NULOUT)
ENDIF

!J----
!J ---copied from su0yoma (was in fields_io_mod----
!*    Initialize model time
WRITE(NULOUT,*) '------ Set up model time ------------',CLINE
CALL SURIP(NULOUT)

!!!!*    Initialize constants
WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
CALL SUCST_IFSAUX

!*    Initialize control of physical parameterizations
WRITE(NULOUT,*) '-- Set up physical parameterizations ',CLINE
CALL SU0PHY(NULOUT)

!*    Initialize transform package
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
IF (LELAM) THEN
  CALL ABOR1 ('SU0YOMA: SUETRANS0 is missing')
ELSE
  CALL SUTRANS0('SETUP')
ENDIF

!*    Initialize some structures used in the adiabatic model or some GP.. routines
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------',CLINE
CALL SUINTDYN

IF (LHOOK) CALL DR_HOOK('IFS_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE IFS_INIT
