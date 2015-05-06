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
USE YOMCT0,     ONLY : LELAM
USE YOMCT3,     ONLY : NSTEP
USE YOMLUN,     ONLY : NULNAM, NULOUT
USE YOMMP0,     ONLY : MYPROC, NPROC, NPRINTLEV
USE YOMRIP0,    ONLY : NINDAT, NSSSSS
USE YOMINI,     ONLY : LDFI
USE YOMARPHY,   ONLY : YRARPHY
USE YOMOBS,     ONLY : LVDFTRAJ
USE YOMARG,     ONLY : CUNMEXP=>CNMEXP
USE YEMDIM,     ONLY : YREDIM
USE YEMDYN,     ONLY : YREDYN
USE YEMGEO,     ONLY : YREGEO
USE YEMGSL,     ONLY : YREGSL
USE YEMMP,      ONLY : YREMP
USE YOMVAR,     ONLY : LVARBC
USE MPL_MODULE, ONLY : MPL_NPROC, MPL_MYRANK

IMPLICIT NONE

CHARACTER (LEN=4), INTENT(IN) :: CDEXPV

CHARACTER (LEN=35) ::  CLINE
LOGICAL :: LLOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suarg.intfb.h"
#include "suct0.intfb.h"
#include "sucst.intfb.h"
#include "sucst_ifsaux.h"
#include "sujfh.intfb.h"
#include "sudyna.intfb.h"
#include "sufa.intfb.h"
#include "sulun.intfb.h"
#include "sump0.intfb.h"
#include "sumpini.intfb.h"
#include "sumpini_prt.intfb.h"
#include "sumsc.intfb.h"
#include "sunud.intfb.h"
#include "surip0.intfb.h"
#include "sutrans0.intfb.h"
#include "suvar.intfb.h"
#include "suvwrk.intfb.h"


LHOOK=.true.
IF (LHOOK) CALL DR_HOOK('IFS_INIT',0,ZHOOK_HANDLE)

CLINE='----------------------------------'
LLOOPS=.true.

CUNMEXP = CDEXPV

NPROC=MPL_NPROC()
MYPROC = MPL_MYRANK()

! This should move to model_mod.F90 !!!
ALLOCATE(YREDIM)
ALLOCATE(YREDYN)
ALLOCATE(YREGEO)
ALLOCATE(YREGSL)
ALLOCATE(YREMP)

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

!*    Initialize YOMLUN (sets up NULOUT and other constatns)
CALL SULUN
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

! YOMCT3
NSTEP      = 0

! YOMARPHY
YRARPHY%LMSE = .FALSE.

! YOMOBS
LVDFTRAJ = .FALSE.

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
IF (LVARBC) CALL ABOR1('IFS_INIT: OOPS not ready for VarBC')

!*    Initialize GRIB packing options
WRITE(NULOUT,*) '--- Set up GRIB packing options ---',CLINE
CALL SUFA

!*    Initialize rwrk path names
WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
CALL SUVWRK(NULOUT)

!*    Initialize nudging
WRITE(NULOUT,*) '------ Set up nudging ',CLINE
CALL SUNUD(NULOUT)

!*    Initialize model time
WRITE(NULOUT,*) '------ Set up model time (YOMRIP0) --',CLINE
CALL SURIP0(NULOUT)

!*    DISABLED: Initialize control of DFI
LDFI       = .FALSE.
!WRITE(NULOUT,*) '------ Set up DFI initialization ',CLINE
!CALL SUDFI

!*    Initialize constants
WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)

!*    Initialize transform package
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
IF (LELAM) THEN
  CALL ABOR1 ('SU0YOMA: SUETRANS0 is missing')
ELSE
  CALL SUTRANS0('SETUP')
ENDIF

IF (LHOOK) CALL DR_HOOK('IFS_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE IFS_INIT
