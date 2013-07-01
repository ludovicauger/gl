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
USE YOMCT0,     ONLY : NPROC, NPRGPNS, NPRGPEW, NPRTRW ,NPRINTLEV, LMPOFF
USE YOMLUN,     ONLY : NULNAM, NULOUT, NULERR
USE YOMMP0,     ONLY : MYPROC, LEQ_REGIONS, LSYNC_TRANS, NCOMBFLEN
USE YOMMP,      ONLY : N_REGIONS_NS, N_REGIONS_EW, N_REGIONS
!!!USE YOMRIP,     ONLY : NINDAT, NSSSSS
USE YOMTRANS,   ONLY : NPROMATR
USE YOMCST,     ONLY : RA
USE YOMARG   , ONLY :  CUNMEXP
USE MPL_MODULE, ONLY : MPL_NPROC, MPL_MYRANK

IMPLICIT NONE

CHARACTER (LEN=4), INTENT(IN) :: CDEXPV

INTEGER(KIND=JPIM), ALLOCATABLE :: I_REGIONS(:)
INTEGER(KIND=JPIM) :: IMAX_RESOL
CHARACTER (LEN=35) ::  CLINE
LOGICAL :: LLOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "setup_trans0.h"
#include "sumpini.intfb.h"
#include "sulun.intfb.h"
#include "sumsc.intfb.h"
#include "suarg.intfb.h"
#include "suct0.intfb.h"
#include "ifs_constants.intfb.h"
#include "sudyna.intfb.h"
#include "sump0.intfb.h"
#include "suvar.intfb.h"
#include "sufa.intfb.h"
#include "suoph.intfb.h"
#include "suvwrk.intfb.h"
#include "su0phy.intfb.h"

CLINE='----------------------------------'
LLOOPS=.true.

LHOOK=.true.
IF (LHOOK) CALL DR_HOOK('IFS_INIT',0,ZHOOK_HANDLE)

CUNMEXP = CDEXPV

NPROC=MPL_NPROC()
MYPROC = MPL_MYRANK()
WRITE(NULOUT,*)'NPROC,MYPROC=',NPROC,MYPROC
WRITE(NULOUT,*) '--- End of MPL setup ----------------',CLINE

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

!*    Initialize YOMLUN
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

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files : names, FA, FDB --',CLINE
CALL SUOPH

!*    Initialize rwrk path names
WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
CALL SUVWRK(NULOUT)

!!!!*    Initialize constants
!!!WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
!!!CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
!!!CALL SUCST_IFSAUX

!*    Initialize control of physical parameterizations
WRITE(NULOUT,*) '-- Set up physical parameterizations ',CLINE
CALL SU0PHY(NULOUT)

! From sutrans
IMAX_RESOL=22
ALLOCATE(I_REGIONS(NPROC+2))
CALL SETUP_TRANS0(KOUT=NULOUT,KERR=NULERR,KPRGPNS=NPRGPNS,&
 & KPRGPEW=NPRGPEW,KPRTRW=NPRTRW,KPRINTLEV=NPRINTLEV,KMAX_RESOL=IMAX_RESOL,&
 & KPROMATR=NPROMATR,KCOMBFLEN=NCOMBFLEN,LDSYNC_TRANS=LSYNC_TRANS,&
 & LDMPOFF=LMPOFF,LDEQ_REGIONS=LEQ_REGIONS,&
 & K_REGIONS=I_REGIONS(:),K_REGIONS_NS=N_REGIONS_NS,K_REGIONS_EW=N_REGIONS_EW,&
 & PRAD=RA)
! now that we know the actual size of N_REGIONS we can allocate it and copy
! over values from the temporary location
ALLOCATE(N_REGIONS(1:N_REGIONS_NS))
N_REGIONS(1:N_REGIONS_NS)=I_REGIONS(1:N_REGIONS_NS)
DEALLOCATE(I_REGIONS)

IF (LHOOK) CALL DR_HOOK('IFS_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE IFS_INIT
