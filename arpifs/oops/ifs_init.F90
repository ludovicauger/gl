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

subroutine ifs_init

use parkind1,   only : jprb, jpim
use yomhook,    only : lhook, dr_hook
use yomct0,     only : nproc, nprgpns, nprgpew, nprtrw ,nprintlev, lmpoff, &
                     & n_regions_ns, n_regions_ew, n_regions
use yomlun,     only : nulnam, nulout, nulerr
use yommp,      only : myproc, ncombflen, leq_regions, lsync_trans
use yomrip,     only : nindat, nsssss
use yomtrans,   only : npromatr
use yomcst,     only : ra
use mpl_module, only : mpl_nproc, mpl_myrank

implicit none

INTEGER(KIND=JPIM), ALLOCATABLE :: I_REGIONS(:)
INTEGER(KIND=JPIM) :: IMAX_RESOL
CHARACTER (LEN=35) ::  CLINE
LOGICAL :: LOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "setup_trans0.h"
END INTERFACE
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
LOOPS=.true.

LHOOK=.true.
IF (LHOOK) CALL DR_HOOK('IFS_INIT',0,ZHOOK_HANDLE)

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
CALL SUARG(LOOPS)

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
end subroutine ifs_init
