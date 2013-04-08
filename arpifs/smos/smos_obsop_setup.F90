subroutine smos_obsop_setup  

!**** Set CMEM configuration options through namelist 

!     J. Munoz Sabater   ECMWF  June 2010

!     1. Read CMEM parameterisation options 

!     SMOS_OBSOP_SETUP is called from SUVAR or CSEKF2


!**** Modules
use yomlun  , only: nulout,  nulnam

!* kind     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

use yomsmos , only: yd_smos_cmem
use yomcmempar

implicit none      

real (kind=jprb)    :: zhook_handle

#include "posnam.intfb.h"  
#include "namoptcmem.nam.h"
#include "namradcmem.nam.h"

if (lhook) call dr_hook ('SMOS_OBSOP_SETUP',0,zhook_handle)

!----------------------------
! 1.0 Default *SETUP* parameters
!----------------------------

! 1.1 Default model parameterization options (NAMOPT):

CIDIEL = 'Wang'
CITEFF = 'Wigneron'
CISMR = 'Fresnel'
CIRGHR = 'Choudhury'
CIVEG = 'Kirdyashev'
CIATM = 'Pellarin'
CITVEG = 'Tsurf'
CIDVEG = 'Tessel'
CITDIEL = 'Teff'

! Summarizes default options:

CNAMEID = CIDIEL(1:2)//CITEFF(1:2)//CISMR(1:2)//CIRGHR(1:2)//CIVEG(1:2)//CIATM(1:2)//CITVEG(1:2)//CIDVEG(1:2)

WRITE(NULOUT,*) 'Default options for CMEM are:',CNAMEID

! ----------------
! 2.0 read namelist
! ----------------

CALL POSNAM(NULNAM,'NAMOPTCMEM')
READ (NULNAM,NAMOPTCMEM)

 YD_SMOS_CMEM % CIDIEL = CIDIEL
 YD_SMOS_CMEM % CITEFF = CITEFF 
 YD_SMOS_CMEM % CISMR  = CISMR
 YD_SMOS_CMEM % CIRGHR = CIRGHR
 YD_SMOS_CMEM % CIVEG  = CIVEG
 YD_SMOS_CMEM % CIATM  = CIATM
 YD_SMOS_CMEM % CITDIEL= CITDIEL
 YD_SMOS_CMEM % CIDVEG = CIDVEG
 YD_SMOS_CMEM % CITVEG = CITVEG

CNAMEID = CIDIEL(1:2)//CITEFF(1:2)//CISMR(1:2)//CIRGHR(1:2)//CIVEG(1:2)//CIATM(1:2)//CITVEG(1:2)//CIDVEG(1:2)
WRITE(NULOUT,*) 'Parameterisation selected: :',CNAMEID

!-----------------------------------
! 3.0 Default *SETUP* rad parameters
!-----------------------------------
fghz=1.4

! ----------------
! 4.0 read namelist
! ----------------

CALL POSNAM(NULNAM,'NAMRADCMEM')
READ (NULNAM,NAMRADCMEM)

WRITE(NULOUT,*) 'Frequency of work for CMEM:',fghz

if (lhook) call dr_hook ('SMOS_OBSOP_SETUP',1,zhook_handle)

end subroutine smos_obsop_setup 
