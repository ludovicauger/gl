SUBROUTINE SMOS_OBSOP_SETUP  

!**** Set CMEM configuration options through namelist 

!     J. Munoz Sabater   ECMWF  June 2010

!     1. Read CMEM parameterisation options 

!     SMOS_OBSOP_SETUP is called from SUVAR or CSEKF2

!     Modifications:  Nov-2012 --> Introduced namelist to read configuration of observations used for monitoring/assimilation

!**** Modules
USE YOMLUN  , ONLY: NULOUT,  NULNAM

!* kind     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK,   DR_HOOK
USE YOMCT0   ,ONLY: LSCREEN
USE YOMSMOS , ONLY: YD_SMOS_CMEM, NANG_MAX, NSMOS_MAX, DELTA_ANG, NPOL_MAX, NSMOS_ANG
USE YOMCMEMPAR

IMPLICIT NONE      

REAL (KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER*100                      :: CRQFILE='request_smos'
REAL   (KIND=JPRB), DIMENSION(160) :: INCIDENCE_ANGLE
INTEGER(KIND=JPIM)                 :: NO_ANGLES
INTEGER(KIND=JPIM)                 :: WATER_FRACTION
INTEGER(KIND=JPIM)                 :: SMOS_IF         ! smos info flag 025174 flag table entry
INTEGER(KIND=JPIM), DIMENSION(  4) :: POLARISATION
INTEGER(KIND=JPIM)                 :: IO_STATUS
REAL   (KIND=JPRB)                 :: DELTA
LOGICAL                            :: LSMOSIDS


NAMELIST/CONFIG_OBS_SMOS/ NO_ANGLES,DELTA,POLARISATION,INCIDENCE_ANGLE,WATER_FRACTION,SMOS_IF,LSMOSIDS

#include "posnam.intfb.h"  
#include "namoptcmem.nam.h"
#include "namradcmem.nam.h"

IF (LHOOK) CALL DR_HOOK ('SMOS_OBSOP_SETUP',0,ZHOOK_HANDLE)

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
FGHZ=1.4

! ----------------
! 4.0 read namelist
! ----------------

CALL POSNAM(NULNAM,'NAMRADCMEM')
READ (NULNAM,NAMRADCMEM)

WRITE(NULOUT,*) 'Frequency of work for CMEM:',fghz

! ---------------------------------------------------------------
! 5.0 read namelist observations for SMOS in the first trajectory
! ---------------------------------------------------------------

IF(LSCREEN) THEN

  !Initialize variables
  POLARISATION(:)=-999
  INCIDENCE_ANGLE(:)=-999.

  OPEN(40,FILE=TRIM(CRQFILE),IOSTAT=IO_STATUS,STATUS='OLD')
  IF(IO_STATUS /= 0) THEN
    WRITE(NULOUT,*) 'OPEN ERROR ',IO_STATUS,' ON FILE ',CRQFILE
    CALL EXIT(2)
  ENDIF
  READ (40,NML=CONFIG_OBS_SMOS)

  ! Definition of global variables
  NPOL_MAX=COUNT(POLARISATION>=0)
  NANG_MAX=NO_ANGLES
  NSMOS_MAX=NANG_MAX*NPOL_MAX
  ALLOCATE(NSMOS_ANG(COUNT(INCIDENCE_ANGLE>=0)))
  NSMOS_ANG=INCIDENCE_ANGLE(1:SIZE(NSMOS_ANG))
  DELTA_ANG=DELTA

  WRITE(NULOUT,*) 'Configuration of the SMOS obs in the IFS:' 
  WRITE(NULOUT,*) '*****************************************'
  WRITE(NULOUT,*) 'Number of angles:',NO_ANGLES,NANG_MAX
  WRITE(NULOUT,*) 'Offset:',DELTA,DELTA_ANG
  WRITE(NULOUT,*) 'Polarisations:',POLARISATION,NPOL_MAX
  WRITE(NULOUT,*) 'Incidence angles:',INCIDENCE_ANGLE,NSMOS_ANG
  WRITE(NULOUT,*) 'Water fraction allowed',WATER_FRACTION
  WRITE(NULOUT,*) 'Field of view:',SMOS_IF
  WRITE(NULOUT,*) 'filtered light NRT:',LSMOSIDS

  CLOSE(40)

ENDIF

IF (LHOOK) CALL DR_HOOK ('SMOS_OBSOP_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE SMOS_OBSOP_SETUP 
