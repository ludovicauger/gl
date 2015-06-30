SUBROUTINE MWAVE_WRAPPER (YDGP5, YDGP, LDSCREEN, LDTL, LDAD, KSET )    
              
! Interface between hop/tl/ad and the mwave/ad/tl routines, necessary now that
! mwave is called in the observation operator and not directly in the
! physics. This function serves direct, TL and AD purposes, with the presence or
! absence of optional arguments determining the behaviour.
!
! Physics variables are passed in using pointers to the original arrays
! (e.g. the arguments of this routine). In particular, this means that adjoint 
! perturbations are "passed out" of the routine by updating the original variable
! directly. All other I/O for this operator (e.g. TBs, screening flags, observation 
! error, bias correction) goes via the ODB, using the functions mwave_put, 
! mwave_get etc.
   
! MWAVE_WRAPPER is called from HOP/TL/AD

! A. Geer   Jan 2011  First version
! P. Towers Jan 2014  Workaround for memory problems on Cray
! A. Geer   Jun 2015  First use of GOM_PLUS, replacing a million arguments and global modules.
       
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK

USE YOMMWAVE, ONLY: MWAVE_RAD_TYPE, MWAVE_PHYS_TYPE, LDMWAVE_TEST
USE PARMWAVE, ONLY: NMAX_CHAN
USE GOM_PLUS, ONLY: TYPE_GOM_PLUS, IH

IMPLICIT NONE

TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5     ! model variables at observation locations
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP   ! model variables - TL or AD
LOGICAL,  INTENT(IN), OPTIONAL :: LDSCREEN  ! Do one-off screening and other preparations 
LOGICAL, INTENT(IN), OPTIONAL :: LDTL, LDAD
INTEGER (KIND=JPIM), INTENT(IN), OPTIONAL :: KSET

LOGICAL :: LLSCREEN, LLTL, LLAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER (KIND=JPIM)       :: JOBS

TYPE (MWAVE_RAD_TYPE)  :: YL_MWAVE_RAD (YDGP5%NDLEN)   
TYPE (MWAVE_PHYS_TYPE) :: YL_MWAVE_PHYS_FW (YDGP5%NDLEN)
TYPE (MWAVE_PHYS_TYPE) :: YL_MWAVE_PHYS (YDGP5%NDLEN) 
REAL (KIND=JPRB), DIMENSION(YDGP5%NDLEN), TARGET :: ZLS, ZCI, ZOROG
  
#include "mwave_get.intfb.h"
#include "mwave_put.intfb.h"
#include "mwave_put_tl.intfb.h"
#include "mwave_get_tl.intfb.h"
#include "mwave_get_ad.intfb.h"
#include "mwave_screen.intfb.h"
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"
#include "mwave_obsop_test.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_WRAPPER',0,ZHOOK_HANDLE)

ZLS   = 0.0_JPRB
ZCI   = 0.0_JPRB
ZOROG = 0.0_JPRB

! Decide if alternative behaviour required: TL or AD or screening 
LLTL=.FALSE.
IF(PRESENT(LDTL)) LLTL=LDTL 
LLAD=.FALSE.
IF(PRESENT(LDAD)) LLAD=LDAD .AND. PRESENT(KSET) 
LLSCREEN=.FALSE.
IF(PRESENT(LDSCREEN)) LLSCREEN = LDSCREEN


! Get observational data from ODB
IF(LLSCREEN) THEN
  CALL MWAVE_GET(YDGP5%NDLEN, YL_MWAVE_RAD)
ELSEIF(LLAD) THEN
  CALL MWAVE_GET_AD(YDGP5%NDLEN, YL_MWAVE_RAD)
ELSE 
  ! For both tl and non-screen forward
  CALL MWAVE_GET_TL(YDGP5%NDLEN, YL_MWAVE_RAD) 
ENDIF

! Prepare input arrays
DO JOBS = 1, YDGP5%NDLEN

  ! See yommmwave.F90 for units:
  YL_MWAVE_PHYS_FW (JOBS) % P   => YDGP5%PRESF (JOBS,1:YDGP5%NFLEVG,IH) 
  YL_MWAVE_PHYS_FW (JOBS) % PH  => YDGP5%PRESH (JOBS,0:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % T   => YDGP5%TF    (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % Z   => YDGP5%GEOPF (JOBS,1:YDGP5%NFLEVG,IH)  
  YL_MWAVE_PHYS_FW (JOBS) % Q   => YDGP5%QF    (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % RFL => YDGP5%RFL   (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % SFL => YDGP5%SFL   (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % CRFL=> YDGP5%CRFL  (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % CSFL=> YDGP5%CSFL  (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % PFRC=> YDGP5%PFRC  (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % CWC => YDGP5%CLWD  (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % CIC => YDGP5%CIWD  (JOBS,1:YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % CC  => YDGP5%CCD   (JOBS,1:YDGP5%NFLEVG,IH)

  YL_MWAVE_PHYS_FW (JOBS) % U10  => YDGP5%UF   (JOBS,YDGP5%NFLEVG,IH) 
  YL_MWAVE_PHYS_FW (JOBS) % V10  => YDGP5%VF   (JOBS,YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % T2M  => YDGP5%TF   (JOBS,YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % Q2M  => YDGP5%QF   (JOBS,YDGP5%NFLEVG,IH)
  YL_MWAVE_PHYS_FW (JOBS) % TSK  => YDGP5%TS   (JOBS,IH)
  YL_MWAVE_PHYS_FW (JOBS) % LSM  => YDGP5%LS   (JOBS,IH)
  YL_MWAVE_PHYS_FW (JOBS) % SIM  => YDGP5%CI   (JOBS,IH)
  YL_MWAVE_PHYS_FW (JOBS) % OROG => YDGP5%OROG (JOBS,IH) 

  IF (LLTL .OR. LLAD) THEN

    YL_MWAVE_PHYS (JOBS) % P   => YDGP%PRESF (JOBS,1:YDGP5%NFLEVG,IH) 
    YL_MWAVE_PHYS (JOBS) % PH  => YDGP%PRESH (JOBS,0:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % T   => YDGP%TF    (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % Z   => YDGP%GEOPF (JOBS,1:YDGP5%NFLEVG,IH)  
    YL_MWAVE_PHYS (JOBS) % Q   => YDGP%QF    (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % RFL => YDGP%RFL   (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % SFL => YDGP%SFL   (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % CRFL=> YDGP%CRFL  (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % CSFL=> YDGP%CSFL  (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % PFRC=> YDGP%PFRC  (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % CWC => YDGP%CLWD  (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % CIC => YDGP%CIWD  (JOBS,1:YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % CC  => YDGP%CCD   (JOBS,1:YDGP5%NFLEVG,IH)

    YL_MWAVE_PHYS (JOBS) % U10  => YDGP%UF   (JOBS,YDGP5%NFLEVG,IH) 
    YL_MWAVE_PHYS (JOBS) % V10  => YDGP%VF   (JOBS,YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % T2M  => YDGP%TF   (JOBS,YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % Q2M  => YDGP%QF   (JOBS,YDGP5%NFLEVG,IH)
    YL_MWAVE_PHYS (JOBS) % TSK  => YDGP%TS   (JOBS,IH)
    YL_MWAVE_PHYS (JOBS) % LSM  => YDGP%LS   (JOBS,IH)
    YL_MWAVE_PHYS (JOBS) % SIM  => YDGP%CI   (JOBS,IH)
    YL_MWAVE_PHYS (JOBS) % OROG => YDGP%OROG (JOBS,IH)

  ENDIF  

ENDDO

! Call observation operators
IF (LLSCREEN) THEN

  ! Screening incl. forward operator
  CALL MWAVE_SCREEN (YDGP5%NDLEN, YDGP5%NFLEVG, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_RAD)

ELSEIF ( (.NOT. LLTL) .AND. (.NOT. LLAD) ) THEN

  ! Basic forward operator for updates
  CALL MWAVE_OBSOP  (YDGP5%NDLEN, YDGP5%NFLEVG, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_RAD)

ELSEIF (LLTL) THEN

  ! Tangent linear
  CALL MWAVE_OBSOP_TL (YDGP5%NDLEN, YDGP5%NFLEVG, NMAX_CHAN, &
    & YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)     

  IF (LDMWAVE_TEST) THEN
    CALL MWAVE_OBSOP_TEST (YDGP5%NDLEN, YDGP5%NFLEVG, NMAX_CHAN, &
      & YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)   
  ENDIF

ELSEIF (LLAD) THEN

  ! Adjoint  
  CALL MWAVE_OBSOP_AD (YDGP5%NDLEN, YDGP5%NFLEVG, NMAX_CHAN, KSET, &
    & YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)

ENDIF

! Store observation-related information to odb
IF ( (.NOT. LLTL) .AND. (.NOT. LLAD) ) THEN
  CALL MWAVE_PUT(YDGP5%NDLEN, YL_MWAVE_RAD)
ELSEIF (LLTL) THEN
  CALL MWAVE_PUT_TL(YDGP5%NDLEN, YL_MWAVE_RAD)
ELSEIF (LLAD) THEN
  ! adjoint - do nothing 
ENDIF

IF (LHOOK) CALL DR_HOOK ('MWAVE_WRAPPER',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_WRAPPER
