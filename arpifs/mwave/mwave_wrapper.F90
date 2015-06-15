SUBROUTINE MWAVE_WRAPPER (KDLEN, KLEN, KLEV, &
 & PRESF5, PRESH5, PTF5, PGEOPF5, &
 & PQF5, PRFL5, PSFL5, PCRFL5, PCSFL5, PFRC5, PCLWF5, PCIWF5, PCCF5, &
 & PU10M5, PV10M5, PT2M5, PQ2M5, PTS5, PLS5, PCI5, POROG5, &
 & PRESF, PRESH, PTF, PGEOPF, &
 & PQF, PRFL, PSFL, PCRFL, PCSFL, PFRC, PCLWF, PCIWF, PCCF, &
 & PU10M, PV10M, PT2M, PQ2M, PTS, &
 & LDTL, LDAD, KSET )    
              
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
       
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,  ONLY: LHOOK, DR_HOOK

USE YOMCT0,   ONLY: LSCREEN
USE YOMMWAVE, ONLY: MWAVE_RAD_TYPE, MWAVE_PHYS_TYPE, LDMWAVE_TEST
USE PARMWAVE, ONLY: NMAX_CHAN

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KDLEN, KLEN, KLEV

REAL (KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,KLEV), TARGET :: &
  & PRESF5, PGEOPF5

REAL (KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,0:KLEV), TARGET :: &
  & PRESH5, PTF5, PQF5, PRFL5, PSFL5, PCRFL5, PCSFL5, PFRC5, PCLWF5, PCIWF5, PCCF5

REAL (KIND=JPRB), INTENT(IN), DIMENSION(KDLEN), TARGET :: &
  & PU10M5, PV10M5, PT2M5, PQ2M5, PTS5, PLS5, PCI5, POROG5

REAL (KIND=JPRB), INTENT(INOUT), DIMENSION(KDLEN,KLEV), TARGET, OPTIONAL :: &
  & PRESF, PGEOPF, PTF, PQF, PRFL, PSFL, PCRFL, PCSFL, PFRC, PCLWF, PCIWF, PCCF

REAL (KIND=JPRB), INTENT(INOUT), DIMENSION(KDLEN,0:KLEV), TARGET, OPTIONAL :: &
  & PRESH

REAL (KIND=JPRB), INTENT(INOUT), DIMENSION(KDLEN), TARGET, OPTIONAL :: &
  & PU10M, PV10M, PT2M, PQ2M, PTS

LOGICAL, INTENT(IN), OPTIONAL :: LDTL, LDAD
INTEGER (KIND=JPIM), INTENT(IN), OPTIONAL :: KSET

LOGICAL :: LLTL, LLAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER (KIND=JPIM)       :: JOBS

TYPE (MWAVE_RAD_TYPE)  :: YL_MWAVE_RAD (KLEN)   
TYPE (MWAVE_PHYS_TYPE) :: YL_MWAVE_PHYS_FW (KLEN)
TYPE (MWAVE_PHYS_TYPE) :: YL_MWAVE_PHYS (KLEN) 
REAL (KIND=JPRB), DIMENSION(KLEN), TARGET :: ZLS, ZCI, ZOROG
  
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

! Decide if TL or AD behaviour 
LLTL = PRESENT(LDTL) 
LLAD = PRESENT(LDAD) .AND. PRESENT(KSET) 

! Get observational data from ODB
IF(LSCREEN) THEN
  CALL MWAVE_GET(KLEN, YL_MWAVE_RAD)
ELSEIF(LLAD) THEN
  CALL MWAVE_GET_AD(KLEN, YL_MWAVE_RAD)
ELSE 
  ! For both tl and non-screen forward
  CALL MWAVE_GET_TL(KLEN, YL_MWAVE_RAD) 
ENDIF

! Prepare input arrays
DO JOBS = 1, KLEN

  ! See yommmwave.F90 for units:
  YL_MWAVE_PHYS_FW (JOBS) % P   => PRESF5  (JOBS,1:KLEV) 
  YL_MWAVE_PHYS_FW (JOBS) % PH  => PRESH5  (JOBS,0:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % T   => PTF5    (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % Z   => PGEOPF5 (JOBS,1:KLEV)  
  YL_MWAVE_PHYS_FW (JOBS) % Q   => PQF5    (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % RFL => PRFL5   (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % SFL => PSFL5   (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % CRFL=> PCRFL5  (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % CSFL=> PCSFL5  (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % PFRC=> PFRC5   (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % CWC => PCLWF5  (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % CIC => PCIWF5  (JOBS,1:KLEV)
  YL_MWAVE_PHYS_FW (JOBS) % CC  => PCCF5   (JOBS,1:KLEV)

  YL_MWAVE_PHYS_FW (JOBS) % U10  => PU10M5 (JOBS) 
  YL_MWAVE_PHYS_FW (JOBS) % V10  => PV10M5 (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % T2M  => PT2M5  (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % Q2M  => PQ2M5  (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % TSK  => PTS5   (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % LSM  => PLS5   (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % SIM  => PCI5   (JOBS)
  YL_MWAVE_PHYS_FW (JOBS) % OROG => POROG5 (JOBS) 

  IF (LLTL .OR. LLAD) THEN

    YL_MWAVE_PHYS (JOBS) % P   => PRESF  (JOBS,1:KLEV) 
    YL_MWAVE_PHYS (JOBS) % PH  => PRESH  (JOBS,0:KLEV)
    YL_MWAVE_PHYS (JOBS) % T   => PTF    (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % Z   => PGEOPF (JOBS,1:KLEV)  
    YL_MWAVE_PHYS (JOBS) % Q   => PQF    (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % RFL => PRFL   (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % SFL => PSFL   (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % CRFL=> PCRFL  (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % CSFL=> PCSFL  (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % PFRC=> PFRC   (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % CWC => PCLWF  (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % CIC => PCIWF  (JOBS,1:KLEV)
    YL_MWAVE_PHYS (JOBS) % CC  => PCCF   (JOBS,1:KLEV)

    YL_MWAVE_PHYS (JOBS) % U10  => PU10M (JOBS) 
    YL_MWAVE_PHYS (JOBS) % V10  => PV10M (JOBS)
    YL_MWAVE_PHYS (JOBS) % T2M  => PT2M  (JOBS)
    YL_MWAVE_PHYS (JOBS) % Q2M  => PQ2M  (JOBS)
    YL_MWAVE_PHYS (JOBS) % TSK  => PTS   (JOBS)
    YL_MWAVE_PHYS (JOBS) % LSM  => ZLS   (JOBS)
    YL_MWAVE_PHYS (JOBS) % SIM  => ZCI   (JOBS)
    YL_MWAVE_PHYS (JOBS) % OROG => ZOROG (JOBS)

  ENDIF  

ENDDO

! Call observation operators
IF (LSCREEN) THEN

  ! Screening incl. forward operator
  CALL MWAVE_SCREEN (KLEN, KLEV, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_RAD)

ELSEIF ( (.NOT. LLTL) .AND. (.NOT. LLAD) ) THEN

  ! Basic forward operator for updates
  CALL MWAVE_OBSOP  (KLEN, KLEV, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_RAD)

ELSEIF (LLTL) THEN

  ! Tangent linear
  CALL MWAVE_OBSOP_TL (KLEN, KLEV, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)     
  IF (LDMWAVE_TEST) THEN
    CALL MWAVE_OBSOP_TEST (KLEN, KLEV, NMAX_CHAN, YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)   
  ENDIF

ELSEIF (LLAD) THEN

  ! Adjoint  
  CALL MWAVE_OBSOP_AD (KLEN, KLEV, NMAX_CHAN, KSET, YL_MWAVE_PHYS_FW, YL_MWAVE_PHYS, YL_MWAVE_RAD)

ENDIF

! Store observation-related information to odb
IF ( (.NOT. LLTL) .AND. (.NOT. LLAD) ) THEN
  CALL MWAVE_PUT(KLEN, YL_MWAVE_RAD)
ELSEIF (LLTL) THEN
  CALL MWAVE_PUT_TL(KLEN, YL_MWAVE_RAD)
ELSEIF (LLAD) THEN
  ! adjoint - do nothing 
ENDIF

IF (LHOOK) CALL DR_HOOK ('MWAVE_WRAPPER',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_WRAPPER
