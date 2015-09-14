SUBROUTINE COUPLNEMO(YDGEM,KSTEP)
!
!**** *COUPLNEMO*  - Run the NEMO model.
!
!     Purpose.
!     --------
!       Update the NEMO ocean state by calling the time
!       stepping routine of NEMO until it is uptodate.
!
!**   Interface.
!     ----------
!       *CALL*  *COUPLNEMO(KSTEP)*
!
!     Input:
!     -----
!
!     Output:
!     ------
!
!     Method:
!     ------
!       
!     Externals:
!     ---------
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!       K. Mogensen, ECMWF
!
!     Modifications.
!     --------------
!       S. Keeley + K. Mogensen Januar 2012 update to support LIM2.
!       T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!       K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -----------------------------------------------------------
   
USE YOMGEM   , ONLY : TGEM
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_COMM
USE YOMCT0   , ONLY : NFRCO
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMRIP   , ONLY : YRRIP
USE YOMGCO   , ONLY : STRSU, STRSV, FCHAS, FRSOS, FHUMS
USE YOMMCC   , ONLY : YRMCC
! NEMO time step control
USE YOMNEMO  , ONLY : NEMOCSTEP, NEMONSTEP

!     -----------------------------------------------------------

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP 

!     -----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRD) :: ZFCHAS(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZFRSOS(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZSTRSU(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZSTRSV(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZFHUMS(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZFACT
INTEGER(KIND=JPIM) :: JL, JSTPNEMO
INTEGER(KIND=JPIM) :: IDATE, ITIME

!     -----------------------------------------------------------

#include "sugco0.intfb.h"

!     -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COUPLNEMO',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, &
 & DQDT_ICE=>YRMCC%DQDT_ICE, EVAP_ICE=>YRMCC%EVAP_ICE, EVAP_TOT=>YRMCC%EVAP_TOT, &
 & LCC_OCE=>YRMCC%LCC_OCE, LMCCDYNSEAICE=>YRMCC%LMCCDYNSEAICE, &
 & LNEMOFLUXNC=>YRMCC%LNEMOFLUXNC, OCERUNOFF=>YRMCC%OCERUNOFF, &
 & PRCP_LIQ=>YRMCC%PRCP_LIQ, PRCP_SOL=>YRMCC%PRCP_SOL, QNS__ICE=>YRMCC%QNS__ICE, &
 & QNS__OCE=>YRMCC%QNS__OCE, QS___ICE=>YRMCC%QS___ICE, QS___OCE=>YRMCC%QS___OCE, &
 & RUNOFF=>YRMCC%RUNOFF, TAUX_ICE=>YRMCC%TAUX_ICE, TAUX_OCE=>YRMCC%TAUX_OCE, &
 & TAUY_ICE=>YRMCC%TAUY_ICE, TAUY_OCE=>YRMCC%TAUY_OCE, TCC_OCE=>YRMCC%TCC_OCE, &
 & TSTEP=>YRRIP%TSTEP,LNEMOATMFLDS=>YRMCC%LNEMOATMFLDS,&
 & TSK_ATM=>YRMCC%TSK_ATM,SST_ATM=>YRMCC%SST_ATM)
!     -----------------------------------------------------------

! Normalize the data

IF (LMCCDYNSEAICE) THEN

   ZFACT=1.0_JPRD/NFRCO
   ! East-west stress ocean
   TAUX_OCE(:)=TAUX_OCE(:)*ZFACT
   ! North-south stress ocean
   TAUY_OCE(:)=TAUY_OCE(:)*ZFACT
   ! East-west stress ice
   TAUX_ICE(:)=TAUX_ICE(:)*ZFACT
   ! North-south stress ice
   TAUY_ICE(:)=TAUY_ICE(:)*ZFACT
   ! Net downward surface solar radiation over ocean
   QS___OCE(:)=QS___OCE(:)*ZFACT
   ! Net downward surface solar radiation over sea-ice
   QS___ICE(:)=QS___ICE(:)*ZFACT
   ! Net downward surface non-solar heat flux over ocean
   QNS__OCE(:)=QNS__OCE(:)*ZFACT
   ! Net downward surface non-solar radiation over sea-ice 
   QNS__ICE(:)=QNS__ICE(:)*ZFACT
   ! Liquid precip (rain)
   PRCP_LIQ(:)=PRCP_LIQ(:)*ZFACT
   ! Solid precip (snow)
   PRCP_SOL(:)=PRCP_SOL(:)*ZFACT
   ! Total evaporation
   EVAP_TOT(:)=EVAP_TOT(:)*ZFACT
   ! Ice evaporation (sublimation)
   EVAP_ICE(:)=EVAP_ICE(:)*ZFACT
   ! Non-solar heat flux derivative (dQ/dT) over ice
   DQDT_ICE(:)=DQDT_ICE(:)*ZFACT
   ! Something to look at later!!!
   ! CALL RUNOFF_TO_OCEAN(RUNOFF,OCERUNOFF)
   ! RUNOFF(:)=RUNOFF(:)*ZFACT
   ! OCERUNOFF(:)=OCERUNOFF(:)*ZFACT
   RUNOFF(:)=0.0_JPRD
   OCERUNOFF(:)=0.0_JPRD
   ! Total and low cloud cover
   TCC_OCE(:)=TCC_OCE(:)*ZFACT
   LCC_OCE(:)=LCC_OCE(:)*ZFACT

   ! Update fluxes in the NEMO interface

#ifdef WITH_NEMO
   CALL NEMOGCMCOUP_LIM2_UPDATE( MYPROC-1, NPROC, MPL_COMM, NGPTOT, &
      &                          TAUX_OCE, TAUY_OCE, TAUX_ICE, TAUY_ICE, &
      &                          QS___OCE, QS___ICE, QNS__OCE, &
      &                          QNS__ICE, DQDT_ICE, & 
      &                          EVAP_TOT, EVAP_ICE, PRCP_LIQ, PRCP_SOL, &
      &                          RUNOFF, OCERUNOFF, TCC_OCE, LCC_OCE, &
      &                          KSTEP, LNEMOFLUXNC )
#else
   CALL ABOR1('COUPLNEMO: COMPILED WITHOUT WITH_NEMO')
#endif

ELSE

  ZFACT=1.0_JPRD/(NFRCO*REAL(TSTEP,JPRD))
  DO JL=1,NGPTOT
     ZFRSOS(JL)=REAL(FRSOS(JL,1)*ZFACT,JPRD)
     ZFCHAS(JL)=REAL(FCHAS(JL,1)*ZFACT,JPRD)
     ZSTRSU(JL)=REAL(STRSU(JL)*ZFACT,JPRD)
     ZSTRSV(JL)=REAL(STRSV(JL)*ZFACT,JPRD)
     ZFHUMS(JL)=REAL(FHUMS(JL,1)*ZFACT,JPRD)
  ENDDO

  ! Update fluxes in the NEMO interface

#ifdef WITH_NEMO
  CALL NEMOGCMCOUP_UPDATE( MYPROC-1, NPROC, MPL_COMM, NGPTOT, &
    &                      ZSTRSU, ZSTRSV, ZFRSOS, ZFCHAS, ZFHUMS, &
    &                      KSTEP, LNEMOFLUXNC )
#else
  CALL ABOR1('COUPLNEMO: COMPILED WITHOUT WITH_NEMO')
#endif

ENDIF

#ifdef WITH_NEMO
IF(LNEMOATMFLDS) THEN
  CALL NEMOGCMCOUP_UPDATE_ADD( MYPROC-1, NPROC, MPL_COMM, NGPTOT, &
     &                         SST_ATM-273.15, TSK_ATM-273.15, &
     &                         KSTEP, LNEMOFLUXNC )
ENDIF
#endif

! Run the NEMO model for NEMONSTEP time steps

DO JSTPNEMO=NEMOCSTEP,NEMOCSTEP+NEMONSTEP-1

   WRITE(NULOUT,*)'CALLING NEMO FOR STEP : ', JSTPNEMO

   ! Advance the NEMO model 1 time step
#ifdef WITH_NEMO
   CALL NEMOGCMCOUP_STEP( JSTPNEMO, IDATE, ITIME )
#else
  CALL ABOR1('COUPLNEMO: COMPILED WITHOUT WITH_NEMO')
#endif

ENDDO

NEMOCSTEP=NEMOCSTEP+NEMONSTEP

! Reset to zero
CALL SUGCO0

!     -----------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COUPLNEMO',1,ZHOOK_HANDLE)
END SUBROUTINE COUPLNEMO
