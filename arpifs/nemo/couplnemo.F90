SUBROUTINE COUPLNEMO(KSTEP)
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
!
!     -----------------------------------------------------------
   
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_DATA_MODULE, ONLY : MPL_COMM
USE YOMCT0   , ONLY : NPROC, NFRCO
USE YOMMP    , ONLY : MYPROC
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT
USE YOMGCO   , ONLY : STRSU, STRSV, FCHAS, FRSOS, FHUMS
USE YOMMCC   , ONLY : LNEMOFLUXNC
! NEMO time step control
USE YOMNEMO  , ONLY : NEMOCSTEP, NEMONSTEP

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZFCHAS(NGPTOT)
REAL(KIND=JPRB) :: ZFRSOS(NGPTOT)
REAL(KIND=JPRB) :: ZSTRSU(NGPTOT)
REAL(KIND=JPRB) :: ZSTRSV(NGPTOT)
REAL(KIND=JPRB) :: ZFHUMS(NGPTOT)
REAL(KIND=JPRB) :: ZFACT
INTEGER(KIND=JPIM) :: JL, JSTPNEMO
INTEGER(KIND=JPIM) :: IDATE, ITIME

!     -----------------------------------------------------------

#include "sugco0.intfb.h"

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COUPLNEMO',0,ZHOOK_HANDLE)

! Normalize the data

ZFACT=1.0_JPRB/(NFRCO*TSTEP)
DO JL=1,NGPTOT
   ZFRSOS(JL)=FRSOS(JL,1)*ZFACT
   ZFCHAS(JL)=FCHAS(JL,1)*ZFACT
   ZSTRSU(JL)=STRSU(JL)*ZFACT
   ZSTRSV(JL)=STRSV(JL)*ZFACT
   ZFHUMS(JL)=FHUMS(JL,1)*ZFACT
ENDDO

! Update fluxes in the NEMO interface

#ifdef WITH_NEMO
CALL NEMOGCMCOUP_UPDATE( MYPROC-1, NPROC, MPL_COMM, NGPTOT, &
   &                     ZSTRSU, ZSTRSV, ZFRSOS, ZFCHAS, ZFHUMS, &
   &                     KSTEP+1, LNEMOFLUXNC )
#endif


! Run the NEMO model for NEMONSTEP time steps

DO JSTPNEMO=NEMOCSTEP,NEMOCSTEP+NEMONSTEP-1

   WRITE(NULOUT,*)'CALLING NEMO FOR STEP : ', JSTPNEMO

   ! Update NEMO fluxes
#ifdef WITH_NEMO
   CALL NEMOGCMCOUP_PUT( JSTPNEMO )
#endif

   ! Advance the NEMO model 1 time step
#ifdef WITH_NEMO
   CALL NEMOGCMCOUP_STEP( JSTPNEMO, IDATE, ITIME )
#endif

ENDDO

NEMOCSTEP=NEMOCSTEP+NEMONSTEP

! Reset to zero
CALL SUGCO0

IF (LHOOK) CALL DR_HOOK('COUPLNEMO',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE COUPLNEMO
