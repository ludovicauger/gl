SUBROUTINE ECOMMSPNORM(KIOMASTER,PMEAN)

!**** *ECOMMSPNORM* - Communicates mean wind data for spectral norms - Aladin

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ECOMMSPNORM(...)

!        Explicit arguments :
!        --------------------
!        KIOMASTER : processor collecting global data
!        PMEAN     : Average mean wind contribution for each level

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!        Only the W-set of KIOMASTER computes and sends data.

!     Externals. None
!     ----------
!      Called by SPNORMM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 03-05-19
!          G. Radnoti: 2003-07-21: Fix for nprtrv>1
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPRTRV   ,NPROC, NPRTRW
USE YOMDIMV  , ONLY : NFLEVL   ,NFLEVG
USE YOMSP    , ONLY : SPUB     ,SPVB
USE YOMMP0   , ONLY : MYPROC
USE YOMMP    , ONLY : NUMLL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIOMASTER 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMEAN(NFLEVG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, IPRGPNS, IPRGPEW, IPRTRW, IPRTRV, JPROC

REAL(KIND=JPRB) :: ZMEAN(NFLEVL),ZBUF(NFLEVG*NPRTRW)
INTEGER(KIND=JPIM) :: INUMLL(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pe2set.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOMMSPNORM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

DO JPROC=1,NPROC
  CALL PE2SET(JPROC,IPRGPNS,IPRGPEW,IPRTRW,IPRTRV)
  INUMLL(JPROC)=NUMLL(IPRTRV)
ENDDO

!     1.    Compute mean wind contribution
!           ------------------------------

DO JLEV=1,NFLEVL
  ZMEAN(JLEV)=0.5_JPRB*(SPUB(JLEV)*SPUB(JLEV)+SPVB(JLEV)*SPVB(JLEV))
ENDDO

!     2.    Communications
!           --------------

IF (NPRTRV == 1) THEN
  DO JLEV=1,NFLEVG
    PMEAN(JLEV)=ZMEAN(JLEV)
  ENDDO
ELSE
  CALL MPL_GATHERV(PSENDBUF=ZMEAN,KROOT=KIOMASTER,PRECVBUF=ZBUF, &
   & KRECVCOUNTS=INUMLL,CDSTRING='ECOMMSPNORM:')  
  IF (MYPROC == KIOMASTER) THEN
    PMEAN(1:NFLEVG)=ZBUF(1:NFLEVG)
  ENDIF 
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECOMMSPNORM',1,ZHOOK_HANDLE)
END SUBROUTINE ECOMMSPNORM
