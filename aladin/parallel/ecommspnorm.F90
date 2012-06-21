SUBROUTINE ECOMMSPNORM(KIOMASTER,PMEAN)

#include "tsmbkind.h"

#ifdef DOC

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
!     ------------------------------------------------------------------
#endif

USE YOMCT0   , ONLY : NPRTRV
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMMP    , ONLY : MYSETW   ,NUMLL
USE MPL_MODULE

IMPLICIT NONE

INTEGER_M, INTENT(IN)    :: KIOMASTER
REAL_B,    INTENT(OUT)   :: PMEAN(NFLEVG)

INTEGER_M :: JLEV, IPRGPNS, IPRGPEW, IPRTRW, IPRTRV, JV

REAL_B :: ZMEAN(NFLEVL)

!     ------------------------------------------------------------------

!     1.    Find IOMASTER's W set
!           ---------------------

CALL PE2SET(KIOMASTER,IPRGPNS,IPRGPEW,IPRTRW,IPRTRV)

IF (MYSETW == IPRTRW) THEN

!     1.    Compute mean wind contribution
!           ------------------------------

  DO JLEV=1,NFLEVL
    ZMEAN(JLEV)=_HALF_*(SPUB(JLEV)*SPUB(JLEV)+SPVB(JLEV)*SPVB(JLEV))
  ENDDO

!     2.    Communications
!           --------------

  IF (NPRTRV == 1) THEN
    DO JLEV=1,NFLEVG
      PMEAN(JLEV)=ZMEAN(JLEV)
    ENDDO
  ELSE
    DO JV=1,NPRTRV
      CALL MPL_GATHERV(PSENDBUF=ZMEAN,KROOT=KIOMASTER,PRECVBUF=PMEAN, &
       & KRECVCOUNTS=NUMLL,CDSTRING='ECOMMSPNORM:')
    ENDDO 
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ECOMMSPNORM
