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
!          G. Radnoti: 2003-07-21: Fix for nprtrv>1
!     ------------------------------------------------------------------
#endif

USE YOMCT0   , ONLY : NPRTRV   ,NPROC, NPRTRW
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YOMSP    , ONLY : SPUB     ,SPVB
USE YOMMP    , ONLY : MYSETW   ,NUMLL  ,MYPROC
USE MPL_MODULE

IMPLICIT NONE

INTEGER_M, INTENT(IN)    :: KIOMASTER
REAL_B,    INTENT(OUT)   :: PMEAN(NFLEVG)

INTEGER_M :: JLEV, IPRGPNS, IPRGPEW, IPRTRW, IPRTRV, JV, JPROC

REAL_B :: ZMEAN(NFLEVL),ZBUF(NFLEVG*NPRTRW)
INTEGER_M :: INUMLL(NPROC)
!     ------------------------------------------------------------------

DO JPROC=1,NPROC
  CALL PE2SET(JPROC,IPRGPNS,IPRGPEW,IPRTRW,IPRTRV)
  INUMLL(JPROC)=NUMLL(IPRTRV)
ENDDO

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
   CALL MPL_GATHERV(PSENDBUF=ZMEAN,KROOT=KIOMASTER,PRECVBUF=ZBUF, &
      & KRECVCOUNTS=INUMLL,CDSTRING='ECOMMSPNORM:')
   IF (MYPROC == KIOMASTER) THEN
     PMEAN(1:NFLEVG)=ZBUF(1:NFLEVG)
   ENDIF 
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ECOMMSPNORM
