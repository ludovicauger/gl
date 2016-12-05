SUBROUTINE ECOMMSPNORM(YDGEOMETRY,KIOMASTER,PMEAN,YDSP)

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

USE YOMMP0   , ONLY : MYPROC, NPRTRV, NPRTRW, NPROC
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOMASTER 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMEAN(YDGEOMETRY%YRDIMV%NFLEVG) 
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSP

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, IPRGPNS, IPRGPEW, IPRTRW, IPRTRV, JPROC

REAL(KIND=JPRB) :: ZMEAN(YDGEOMETRY%YRDIMV%NFLEVL),ZBUF(YDGEOMETRY%YRDIMV%NFLEVG*NPRTRW)
INTEGER(KIND=JPIM) :: INUMLL(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pe2set.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOMMSPNORM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & NFLEVL=>YDDIMV%NFLEVL, NFLEVG=>YDDIMV%NFLEVG, &
 & NUMLL=>YDMP%NUMLL)
!     ------------------------------------------------------------------

DO JPROC=1,NPROC
  CALL PE2SET(JPROC,IPRGPNS,IPRGPEW,IPRTRW,IPRTRV)
  INUMLL(JPROC)=NUMLL(IPRTRV)
ENDDO

!     1.    Compute mean wind contribution
!           ------------------------------

DO JLEV=1,NFLEVL
  ZMEAN(JLEV)=0.5_JPRB*(YDSP%UB(JLEV)*YDSP%UB(JLEV)+YDSP%VB(JLEV)*YDSP%VB(JLEV))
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

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOMMSPNORM',1,ZHOOK_HANDLE)
END SUBROUTINE ECOMMSPNORM
