SUBROUTINE ESPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPECG   ,NMSMAX   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NESM0    ,NPME

#ifdef DOC

!**** *ESPNORMB* - Compute norms in spectral space - Aladin

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *ESPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

!        Explicit arguments :
!        --------------------
!        PX      : Input array
!        PSN     : spectrum at constant n
!        PSM     : spectrum at constant m
!        KLEV    : level of computation
!        PMET    : Metric
!        KFLEV   : first dimensioning of output arrays.
!        KFLSUR  : first dimensioning of input array.
!        LDNWAVE : .TRUE. to compute spectrum at constant n
!        KNML    : local wavenumber m

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORMBM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-02-03  from SPNORMB
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KLEV, KFLEV, KFLSUR, KNML
LOGICAL, INTENT(IN)  :: LDNWAVE
REAL_B, INTENT   (IN)  :: PX(KFLSUR,NSPEC2), PMET(NSPECG)
REAL_B, INTENT   (OUT) :: PSN(KFLEV,NUMP), PSM(KFLEV,NUMP)

INTEGER_M :: ISMAX(0:NSMAX),ISNAX(0:NMSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IN, ISP, ISPE, JN

!     ------------------------------------------------------------------

!*       0.    PRELIMINAR INITIALISATIONS.
!              ---------------------------

CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)

!*       1.    COMPUTE for a given n (=KNML).
!              -----------------------------

IF (LDNWAVE) THEN
  CALL ABOR1('ESPNORMB : SPNORMS for a given n NOT COMPUTED')
ENDIF


!*       2.    COMPUTE for a given m (=KNML).
!              -----------------------------

IM = MYMS(KNML)
IN = ISNAX(IM)
PSM(KLEV,KNML)=_ZERO_
DO JN = 0, IN
  ISP  = NESM0(IM) + (JN)*4
  ISPE = NPME (IM) + (JN)
  PSM(KLEV,KNML) = PSM(KLEV,KNML)&
   &+ PMET(ISPE) *&
   &( PX(KLEV,ISP  )**2 + PX(KLEV,ISP+1)**2 +&
   &PX(KLEV,ISP+2)**2 + PX(KLEV,ISP+3)**2   )
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNORMB
