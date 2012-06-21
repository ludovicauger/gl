SUBROUTINE ESPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KFLSUR,NSPEC2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNML 
REAL(KIND=JPRB)                  :: PSN(KFLEV,NUMP) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSM(KFLEV,NUMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMET(NSPECG) 
LOGICAL           ,INTENT(IN)    :: LDNWAVE 
INTEGER(KIND=JPIM) :: ISMAX(0:NSMAX),ISNAX(0:NMSMAX)

INTEGER(KIND=JPIM) :: IM, IN, ISP, ISPE, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       0.    PRELIMINAR INITIALISATIONS.
!              ---------------------------

IF (LHOOK) CALL DR_HOOK('ESPNORMB',0,ZHOOK_HANDLE)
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
PSM(KLEV,KNML)=0.0_JPRB
DO JN = 0, IN
  ISP  = NESM0(IM) + (JN)*4
  ISPE = NPME (IM) + (JN)
  PSM(KLEV,KNML) = PSM(KLEV,KNML)&
   & + PMET(ISPE) *&
   & ( PX(KLEV,ISP  )**2 + PX(KLEV,ISP+1)**2 +&
   & PX(KLEV,ISP+2)**2 + PX(KLEV,ISP+3)**2   )  
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNORMB',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNORMB
