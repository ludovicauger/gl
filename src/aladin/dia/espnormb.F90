SUBROUTINE ESPNORMB(YDLAP,YDLEP,YDDIM,YDEDIM,PX,KLEV,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

!**** *ESPNORMB* - Compute norms in spectral space - Aladin

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *ESPNORMB(PX,KLEV,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

!        Explicit arguments :
!        --------------------
!        PX      : Input array
!        PSN     : spectrum at constant n
!        PSM     : spectrum at constant m
!        KLEV    : number of levels of computation
!        PMET    : Metric
!        KFLEV   : first dimensioning of output arrays.
!        KFLSUR  : first dimensioning of input array.
!        LDNWAVE : .TRUE. to compute spectrum at constant n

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
!        R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!        R. El Khatib : 04-08-05 + loops on levels and local wave numbers
!        B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLAP   , ONLY : TLAP
USE YEMLAP   , ONLY : TLEP
USE YEMDIM   , ONLY : TEDIM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLAP) , INTENT(INOUT) :: YDLAP
TYPE(TLEP) , INTENT(INOUT) :: YDLEP
TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(TEDIM), INTENT(INOUT) :: YDEDIM
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KFLSUR,YDDIM%NSPEC2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSM(KFLEV,YDDIM%NUMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMET(YDDIM%NSPECG) 
LOGICAL           ,INTENT(IN)    :: LDNWAVE 
REAL(KIND=JPRB)                  :: PSN(KFLEV,YDDIM%NUMP) ! Argument NOT used

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, ISP, ISPE, JN, JNML, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPNORMB',0,ZHOOK_HANDLE)

ASSOCIATE(NSPECG=>YDDIM%NSPECG, NSCEPC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
         & NISNAX=>YDEDIM%NISNAX )
!     ------------------------------------------------------------------

!*       1.    COMPUTE for a given n
!              ---------------------

IF (LDNWAVE) THEN
  CALL ABOR1('ESPNORMB : SPNORMS for a given n NOT YET COMPUTED')
ENDIF

!*       2.    COMPUTE for a given m
!              ---------------------

!$OMP PARALLEL DO SCHEDULE(STATIC,1)  PRIVATE(JNML,JN,JLEV,IM,ISP,ISPE)
DO JNML=1,NUMP
  IM = YDLAP%MYMS(JNML)
  DO JLEV=1,KLEV
    PSM(JLEV,JNML)=0.0_JPRB
    DO JN = 0, NISNAX(IM)
      ISP  = YDLEP%NESM0(IM) + (JN)*4
      ISPE = YDLEP%NPME (IM) + (JN)
      PSM(JLEV,JNML) = PSM(JLEV,JNML)&
       & + PMET(ISPE) *&
       & ( PX(JLEV,ISP  )**2 + PX(JLEV,ISP+1)**2 +&
       & PX(JLEV,ISP+2)**2 + PX(JLEV,ISP+3)**2   )  
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('ESPNORMB',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNORMB
