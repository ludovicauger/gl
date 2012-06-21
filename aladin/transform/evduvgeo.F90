SUBROUTINE EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2 
USE YOMGEM   , ONLY : NGPTOT   
USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *EVDUVGEO*  - Compute spectral geographical wind from spectral Vor, Div & real mean wind.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)

!        Explicit arguments :
!        --------------------
!           KFLSUR : overdimension for levels
!           KLEV   : actual number of levels
!           PVOR   : Vorticity
!           PDIV   : Divergence
!           PMEANU : Mean U
!           PMEANV : Mean V
!           PU     : Geographical wind along X axis
!           PV     : Geographical wind along Y axis


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espvduv etc.
!                   G. Radnoti 01-03-17 adjustment totranspack
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLSUR, KLEV
REAL_B, INTENT(IN)  :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
REAL_B, INTENT(IN)  :: PMEANU(KFLSUR), PMEANV(KFLSUR)
REAL_B, INTENT(OUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZSPVOR(KLEV,NSPEC2),ZSPDIV(KLEV,NSPEC2)
REAL_B :: ZSPMEANU(KLEV),ZSPMEANV(KLEV)
REAL_B :: ZUR(NGPTOT,KLEV),ZVR(NGPTOT,KLEV)
REAL_B :: ZUVR(NGPTOT,2*KLEV,1)
INTEGER_M :: JLEV

INTERFACE
#include "einv_trans.h"
END INTERFACE
!      -----------------------------------------------------------
ZSPVOR(1:KLEV,:)=PVOR(1:KLEV,:)
ZSPDIV(1:KLEV,:)=PDIV(1:KLEV,:)
ZSPMEANU(1:KLEV)=PMEANU(1:KLEV)
ZSPMEANV(1:KLEV)=PMEANV(1:KLEV)
CALL EINV_TRANS(PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,PMEANU=ZSPMEANU,PMEANV=ZSPMEANV,KPROMA=NGPTOT,PGP=ZUVR)
DO JLEV=1,KLEV
ZUR(1:NGPTOT,JLEV)=ZUVR(1:NGPTOT,JLEV,1)*GM(1:NGPTOT)
ZVR(1:NGPTOT,JLEV)=ZUVR(1:NGPTOT,KLEV+JLEV,1)*GM(1:NGPTOT)
ENDDO
CALL EREESPE(KFLSUR,KLEV,PU,ZUR)
CALL EREESPE(KFLSUR,KLEV,PV,ZVR)

RETURN
END SUBROUTINE EVDUVGEO
