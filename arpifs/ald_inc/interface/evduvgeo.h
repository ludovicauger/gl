SUBROUTINE EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


#include "tsmbkind.h"

USE YOMLAP   , ONLY : MYMS
USE YOMDIM   , ONLY : NSPEC2   ,NDGLG    ,NUMP
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOENG
USE YOMGC    , ONLY : GM
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : LMESSP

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLSUR, KLEV
REAL_B, INTENT(IN)  :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
REAL_B, INTENT(IN)  :: PMEANU(KFLSUR), PMEANV(KFLSUR)
REAL_B, INTENT(OUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)

END SUBROUTINE EVDUVGEO
