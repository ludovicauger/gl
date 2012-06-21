SUBROUTINE ESPUVVD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!**** *ESPUVVD - Calculation of VOR and DIV from U and V in spectral space

!     Purpose.
!     --------
!        Compute vorticity and divergence from u and v , and store the mean
!        of the wind components in SPA1

!**   Interface.
!     ----------
!        *CALL* *ESPUVVD(PSPVOR,PSPDIV,PU,PV,PUM,PVM)

!        Explicit arguments :
!        --------------------
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAY
!                      KFLEV : NUMBER OF LEVELS
!                      PSPVOR: VORTICITY(OUTPUT)
!                      PSPDIV: DIVERGENCE(OUTPUT)
!                      PU    : U WIND COMPONENT(INPUT)
!                      PV    : V WIND COMPONENT(INPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         EZERO  - to take zero the whole local array
!         ESPWKB - interface between PU(PV) AND ZFFT
!         EUVVD  - calculation of VOR and DIV from U and V
!         EWKSPB - interface between ZFFT and PVOR(PSPDIV)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-05-15

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NLED2    ,NLED5    ,NUMP
USE YEMDIM   , ONLY : NDGLSUR
USE YOMLAP   , ONLY : MYMS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR



REAL_B :: PVOR(KFLSUR,NSPEC2)
REAL_B :: PDIV(KFLSUR,NSPEC2)
REAL_B :: PU  (KFLSUR,NSPEC2)
REAL_B :: PV  (KFLSUR,NSPEC2)
REAL_B :: PUM(KFLEV)
REAL_B :: PVM(KFLEV)

CHARACTER*1 CDCONF


! === END OF INTERFACE BLOCK ===
REAL_B :: ZFFT(NLED2,NDGLSUR)
REAL_B :: ZVODI(NLED5,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFIRST, ILAST, IU, IV, IVOR, JM, JMLOC


INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.     SET TO ZERO THE LOCAL ARRAY
!              ----------------------------

ZFFT=_ZERO_
ZVODI=_ZERO_

!     ------------------------------------------------------------------

!*       2.     INTERFACE FROM PU/PV TO ZFFT
!              -----------------------------

DO JMLOC=1,NUMP
  JM=MYMS(JMLOC)

  IFIRST=1
  ILAST=KFLEV
  IU=1
  IV=2*KFLEV+1
  CALL EPRFI1B(JM,ZFFT,IU,NLED2,PU,IFIRST,ILAST)
  CALL EPRFI1B(JM,ZFFT,IV,NLED2,PV,IFIRST,ILAST)
  CALL ELDSPC2(CDCONF,KFLEV,JM,JMLOC,ZFFT,ZVODI)
!     ------------------------------------------------------------------

!*       3.     CALCULATION OF VOR AND DIV FROM U AND V
!              -----------------------------------------

  IVOR=1
  IDIV=2*KFLEV+1

  CALL EUPDSPB(JM,1,KFLEV,ZVODI,IVOR,NLED5,PVOR)
  CALL EUPDSPB(JM,1,KFLEV,ZVODI,IDIV,NLED5,PDIV)

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPUVVD
