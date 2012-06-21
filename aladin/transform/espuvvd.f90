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


      USE YOMDIM   , ONLY : NSPEC2   ,NLED2    ,NLED5    ,NUMP
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)

      REAL PVOR(KFLSUR,NSPEC2)
      REAL PDIV(KFLSUR,NSPEC2)
      REAL PU  (KFLSUR,NSPEC2)
      REAL PV  (KFLSUR,NSPEC2)
      REAL PUM(KFLEV)
      REAL PVM(KFLEV)


      REAL ZFFT(NDGLSUR,NLED2)
      REAL ZVODI(NDGLSUR,NLED5)

      CHARACTER*1 CDCONF

      INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       1.     SET TO ZERO THE LOCAL ARRAY
!              ----------------------------

      ZFFT=0.
      ZVODI=0.  

!     ------------------------------------------------------------------

!*       2.     INTERFACE FROM PU/PV TO ZFFT
!              -----------------------------

      DO JMLOC=1,NUMP
        JM=MYMS(JMLOC)

        IFIRST=1
        ILAST=KFLEV
        IU=1
        IV=2*KFLEV+1
        CALL EPRFI1B(JM,ZFFT(1,IU),PU,IFIRST,ILAST)
        CALL EPRFI1B(JM,ZFFT(1,IV),PV,IFIRST,ILAST)
        CALL ELDSPC2(CDCONF,KFLEV,JM,JMLOC,ZFFT,ZVODI)
!     ------------------------------------------------------------------

!*       3.     CALCULATION OF VOR AND DIV FROM U AND V
!              -----------------------------------------

        IVOR=1
        IDIV=2*KFLEV+1

        CALL EUPDSPB(JM,1,KFLEV,ZVODI(1,IVOR),PVOR)
        CALL EUPDSPB(JM,1,KFLEV,ZVODI(1,IDIV),PDIV)

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPUVVD
