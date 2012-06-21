      SUBROUTINE ESPUVVDAD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!**** *ESPUVVDAD - Calculation of VOR and DIV from U and V in spectral space
!                             - adjoint

!     Purpose.
!     --------
!        Compute vorticity and divergence from u and v , and store the mean
!        of the wind components in SPA1

!**   Interface.
!     ----------
!        *CALL* *ESPUVVDAD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV,PUM,PVM)

!        Explicit arguments :
!        --------------------
!                      CDCONF: CONFIGURATION OF WORK
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAY
!                      KFLEV : NUMBER OF LEVELS
!                      PVOR  : VORTICITY(OUTPUT)
!                      PDIV  : DIVERGENCE(OUTPUT)
!                      PU    : U WIND COMPONENT(INPUT)
!                      PV    : V WIND COMPONENT(INPUT)
!                      PUM   : THE MEAN OF U  (OUTPUT)
!                      PVM   : THE MEAN OF V  (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!         EUPDSPAD   - interface between PU(PV) AND ZFFT (AD)
!         ELDSPC2AD  - calculation of VOR and DIV from U and V (AD)
!         EPRFI1BAD  - interface routine (AD)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!             Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-13 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ESPUVVD)

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NSPEC2   ,NLED2    ,NLED5    ,NUMP
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)



      REAL PVOR(KFLSUR,NSPEC2)
      REAL PDIV(KFLSUR,NSPEC2)
      REAL PU  (KFLSUR,NSPEC2)
      REAL PV  (KFLSUR,NSPEC2)

      REAL ZFFT(NDGLSUR,NLED2)
      REAL ZVODI(NDGLSUR,NLED5)

      CHARACTER*1 CDCONF

      INTERFACE
#include "eprfi1bad.h"
#include "eupdspbad.h"
      END INTERFACE


!     ------------------------------------------------------------------

!*       1.     SET TO ZERO THE LOCAL ARRAY
!              ----------------------------

      ZFFT=0.0
      ZVODI=0.0

!              -----------------------------

      IVOR=1
      IDIV=2*KFLEV+1

      DO KMLOC=1,NUMP
        KM=MYMS(KMLOC)

!*       3.    INTERFACE BETWEEN ZFFT AND PVOR/PDIV
!              -------------------------------------


        CALL EUPDSPBAD(KM,1,KFLEV,ZVODI(1,IVOR),PVOR)
        CALL EUPDSPBAD(KM,1,KFLEV,ZVODI(1,IDIV),PDIV)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       2.     INTERFACE FROM PU/PV TO ZFFT
!              -----------------------------

        CALL ELDSPC2AD(CDCONF,KFLEV,KM,KMLOC,ZFFT,ZVODI)

        IFIRST=1
        ILAST=KFLEV
        IU=1
        IV=2*KFLEV+1

        CALL EPRFI1BAD(KM,ZFFT(1,IU),PU,IFIRST,ILAST)
        CALL EPRFI1BAD(KM,ZFFT(1,IV),PV,IFIRST,ILAST)


      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPUVVDAD
