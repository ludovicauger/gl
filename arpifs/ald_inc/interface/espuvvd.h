SUBROUTINE ESPUVVD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)
!
!ifdef DOC
!**** *ESPUVVD - Calculation of VOR and DIV from U and V in spectral space
!
!     Purpose.
!     --------
!        Compute vorticity and divergence from u and v , and store the mean
!        of the wind components in SPA1
!
!**   Interface.
!     ----------
!        *CALL* *ESPUVVD(PVOR,PDIV,PU,PV,PUM,PVM)
!
!        Explicit arguments :
!        --------------------
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAY
!                      KFLEV : NUMBER OF LEVELS
!                      PSPVOR: VORTICITY(OUTPUT)
!                      PSPDIV: DIVERGENCE(OUTPUT)
!                      PU    : U WIND COMPONENT(INPUT)
!                      PV    : V WIND COMPONENT(INPUT)
!                      PSPUB : THE MEAN OF U  (OUTPUT)
!                      PSPVB : THE MEAN OF V  (OUTPUT)
!
!
!        Implicit arguments :
!        --------------------
!
!     Method.
!     -------
!
!     Externals.
!     ----------
!         EZERO  - to take zero the whole local array
!         ESPWKB - interface between PU(PV) AND ZFFT
!         EUVVD  - calculation of VOR and DIV from U and V
!         EWKSPB - interface between ZFFT and PVOR(PDIV)
!
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!
!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!
!     Modifications.
!     --------------
!        Original : 92-05-15
!
!     ------------------------------------------------------------------
!
!endif
!
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2
!

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR

REAL_B :: PVOR(KFLSUR,NSPEC2)
REAL_B :: PDIV(KFLSUR,NSPEC2)
REAL_B :: PU  (KFLSUR,NSPEC2)
REAL_B :: PV  (KFLSUR,NSPEC2)
!
CHARACTER*1 CDCONF
!
END SUBROUTINE ESPUVVD
