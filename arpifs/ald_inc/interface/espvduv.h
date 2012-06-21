SUBROUTINE ESPVDUV(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!**** *ESPVDUV* - Calculation of u and v from vor and div in spectral space

!     Purpose.
!     --------
!        Calculation of U and V from VOR and DIV with the help of
!            the mean of U and V

!**   Interface.
!     ----------
!        *CALL* *ESPVDUV(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!        Explicit arguments :
!        --------------------
!                      CDCONF: CONFIGURATION OF WORK
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAYS
!                      KFLEV : NUMBER OF LEVELS
!                      PVOR  : VORTICITY(INPUT)
!                      PDIV  : DIVERGENCE(INPUT)
!                      PU    : U COMPONENT(OUTPUT)
!                      PV    : V COMPONENT(OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         ELTSPC1  - calculation of U and V from VOR and DIV
!         EWKSPB - interface between ZFFT and PU(PV)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-05-15
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEV    ,NSPEC2   ,NLEI2    ,NUMP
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

CHARACTER*1 CDCONF

END SUBROUTINE ESPVDUV
