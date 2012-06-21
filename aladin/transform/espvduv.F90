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


! === END OF INTERFACE BLOCK ===
REAL_B :: ZFFT(NLEI2,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFLEV, IFLSUR, IM, IU, IV, IVOR, JMLOC


INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.     FILL THE MEAN (TO THE SPA1 COMMON)

!     ------------------------------------------------------------------

!*       2.     SET TO ZERO THE LOCAL ARRAYS
!              -----------------------------
ZFFT=0

!     ------------------------------------------------------------------

!*       3.     INTERFACE FROM PVOR/PDIV TO ZFFT

!PLM  boucle sur M comme espuvvd.F, a voir

IFLSUR=KFLSUR
IFLEV=KFLEV
IVOR=1
IDIV=2*KFLEV+1

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)

  ZFFT(1:NLEI2,1:NDGLSUR)=_ZERO_

  CALL EPRFI1B(IM,ZFFT,IVOR,NLEI2,PVOR,1,IFLEV)
  CALL EPRFI1B(IM,ZFFT,IDIV,NLEI2,PDIV,1,IFLEV)

  CALL ELSPC1(CDCONF,IM,ZFFT)

!     ------------------------------------------------------------------

!*       4.    INTERFACE BETWEEN ZFFT AND PU/PV
!              --------------------------------


  IU=4*NFLEV+1
  IV=6*NFLEV+1
  CALL EUPDSPB(IM,1,IFLEV,ZFFT,IU,NLEI2,PU)
  CALL EUPDSPB(IM,1,IFLEV,ZFFT,IV,NLEI2,PV)

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPVDUV
