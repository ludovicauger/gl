SUBROUTINE ESPVDUVAD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!**** *ESPVDUVAD* - Calculation of u and v from vor and div in spectral space
!                              - adjoint

!     Purpose.
!     --------
!        Calculation of U and V from VOR and DIV with the help of
!            the mean of U and V

!**   Interface.
!     ----------
!        *CALL* *ESPVDUVAD( CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV,PUM,PVM)

!        Explicit arguments :
!        --------------------
!                      CDCONF: CONFIGURATION OF WORK
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAYS
!                      KFLEV : NUMBER OF LEVELS
!                      PVOR  : VORTICITY(OUTPUT)
!                      PDIV  : DIVERGENCE(OUTPUT)
!                      PU    : U COMPONENT(INPUT)
!                      PV    : V COMPONENT(INPUT)
!                      PUM   : THE MEAN OF U (OUTPUT)
!                      PVM   : THE MEAN OF V (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!         EUPDSPBAD - interface between PVOR(PDIV) and ZFFT
!         ELSPC1AD  - calculation of U and V from VOR and DIV
!         EPRFI1BAD - interface between ZFFT and PU(PV)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!            Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-13 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ESPVDUV)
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

REAL_B :: ZFFT(NLEI2,NDGLSUR)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IM, IU, IV, IVOR, JMLOC

INTERFACE
#include "eprfi1bad.h"
#include "eupdspbad.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       2.     SET TO ZERO THE LOCAL ARRAYS
!              -----------------------------

IVOR=1
IDIV=2*KFLEV+1

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)

  ZFFT=_ZERO_
!     ------------------------------------------------------------------

!*       4.    INTERFACE BETWEEN ZFFT AND PU/PV
!              --------------------------------


  IU=4*NFLEV+1
  IV=6*NFLEV+1
  CALL EUPDSPBAD(IM,1,KFLEV,ZFFT,IU,NLEI2,PU)
  CALL EUPDSPBAD(IM,1,KFLEV,ZFFT,IV,NLEI2,PV)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       3.     INTERFACE FROM PVOR/PDIV TO ZFFT
!              ----------------------------------


  CALL ELSPC1AD(CDCONF,IM,ZFFT)


  CALL EPRFI1BAD(IM,ZFFT,IVOR,NLEI2,PVOR,1,KFLEV)
  CALL EPRFI1BAD(IM,ZFFT,IDIV,NLEI2,PDIV,1,KFLEV)


ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPVDUVAD
