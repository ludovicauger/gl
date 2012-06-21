SUBROUTINE ESPDXDYAD(KFLSUR,KFLEV,PSPR,PSPDX,PSPDY)

!**** *ESPDXDYAD - Calculation of X and Y derivatives of a spectral field
!                              - adjoint

!     Purpose.
!     --------
!        Compute the x- and y- derivatives of a 2D or 3D field
!        given in spectral space.

!**   Interface.
!     ----------
!        *CALL* *ESPDXDYAD(KFLSUR,KFLEV,PSPR,PSPDX,PSPDY)

!        Explicit arguments :
!        --------------------
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAY
!                              (generally NFLSUR or 1)
!                      KFLEV : NUMBER OF LEVELS
!                              (generally NFLEV or 1)
!                      PSPR  : INITIAL FIELD TO BE DERIVED (INPUT)
!                      PSPDX : X- DERIVATIVE (OUTPUT)
!                      PSPDY : Y- DERIVATIVE (OUTPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!         EUPDPSPBAD - interface between ZFFDX, ZFFDY and PSPDX, PSPDY
!         ESPNSDAD   - calculation of y- derivative
!         EPRFI1BAD  - interface between PSPR AND ZFFR

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!          Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-13 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ESPDXDY)
!        Modified : 98-11-21 R. El Khatib Replace NCPL2MG by NCPL2M
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NMSMAX   ,NSPEC2G
USE YEMDIM   , ONLY : NDGLSUR
USE YEMGEO   , ONLY : EXWN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR




REAL_B :: PSPR (KFLSUR,NSPEC2G)
REAL_B :: PSPDX(KFLSUR,NSPEC2G)
REAL_B :: PSPDY(KFLSUR,NSPEC2G)

REAL_B :: ZFFR(NDGLSUR,KFLEV*2)
REAL_B :: ZFFDX(NDGLSUR,KFLEV*2)
REAL_B :: ZFFDY(NDGLSUR,KFLEV*2)

INTEGER_M :: IGTAGP(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJI, IJR, ISTA, JF, JL, JM

!     LOCAL REAL SCALARS
REAL_B :: ZIM

INTERFACE
#include "eprfi1b0ad.h"
#include "eupdspb0ad.h"
END INTERFACE
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*       4.     INTERFACE WORKING/SPECTRAL ARRAYS
!              ----------------------------------



DO JM=0,NMSMAX

  ZFFR =_ZERO_
  ZFFDX=_ZERO_
  ZFFDY=_ZERO_

  CALL EUPDSPB0AD(JM,1,KFLEV,ZFFDX,PSPDX)
  CALL EUPDSPB0AD(JM,1,KFLEV,ZFFDY,PSPDY)

!     ------------------------------------------------------------------

!*       3.     Y- DERIVATIVE
!              --------------


  CALL ESPNSDAD(JM,KFLEV,ZFFR,ZFFDY)
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*       2.     X- DERIVATIVE
!              --------------

  ISTA=0

  ZIM=REAL(JM,JPRB)*EXWN
  DO JF=1,KFLEV
    IJR=2*(JF-1)+1
    IJI=IJR+1
    DO JL=1,NDGLG
      ZFFR(JL,ISTA+IJI)=-ZIM*ZFFDX(JL,ISTA+IJR)
      ZFFR(JL,ISTA+IJR)= ZIM*ZFFDX(JL,ISTA+IJI)
    ENDDO
  ENDDO
!     ------------------------------------------------------------------

!*       1.     INTERFACE SPECTRAL/WORKING ARRAYS
!              ----------------------------------


  CALL EPRFI1B0AD(JM,ZFFR,PSPR,1,KFLEV)

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPDXDYAD
