SUBROUTINE ESPDXDY(KFLSUR,KFLEV,PSPR,PSPDX,PSPDY)

!**** *ESPDXDY - Calculation of X and Y derivatives of a spectral field

!     Purpose.
!     --------
!        Compute the x- and y- derivatives of a 2D or 3D field
!        given in spectral space.

!**   Interface.
!     ----------
!        *CALL* *ESPDXDY(PSPR,PSPDX,PSPDY)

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
!         ESPWKB - interface between PSPR AND ZFFR
!         EXDEB  - calculation of x- derivative
!         EYDEB  - calculation of y- derivative
!         EWKSPB - interface between ZFFDX, ZFFDY and PSPDX, PSPDY


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!            Sylvie Malardel  *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-05-15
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
#include "eprfi1b0.h"
#include "eupdspb0.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.     INTERFACE SPECTRAL/WORKING ARRAYS
!              ----------------------------------

ZFFR=_ZERO_
ZFFDX=_ZERO_
ZFFDY=_ZERO_

DO JM=0,NMSMAX
  ZFFR(1:NDGLSUR,1:KFLEV*2)=_ZERO_
  ZFFDX(1:NDGLSUR,1:KFLEV*2)=_ZERO_
  ZFFDY(1:NDGLSUR,1:KFLEV*2)=_ZERO_

  ISTA=0
  CALL EPRFI1B0(JM,ZFFR,PSPR,1,KFLEV)
!     ------------------------------------------------------------------

!*       2.     X- DERIVATIVE
!              --------------

  ZIM=REAL(JM,JPRB)*EXWN
  DO JF=1,KFLEV
    IJR=2*(JF-1)+1
    IJI=IJR+1
    DO JL=1,NDGLG
      ZFFDX(JL,ISTA+IJR)=-ZIM*ZFFR(JL,ISTA+IJI)
      ZFFDX(JL,ISTA+IJI)= ZIM*ZFFR(JL,ISTA+IJR)
    ENDDO
  ENDDO
!     ------------------------------------------------------------------

!*       3.     Y- DERIVATIVE
!              --------------

  CALL ESPNSDE(JM,KFLEV,ZFFR,ZFFDY)
!     ------------------------------------------------------------------

!*       4.     INTERFACE WORKING/SPECTRAL ARRAYS
!              ----------------------------------

  CALL EUPDSPB0(JM,1,KFLEV,ZFFDX,PSPDX)
  CALL EUPDSPB0(JM,1,KFLEV,ZFFDY,PSPDY)

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPDXDY
