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
!        MOdified : 99-12003 G. Radnoti : DM local differentation
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NMSMAX   ,NUMP , NSPEC2
USE YEMDIM   , ONLY : NDGLSUR
USE YEMGEO   , ONLY : EXWN
USE YOMLAP   , ONLY : MYMS 

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR




REAL_B :: PSPR (KFLSUR,NSPEC2)
REAL_B :: PSPDX(KFLSUR,NSPEC2)
REAL_B :: PSPDY(KFLSUR,NSPEC2)

REAL_B :: ZFFR(KFLEV*2,NDGLSUR)
REAL_B :: ZFFDX(KFLEV*2,NDGLSUR)
REAL_B :: ZFFDY(KFLEV*2,NDGLSUR)

INTEGER_M :: IGTAGP(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJI, IJR, ISTA, JF, JL, JMLOC,  IM

!     LOCAL REAL SCALARS
REAL_B :: ZIM

INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.     INTERFACE SPECTRAL/WORKING ARRAYS
!              ----------------------------------

ZFFR=_ZERO_
ZFFDX=_ZERO_
ZFFDY=_ZERO_

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZFFR(1:KFLEV*2,1:NDGLSUR)=_ZERO_
  ZFFDX(1:KFLEV*2,1:NDGLSUR)=_ZERO_
  ZFFDY(1:KFLEV*2,1:NDGLSUR)=_ZERO_

  ISTA=0
  CALL EPRFI1B(IM,ZFFR,1,KFLEV*2,PSPR,1,KFLEV)
!     ------------------------------------------------------------------

!*       2.     X- DERIVATIVE
!              --------------

  ZIM=REAL(IM,JPRB)*EXWN
  DO JF=1,KFLEV
    IJR=2*(JF-1)+1
    IJI=IJR+1
    DO JL=1,NDGLG
      ZFFDX(ISTA+IJR,JL)=-ZIM*ZFFR(ISTA+IJI,JL)
      ZFFDX(ISTA+IJI,JL)= ZIM*ZFFR(ISTA+IJR,JL)
    ENDDO
  ENDDO
!     ------------------------------------------------------------------

!*       3.     Y- DERIVATIVE
!              --------------

  CALL ESPNSDE(IM,KFLEV,ZFFR,1,2*KFLEV,ZFFDY,1,2*KFLEV)
!     ------------------------------------------------------------------

!*       4.     INTERFACE WORKING/SPECTRAL ARRAYS
!              ----------------------------------

  CALL EUPDSPB(IM,1,KFLEV,ZFFDX,1,2*KFLEV,PSPDX)
  CALL EUPDSPB(IM,1,KFLEV,ZFFDY,1,2*KFLEV,PSPDY)

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPDXDY
