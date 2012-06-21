SUBROUTINE LADAD(KNUMB,KSTGLO,&
     &KSLB2,KASLB1,PB1,PB2,&
     &PGEMU,PGESLO,PGECLO,PGNORDL,&
     &PGNORDM,PGSQM2,PCOLON,PSILON,&
     &PRINDX,PRINDY)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NPROMA
USE YOMSC2   , ONLY : NSLB1    ,NFLDSLB1 ,NFLDSLB2
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,&
            &MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLB2USI ,MSLB2VSI ,MSLB2USI5,MSLB2VSI5,&
            &MSLB2U15 ,MSLB2V15
USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1U0  ,MSLB1V0  ,&
            &MSLB1SP0 ,MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1UR05,&
            &MSLB1VR05,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1U95 ,&
            &MSLB1V95 ,MSLB1SP95

#ifdef DOC
!**** *LADAD* - call ladinead

!     Purpose.
!     --------
!           call ladinead (maintaining bit reproducibility)

!**   Interface.
!     ----------
!        *CALL* *LADAD(...)*

!        Explicit arguments :
!        --------------------
!        ASSOCIATED WITH INPUT IN LADAD:
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         KSTGLO    : global offset (used in message passing version).    (I)
!         KASLB1    : horizontal dimension for semi-Lagrangian buffer.    (I)
!         PB1       : buffer for quantities to be interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.    (O)
!         PGEMU     : sinus of the grid-point geographical latitude.
!         PGSQM2    : cosinus of the grid-point geographical latitude.
!         PGECLO    : cosinus of the grid-point geographical longitude.
!         PGESLO    : sinus of the grid-point geographical longitude.
!         PGNORDL   : zonal component of the normalized vector directed
!                     towards the geographical north pole.
!         PGNORDM   : meridian component of the normalized vector directed
!                     towards the geographical north pole.
!         PCOLON    : cosinus of the grid-point longitude on the
!                     computational sphere.
!         PSILON    : sinus of the grid-point longitude on the
!                     computational sphere.
!         PRINDX    : x coordinate on the plane.
!         PRINDY    : y coordinate on the plane.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Is called by SCAN2MAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        George Mozdzynski  *ECMWF*

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2
INTEGER_M,INTENT(IN) ::  KASLB1
REAL_B,INTENT(IN) ::  PB1  (KASLB1,NFLDSLB1,NSLB1)
REAL_B,INTENT(INOUT) ::  PB2  (NPROMA,NFLDSLB2,KSLB2)
REAL_B,INTENT(IN) ::  PGEMU  (NPROMA)
REAL_B,INTENT(IN) ::  PGSQM2 (NPROMA)
REAL_B,INTENT(IN) ::  PGECLO (NPROMA)
REAL_B,INTENT(IN) ::  PGESLO (NPROMA)
REAL_B,INTENT(IN) ::  PGNORDL(NPROMA)
REAL_B,INTENT(IN) ::  PGNORDM(NPROMA)
REAL_B,INTENT(IN) ::  PCOLON (NPROMA)
REAL_B,INTENT(IN) ::  PSILON (NPROMA)
REAL_B,INTENT(IN) ::  PRINDX (NPROMA)
REAL_B,INTENT(IN) ::  PRINDY (NPROMA)

!     LOCAL:
INTEGER_M :: IBUFP1(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB2, IST, IEND, IFLDX

!     LOCAL LOGICAL SCALARS



IST   = 1
IEND  = KNUMB

IB2=(KSTGLO-1)/NPROMA+1
IFLDX=NFLDSLB1

CALL LADINEAD(IST,IEND,KASLB1,NPROMA,1,IFLDX,NSLB1,IBUFP1 &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PGNORDL,PGNORDM,PRINDX,PRINDY,PB1 &
 &,PB1(1,MSLB1UR0,1),PB1(1,MSLB1VR0,1)&
 &,PB2(1,MSLB2URL,IB2)  ,PB2(1,MSLB2VRL,IB2)&
 &,PB1(1,MSLB1U0,1) ,PB1(1,MSLB1V0,1),PB1(1,MSLB1SP0,1)&
 &,PB1(1,MSLB1U9,1) ,PB1(1,MSLB1V9,1),PB1(1,MSLB1SP9,1)&
 &,PB1(1,MSLB1UR05,1),PB1(1,MSLB1VR05,1)&
 &,PB2(1,MSLB2URL5,IB2)  ,PB2(1,MSLB2VRL5,IB2)&
 &,PB1(1,MSLB1U05,1) ,PB1(1,MSLB1V05,1),PB1(1,MSLB1SP05,1)&
 &,PB1(1,MSLB1U95,1) ,PB1(1,MSLB1V95,1),PB1(1,MSLB1SP95,1)&
 &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)&
 &,PB2(1,MSLB2USI5,IB2),PB2(1,MSLB2VSI5,IB2)&
 &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)&
 &,PB2(1,MSLB2SP1,IB2)&
 &,PB2(1,MSLB2U15,IB2),PB2(1,MSLB2V15,IB2))

RETURN
END SUBROUTINE LADAD


