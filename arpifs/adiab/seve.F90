SUBROUTINE SEVE(KLEV,KLON,PV1,PV2,KNLON)

!**** *SEVE* - SEcond VErtical derivative operator in Semi - Implicit

!     Purpose.
!     --------
!           Operator L to compute vertical Laplacian in non-hydrostatic
!           dynamics: formulation for semi - implicit

!**   Interface.
!     ----------
!        *CALL* *SEVE(KLEV,KLON,PV1,PV2,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES
!                PV1 OR PV2 AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES
!                PV1 OR PV2 AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PV1   : INPUT VARIABLE
!        PV2   : DERIVED VARIABLE BY VERTICAL LAPLACIAN
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Arpege/Aladin documentation

!     Author.
!     -------
!        Radmila Bubnova GMAP/COMPAS, stage MRE

!     Modifications.
!     --------------
!        Original : 93-03-21
!        L. Isaksen 96-05-05  Adapted for Message Passing
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMDYN   , ONLY : SILNPR   ,SIDELP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNLON


REAL_B :: PV1(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PV2(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: ZA (NFLEVG), ZC(NFLEVG)
REAL_B :: ZPRF(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBOT1, IBOT2, ILEV1, ILEV2, ILEV3, ITOP1, ITOP2, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZB1, ZBN

!     ------------------------------------------------------------------

!*       1.    INITIATE COEFFICIENTS OF OPERATOR L
!              -----------------------------------

DO JLEV = 1, NFLEVG
  ZPRF(JLEV) = SIDELP(JLEV)/SILNPR(JLEV)
ENDDO

ZB1 = -ZPRF(2)/(SILNPR(1)*(ZPRF(2)-ZPRF(1)))

ZBN = -ZPRF(NFLEVG)/(SILNPR(NFLEVG)*(ZPRF(NFLEVG) -ZPRF(NFLEVG-1)))

DO JLEV = 2, NFLEVG-1
  ZA(JLEV) = ZPRF(JLEV-1)/(SILNPR(JLEV)*(ZPRF(JLEV)-ZPRF(JLEV-1)))
  ZC(JLEV) = ZPRF(JLEV+1)/(SILNPR(JLEV)*(ZPRF(JLEV+1)-ZPRF(JLEV)))
ENDDO

!     ------------------------------------------------------------------

!*       2.    DERIVATE PV1 AND PUT IT IN PV2
!              ------------------------------


!*                    Top and Bottom

DO JLON = 1, KNLON
  ITOP1 = 1 + (JLON-1)*KLON
  ITOP2 = ITOP1 + KLEV
  IBOT1 = 1 + (NFLEVG-2)*KLEV + (JLON-1)*KLON
  IBOT2 = IBOT1 + KLEV

  PV2(ITOP1) =  ZB1*(PV1(ITOP1)-PV1(ITOP2))
  PV2(IBOT2) = -ZBN*ZPRF(NFLEVG-1)*PV1(IBOT1)/ZPRF(NFLEVG) +ZBN*PV1(IBOT2)
ENDDO

!*                    Other Levels

DO JLEV = 2, NFLEVG-1
  DO JLON = 1, KNLON
    ILEV1 = 1 + (JLEV-2)*KLEV + (JLON-1)*KLON
    ILEV2 = ILEV1 + KLEV
    ILEV3 = ILEV2 + KLEV

    PV2(ILEV2) = ZA(JLEV)*(PV1(ILEV1)-PV1(ILEV2))&
     &+ ZC(JLEV)*(PV1(ILEV3)-PV1(ILEV2))
  ENDDO
ENDDO

RETURN
END SUBROUTINE SEVE
