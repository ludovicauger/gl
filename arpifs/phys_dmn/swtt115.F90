!OPTIONS XOPT(NOEVAL)
SUBROUTINE SWTT115 ( KIDIA,KFDIA,KLON,KNU,KABS,KIND &
                 &, PU &
                 &, PTR                             )

!**** *SWTT115* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!****             FROZEN VERSION (CYCLE 15) OF SWTT1

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTT115* IS CALLED FROM *SW1S15*.


!        EXPLICIT ARGUMENTS :
!        --------------------
! KNU    :                     ; INDEX OF THE SPECTRAL INTERVAL
! KABS   :                     ; NUMBER OF ABSORBERS
! KIND   : (KABS)              ; INDICES OF THE ABSORBERS
! PU     : (KLON,KABS)        ; ABSORBER AMOUNT
!     ==== OUTPUTS ===
! PTR    : (KLON,KABS)        ; TRANSMISSION FUNCTION

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          TRANSMISSION FUNCTION ARE COMPUTED USING PADE APPROXIMANTS
!     AND HORNER'S ALGORITHM.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 95-01-20 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSW15  , ONLY : APAD15   ,BPAD15   ,D15


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KABS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON
INTEGER_M :: KNU



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER_M :: KIND(KABS)
REAL_B :: PU(KLON,KABS)
REAL_B :: PTR(KLON,KABS)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZR1(KLON), ZR2(KLON), ZU(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, JA, JL


!-----------------------------------------------------------------------

!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION


DO JA = 1,KABS
  IA=KIND(JA)
  DO JL = KIDIA,KFDIA
    ZU(JL) = PU(JL,JA)
    ZR1(JL) = APAD15(KNU,IA,1) + ZU(JL) * (APAD15(KNU,IA,2) +&
     &ZU(JL)&
     &* ( APAD15(KNU,IA,3) + ZU(JL) * (APAD15(KNU,IA,4) + ZU(JL)&
     &* ( APAD15(KNU,IA,5) + ZU(JL) * (APAD15(KNU,IA,6) + ZU(JL)&
     &* ( APAD15(KNU,IA,7) ))))))

    ZR2(JL) = BPAD15(KNU,IA,1) + ZU(JL) * (BPAD15(KNU,IA,2) +&
     &ZU(JL)&
     &* ( BPAD15(KNU,IA,3) + ZU(JL) * (BPAD15(KNU,IA,4) + ZU(JL)&
     &* ( BPAD15(KNU,IA,5) + ZU(JL) * (BPAD15(KNU,IA,6) + ZU(JL)&
     &* ( BPAD15(KNU,IA,7) ))))))


!*         2.      ADD THE BACKGROUND TRANSMISSION


    PTR(JL,JA) = (ZR1(JL)/ZR2(JL)) * (_ONE_-D15(KNU,IA)) + D15(KNU,IA)
  ENDDO
ENDDO

RETURN
END SUBROUTINE SWTT115
