SUBROUTINE SWTT1TL &
 &( KIDIA, KFDIA, KLON, KNU, KABS, KIND &
 &, PU5 &
 &, PTR5 &
 &, PU &
 &, PTR  &
 &)

!**** *SWTT1TL* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!                 -> TANGENT LINEAR <-

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTT1TL* IS CALLED FROM *SWUTL*, *SW1STL*.


!        EXPLICIT ARGUMENTS :
!        --------------------
! KNU    :                     ; INDEX OF THE SPECTRAL INTERVAL
! KABS   :                     ; NUMBER OF ABSORBERS
! KIND   : (KABS)              ; INDICES OF THE ABSORBERS
! PU     : (KLON,KABS)         ; ABSORBER AMOUNT
!     ==== OUTPUTS ===
! PTR    : (KLON,KABS)         ; TRANSMISSION FUNCTION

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
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-09-26

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOESW    , ONLY : APAD     ,BPAD     ,D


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

REAL_B :: PU5(KLON,KABS)
REAL_B :: PTR5(KLON,KABS)

REAL_B :: PU(KLON,KABS)
REAL_B :: PTR(KLON,KABS)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZR15(KLON), ZR25(KLON), ZU5(KLON)
REAL_B :: ZR1(KLON) , ZR2(KLON) , ZU(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, JA, JL


!-----------------------------------------------------------------------

!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION

! 100 CONTINUE

DO JA = 1,KABS
  IA=KIND(JA)
  DO JL = KIDIA,KFDIA
    ZU (JL) = PU (JL,JA)
    ZU5(JL) = PU5(JL,JA)
    ZR1 (JL) = ZU(JL)                   *( 1*APAD(KNU,IA,2) +&
     &ZU5(JL)&
     &* ( 2*APAD(KNU,IA,3) + ZU5(JL)*( 3*APAD(KNU,IA,4) + ZU5(JL)&
     &* ( 4*APAD(KNU,IA,5) + ZU5(JL)*( 5*APAD(KNU,IA,6) + ZU5(JL)&
     &* ( 6*APAD(KNU,IA,7) ))))))

    ZR2 (JL) = ZU(JL)                   *( 1*BPAD(KNU,IA,2) +&
     &ZU5(JL)&
     &* ( 2*BPAD(KNU,IA,3) + ZU5(JL)*( 3*BPAD(KNU,IA,4) + ZU5(JL)&
     &* ( 4*BPAD(KNU,IA,5) + ZU5(JL)*( 5*BPAD(KNU,IA,6) + ZU5(JL)&
     &* ( 6*BPAD(KNU,IA,7) ))))))

    ZR15(JL)= APAD(KNU,IA,1) + ZU5(JL) * (APAD(KNU,IA,2) + ZU5(JL)&
     &* ( APAD(KNU,IA,3) + ZU5(JL) * (APAD(KNU,IA,4) + ZU5(JL)&
     &* ( APAD(KNU,IA,5) + ZU5(JL) * (APAD(KNU,IA,6) + ZU5(JL)&
     &* ( APAD(KNU,IA,7) ))))))

    ZR25(JL)= BPAD(KNU,IA,1) + ZU5(JL) * (BPAD(KNU,IA,2) + ZU5(JL)&
     &* ( BPAD(KNU,IA,3) + ZU5(JL) * (BPAD(KNU,IA,4) + ZU5(JL)&
     &* ( BPAD(KNU,IA,5) + ZU5(JL) * (BPAD(KNU,IA,6) + ZU5(JL)&
     &* ( BPAD(KNU,IA,7) ))))))


!*         2.      ADD THE BACKGROUND TRANSMISSION

! 200 CONTINUE

    PTR (JL,JA) = (_ONE_-D(KNU,IA)) *&
     &( ZR1 (JL)/ZR25(JL) - ZR15(JL)*ZR2(JL)/(ZR25(JL)**2) )   
    PTR5(JL,JA) = (ZR15(JL)/ZR25(JL)) * (_ONE_-D(KNU,IA)) + D(KNU,IA)
  ENDDO
ENDDO

RETURN
END SUBROUTINE SWTT1TL
