SUBROUTINE SWTTTL ( KIDIA, KFDIA, KLON, KNU, KA , PU5, PTR5, PU, PTR)

!**** *SWTTTL* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!                -> TANGENT LINEAR <-

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTTTL* IS CALLED FROM *SW1STL*, *SWNITL*.


!        EXPLICIT ARGUMENTS :
!        --------------------
! KNU    :                     ; INDEX OF THE SPECTRAL INTERVAL
! KA     :                     ; INDEX OF THE ABSORBER
! PU     : (KLON)             ; ABSORBER AMOUNT
!     ==== OUTPUTS ===
! PTR    : (KLON)             ; TRANSMISSION FUNCTION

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
INTEGER_M :: KA
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON
INTEGER_M :: KNU



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: PU5(KLON), PTR5(KLON)
REAL_B :: PU (KLON), PTR (KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZR15(KLON), ZR25(KLON)
REAL_B :: ZR1 (KLON), ZR2 (KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL


!-----------------------------------------------------------------------

!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION

! 100 CONTINUE

DO JL = KIDIA,KFDIA
  ZR1 (JL) = PU(JL)                   *( 1*APAD(KNU,KA,2) +&
   &PU5(JL)&
   &* ( 2*APAD(KNU,KA,3) + PU5(JL)*( 3*APAD(KNU,KA,4) + PU5(JL)&
   &* ( 4*APAD(KNU,KA,5) + PU5(JL)*( 5*APAD(KNU,KA,6) + PU5(JL)&
   &* ( 6*APAD(KNU,KA,7) ))))))

  ZR2 (JL) = PU(JL)                   *( 1*BPAD(KNU,KA,2) +&
   &PU5(JL)&
   &* ( 2*BPAD(KNU,KA,3) + PU5(JL)*( 3*BPAD(KNU,KA,4) + PU5(JL)&
   &* ( 4*BPAD(KNU,KA,5) + PU5(JL)*( 5*BPAD(KNU,KA,6) + PU5(JL)&
   &* ( 6*BPAD(KNU,KA,7) ))))))

  ZR15(JL)= APAD(KNU,KA,1) + PU5(JL) * (APAD(KNU,KA,2) + PU5(JL)&
   &* ( APAD(KNU,KA,3) + PU5(JL) * (APAD(KNU,KA,4) + PU5(JL)&
   &* ( APAD(KNU,KA,5) + PU5(JL) * (APAD(KNU,KA,6) + PU5(JL)&
   &* ( APAD(KNU,KA,7) ))))))

  ZR25(JL)= BPAD(KNU,KA,1) + PU5(JL) * (BPAD(KNU,KA,2) + PU5(JL)&
   &* ( BPAD(KNU,KA,3) + PU5(JL) * (BPAD(KNU,KA,4) + PU5(JL)&
   &* ( BPAD(KNU,KA,5) + PU5(JL) * (BPAD(KNU,KA,6) + PU5(JL)&
   &* ( BPAD(KNU,KA,7) ))))))


!*         2.      ADD THE BACKGROUND TRANSMISSION

! 200 CONTINUE


  PTR (JL) = (_ONE_-D(KNU,KA)) *&
   &( ZR1 (JL)/ZR25(JL) - ZR15(JL)*ZR2(JL)/(ZR25(JL)**2) )   
  PTR5(JL) = (ZR15(JL)/ZR25(JL)) * (_ONE_-D(KNU,KA)) + D(KNU,KA)
ENDDO

RETURN
END SUBROUTINE SWTTTL
