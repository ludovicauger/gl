SUBROUTINE SWTTAD ( KIDIA, KFDIA, KLON, KNU, KA , PU5, PTR5, PU, PTR)

!**** *SWTTAD* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!                -> ADJOINT <-

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTTAD* IS CALLED FROM *SW1SAD*, *SWNIAD*.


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
!        ORIGINAL : 96-10-17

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


  PTR5(JL) = (ZR15(JL)/ZR25(JL)) * (_ONE_-D(KNU,KA)) + D(KNU,KA)



!     ==================================================================

!          10.     ADJOINT COMPUTATIONS
!                  -------------------- 

  ZR1(JL)=_ZERO_
  ZR2(JL)=_ZERO_

!*         2.      ADD THE BACKGROUND TRANSMISSION

  ZR1(JL) = ZR1(JL) + (_ONE_-D(KNU,KA))*PTR(JL)/ZR25(JL)
  ZR2(JL) = ZR2(JL) - (_ONE_-D(KNU,KA))*PTR(JL)*ZR15(JL)/(ZR25(JL)**2)
  PTR(JL) = _ZERO_


!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION

  PU(JL) = PU(JL) + ZR2(JL)           *( 1*BPAD(KNU,KA,2) +&
   &PU5(JL)&
   &* ( 2*BPAD(KNU,KA,3) + PU5(JL)*( 3*BPAD(KNU,KA,4) + PU5(JL)&
   &* ( 4*BPAD(KNU,KA,5) + PU5(JL)*( 5*BPAD(KNU,KA,6) + PU5(JL)&
   &* ( 6*BPAD(KNU,KA,7) ))))))
  ZR2(JL) = _ZERO_

  PU(JL) = PU(JL) + ZR1(JL)           *( 1*APAD(KNU,KA,2) +&
   &PU5(JL)&
   &* ( 2*APAD(KNU,KA,3) + PU5(JL)*( 3*APAD(KNU,KA,4) + PU5(JL)&
   &* ( 4*APAD(KNU,KA,5) + PU5(JL)*( 5*APAD(KNU,KA,6) + PU5(JL)&
   &* ( 6*APAD(KNU,KA,7) ))))))
  ZR1(JL) = _ZERO_

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SWTTAD
