!OPTIONS XOPT(NOEVAL)
SUBROUTINE SWTT15 (KIDIA,KFDIA,KLON,KNU,KA,PU,PTR)

!**** *SWTT15* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!****            FROZEN VERSION (CYCLE 15) OF SWTT

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN THE TWO SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWTT15* IS CALLED FROM *SW15*.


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
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSW15  , ONLY : APAD15   ,BPAD15   ,D15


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

REAL_B :: PU(KLON), PTR(KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZR1(KLON), ZR2(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL


!-----------------------------------------------------------------------

!*         1.      HORNER'S ALGORITHM TO COMPUTE TRANSMISSION FUNCTION


DO JL = KIDIA,KFDIA
  ZR1(JL) = APAD15(KNU,KA,1) + PU(JL) * (APAD15(KNU,KA,2) + PU(JL)&
   &* ( APAD15(KNU,KA,3) + PU(JL) * (APAD15(KNU,KA,4) + PU(JL)&
   &* ( APAD15(KNU,KA,5) + PU(JL) * (APAD15(KNU,KA,6) + PU(JL)&
   &* ( APAD15(KNU,KA,7) ))))))

  ZR2(JL) = BPAD15(KNU,KA,1) + PU(JL) * (BPAD15(KNU,KA,2) + PU(JL)&
   &* ( BPAD15(KNU,KA,3) + PU(JL) * (BPAD15(KNU,KA,4) + PU(JL)&
   &* ( BPAD15(KNU,KA,5) + PU(JL) * (BPAD15(KNU,KA,6) + PU(JL)&
   &* ( BPAD15(KNU,KA,7) ))))))


!*         2.      ADD THE BACKGROUND TRANSMISSION



  PTR(JL) = (ZR1(JL) / ZR2(JL)) * (_ONE_ - D15(KNU,KA)) + D15(KNU,KA)
ENDDO

RETURN
END SUBROUTINE SWTT15
