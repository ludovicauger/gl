SUBROUTINE SWUVO3TL &
  &( KIDIA,KFDIA,KLON,KNU,KABS &
  &, PU5, PTR5 &
  &, PU , PTR  )
  
!**** *SWUVO3TL* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!                -> TANGENT LINEAR <-

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR OZONE
!     IN THE UV and VISIBLE SPECTRAL INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWUVO3TL* IS CALLED FROM *SW1STL*.


!        EXPLICIT ARGUMENTS :
!        --------------------
! KNU    :                     ; INDEX OF THE SPECTRAL INTERVAL
! KABS   :                     ; NUMBER OF ABSORBERS
! PU     : (KLON,KABS)         ; ABSORBER AMOUNT
!     ==== OUTPUTS ===
! PTR    : (KLON,KABS)         ; TRANSMISSION FUNCTION

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          TRANSMISSION FUNCTION ARE COMPUTED USING SUMS OF EXPONENTIALS

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------
!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        Marta Janiskova  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2002-05-09
   
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOESW    , ONLY : NEXPO3, REXPO3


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

REAL_B :: PU5(KLON,KABS)
REAL_B :: PTR5(KLON,KABS)

REAL_B :: PU(KLON,KABS)
REAL_B :: PTR(KLON,KABS)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZU5(KLON)
REAL_B :: ZU(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, JA, JL, IEXP, JX


IEXP=NEXPO3(KNU)

DO JA = 1,KABS
  DO JL=KIDIA,KFDIA
    PTR(JL,JA) =_ZERO_
    PTR5(JL,JA)=_ZERO_
  END DO
    
  DO JX=1,IEXP
    DO JL = KIDIA,KFDIA
      ZU(JL)  = PU(JL,JA)
      ZU5(JL) = PU5(JL,JA)
      
      PTR(JL,JA) = PTR(JL,JA)-REXPO3(KNU,1,JX)*REXPO3(KNU,2,JX) &
       &         * EXP(-REXPO3(KNU,2,JX)*ZU5(JL)) * ZU(JL) 
      PTR5(JL,JA) = PTR5(JL,JA)+REXPO3(KNU,1,JX) &
       &          * EXP(-REXPO3(KNU,2,JX)*ZU5(JL))
    END DO
  END DO    
ENDDO

RETURN
END SUBROUTINE SWUVO3TL
