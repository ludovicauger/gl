SUBROUTINE SWUVO3AD &
  &( KIDIA,KFDIA,KLON,KNU,KABS &
  &, PU5, PTR5 &
  &, PU , PTR  )
  
!**** *SWUVO3AD* - COMPUTES THE SHORTWAVE TRANSMISSION FUNCTIONS
!                -> ADJOINT <-

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR OZONE
!     IN THE UV and VISIBLE SPECTRAL INTERVALS.

!**   INTERFACE.
!     ----------
!          *SWUVO3AD* IS CALLED FROM *SW1SAD*.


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

REAL_B :: ZU5(KLON,KABS)
REAL_B :: ZU(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, JA, JL, IEXP, JX


IEXP=NEXPO3(KNU)

DO JA = 1,KABS
  DO JL=KIDIA,KFDIA
    PTR5(JL,JA)=_ZERO_
  END DO
    
  DO JX=1,IEXP
    DO JL = KIDIA,KFDIA
      ZU5(JL,JA) = PU5(JL,JA)
      PTR5(JL,JA) = PTR5(JL,JA)+REXPO3(KNU,1,JX) &
       &          * EXP(-REXPO3(KNU,2,JX)*ZU5(JL,JA))
    END DO
  END DO    
ENDDO

!  -----------------------------------------------------------
!        -------  ADJOINT COMPUTATION --------
!  -----------------------------------------------------------

!*   Initialization

ZU(:) = _ZERO_

DO JA = KABS,1,-1
  
  DO JX=IEXP,1,-1
    DO JL = KIDIA,KFDIA
      ZU(JL) = ZU(JL) - REXPO3(KNU,1,JX)*REXPO3(KNU,2,JX) &
       &     * EXP(-REXPO3(KNU,2,JX)*ZU5(JL,JA))*PTR(JL,JA)
      PU(JL,JA) = PU(JL,JA) + ZU(JL)
      ZU(JL) = _ZERO_
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    PTR(JL,JA) =_ZERO_
  ENDDO
ENDDO
  
RETURN
END SUBROUTINE SWUVO3AD
