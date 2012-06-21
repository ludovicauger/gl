SUBROUTINE MOVINGA(PV,KV,KW,PVA)

!*** *Movinga* - Moving average of REAL array

!    AUTHOR: PHIL WATTS      DATE : 02-01-24

!    PURPOSE.
!    -------
!    Calculate the moving average (smoothing filter) of array
!    No error checking supplied.
!
!**  INTERFACE.
!    ---------
!**  *CALL* * MOVINGA( )* 
!    WHERE V     : Input array to be averaged
!          NV    : Number of elements in V
!          NW    : Window width for filter
!          VA    : Averaged array

!**  EXTERNALS
!    ---------
!    NONE
!
!    MODIFICATIONS
!    -------------
!    NONE
!*   -----------------------------------------
#include "tsmbkind.h"

IMPLICIT NONE

!* 0.1 global variables
INTEGER_M, INTENT(IN) ::  KV       ! length of V
INTEGER_M, INTENT(IN) ::  KW       ! length of averaging window
REAL_B, INTENT(IN) :: PV(KV)       ! original array
REAL_B, INTENT(INOUT) :: PVA(KV)   ! averaged array

!* 0.2 local variables
INTEGER_M INJ,J,I

PVA(:)=0

DO I = 1,KV  ! loop over array elements
  INJ=0
  DO J=I-KW/2,I+KW/2,1  ! loop over window
    IF (J > 0 .AND. J < (KV+1)) then ! if window element exists in original array
      INJ=INJ+1
      PVA(I)=PVA(I)+PV(J)               ! add value
    ENDIF
  ENDDO
  PVA(I)=PVA(I)/REAL(INJ)            ! mean value
ENDDO

RETURN
END SUBROUTINE MOVINGA




