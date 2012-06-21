SUBROUTINE MOVINGA(V,NV,NW,VA)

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
REAL_B, INTENT(IN) :: V(NV)       ! original array
REAL_B, INTENT(INOUT) :: VA(NV)   ! averaged array
INTEGER_M, INTENT(IN) :: NV       ! length of V
INTEGER_M, INTENT(IN) :: NW       ! length of averaging window

!* 0.2 local variables
INTEGER_M NJ,J,I
REAL_B FV

VA(:)=0

 DO I = 1,NV  ! loop over array elements
  NJ=0
  FV=0.
   DO J=I-NW/2,I+NW/2,1  ! loop over window
    IF (J > 0 .and. J < (NV+1)) then ! if window element exists in original array
      NJ=NJ+1
      VA(I)=VA(I)+V(J)               ! add value
    ENDIF
   ENDDO
     VA(I)=VA(I)/FLOAT(NJ)            ! mean value
 ENDDO
 
RETURN
END




