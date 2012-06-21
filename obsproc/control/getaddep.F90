SUBROUTINE GETADDEP(KARRAY,KDIM1,KDIM2,KNOADEP,KUPDNO,KOFFSET)

!**** SUBROUTINE GETADDEP - SET POINTERS FOR CMA ADDITIONAL DEPARTURES

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        CMA ADDITIONAL DEPARTURES POINTERS CREATION

!**   INTERFACE
!     ---------

!        CALL GETADDEP(KARRAY,KDIM1,KDIM2,KNOADEP,KUPDNO,KOFFSET)
!     WHERE:
!           KARRAY   = ARRAY OF POINTERS 
!           KDIM1    = KARRAY DIMENSION 1
!           KDIM2    = KARRAY DIMENSION 2
!           KNOADEP  = NO. OF ADDITIONAL DEPARTURES
!           KUPDNO   = NO. OF ADDITIONAL DEPARTURES
!           KOFFSET  = POINTER OFFSET

!        GETADDEP IS CALLED BY SUCMABRD

!**   METHOD
!     ------

!        CMA ADDITIONAL DEPARTURES POINTERS ARE SET.

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KNOADEP
INTEGER_M :: KOFFSET
INTEGER_M :: KUPDNO

INTEGER_M ::KARRAY  (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JAD

!*
!-----------------------------------------------------------------------

!        1.       ADDITIONAL DEPARTURES
!                 ---------------------

DO JAD =  1,KNOADEP
  KARRAY  (JAD,KUPDNO) = KOFFSET + JAD
ENDDO
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE GETADDEP



