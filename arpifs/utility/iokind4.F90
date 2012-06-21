SUBROUTINE IOKIND4(KULOUT,KULTMP,CDACTION,PREAL,PMAT,KDIM1,KDIM2,KINT)

!      *IOKIND4* - read/write single precision IEEE data

!     Purpose. Compress Kalman filter matrices
!     --------

!     Method.
!     -------
!        Write one integer and one 2-D real array
!        this subroutine MUST be compiled without promoting reals
!        to double precision (-r8 with f90/epcf90, -AdQ with frt)
!        The fortran interface is kind=8, the I/O is kind=4.

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-08-05 F.Bouttier : write original
!     ------------------------------------------------------------------
!       Interface

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KULOUT,KULTMP,KDIM1,KDIM2
INTEGER_M, INTENT(INOUT) :: KINT
CHARACTER*1, INTENT(IN) :: CDACTION
REAL_B, INTENT(INOUT) :: PREAL,PMAT(KDIM1,KDIM2)
!       Local
REAL_M :: ZREAL,ZMAT(KDIM1,KDIM2)
INTEGER_M :: JJ,JK

!       1. Check kinds and warn if wrong (usually because of compiling option)

WRITE(KULOUT,*) 'I/O kind conversion: internal kind=',&
        &KIND(PMAT),'   I/O kind=',KIND(ZMAT)
IF (KIND(PMAT)==KIND(ZMAT))&
  &WRITE(KULOUT,*) ' IOKIND4 WARNING : Kind not converted'

!       2. 'W' action : convert reals to kind 4 and write

IF (CDACTION=='W') THEN
!       Convert to kind 4 and write
  ZREAL=PREAL
  ZMAT(:,:)=PMAT(:,:)
  WRITE(KULTMP) ZREAL
  WRITE(KULTMP) ((ZMAT(JJ,JK),JK=1,KDIM2),JJ=1,KDIM1),KINT

!       3. 'R' action : read and convert reals to kind 8

ELSEIF (CDACTION=='R') THEN
!       Read and convert to kind 8
  READ(KULTMP) ZREAL
  READ(KULTMP) ((ZMAT(JJ,JK),JK=1,KDIM2),JJ=1,KDIM1),KINT
  PREAL=ZREAL
  PMAT(:,:)=ZMAT(:,:)

ELSE
  CALL ABOR1('IOKIND4 ERROR - unknown action requested')
ENDIF
RETURN
END SUBROUTINE IOKIND4
