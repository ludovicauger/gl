SUBROUTINE ZERO(PA,KLEN,KJUMP,KNO)

!**** *ZERO* - Set part of array to zero


!     Purpose.
!     --------
!        To set KNO blocks of KLEN words of array PA to zero with jump
!        KJUMP between blocks.

!**   Interface.
!     ----------
!        *CALL* *ZERO(PA,KLEN,KJUMP,KNO)

!        Explicit arguments :  PA - array to be zeroed
!        --------------------  KLEN - number of words in blocks
!                              KJUMP - jump between blocks
!                              KNO - number of blocks

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-10
!        M.Hamrud : 95-12-12 Cleaning
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KJUMP
INTEGER_M :: KLEN
INTEGER_M :: KNO



REAL_B :: PA(KLEN+(KNO-1)*KJUMP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J1, J2


!*       1.    SET BLOCKS TO 0.
!              ----------------

IF(KLEN >= KNO)THEN
  DO J2=0,KNO-1
    DO J1=1,KLEN
      PA(J1+J2*KJUMP) = _ZERO_
    ENDDO
  ENDDO
ELSE
  DO J1=1,KLEN
    DO J2=0,KNO-1
      PA(J1+J2*KJUMP) = _ZERO_
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ZERO



