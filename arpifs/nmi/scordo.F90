SUBROUTINE SCORDO(KORDR,PFREQR,PFREQI,PWHOU,PWORK)

!**** *SCORDO* - Order frequencies and corresponding normal modes.

!     Purpose.   To sort the frequencies and corresponding normal modes
!     --------   in ascending order.


!**   Interface.
!     ----------
!        *CALL* *SCORDO(KORDR,PFREQR,PFREQI,PWHOU,PWORK)*


!        Explicit arguments :  KORDR - number of modes (input)
!        --------------------  PFREQR - real part of frequencies (I-O)
!                              PFREQI - imaginary part of frequencies (I-O)
!                              PWHOU  - normal modes (I-O)
!                              PWORK  - work array

!        Implicit arguments :  NONE.
!        --------------------

!     Method.
!     -------

!     Externals.  none
!     ----------  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!      P.Courtier and J.F. Geleyn: A global model with varaible
!      resolution. Application to a shallow-water model.
!      Qua.J.Roi.Met.Soc. 1988.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-05-25
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KORDR

REAL_B :: PFREQR(KORDR), PFREQI(KORDR),PWHOU(KORDR,KORDR)
REAL_B :: PWORK(KORDR,KORDR)

REAL_B :: ZONER(KORDR),ZONEI(KORDR)
INTEGER_M :: INDEX(KORDR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J1, J2


!     ------------------------------------------------------------------

!*       1.    SORT FREQUENCIES.
!              ----------------

CALL XUTRII(KORDR,PFREQR,INDEX)

!     ------------------------------------------------------------------

!*       2.    REORDER FREQUENCIES AND NORMAL MODES.
!              -------------------------------------

DO J1=1,KORDR
  ZONER(J1)=PFREQR(INDEX(J1))
  ZONEI(J1)=PFREQI(INDEX(J1))
ENDDO

DO J1=1,KORDR
  PFREQR(J1)=ZONER(J1)
  PFREQI(J1)=ZONEI(J1)
ENDDO

DO J1=1,KORDR
  DO J2=1,KORDR
    PWORK(J2,J1)= PWHOU(J2,INDEX(J1))
  ENDDO
ENDDO

DO J1=1,KORDR
  DO J2=1,KORDR
    PWHOU(J2,J1)=PWORK(J2,J1)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SCORDO



