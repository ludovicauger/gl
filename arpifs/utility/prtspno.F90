SUBROUTINE PRTSPNO(KULOUT,KFLEV,KLEV,KNSMAX,CDVAR,PX)
#ifdef DOC

!**** *PRTSPNO* - Print spectrum

!     Purpose.
!     --------
!        Print spectrum

!**   Interface.
!     ----------
!        *CALL* *PRTSPNO(KULOUT,KFLEV,KLEV,KNSMAX,CDVAR,PX)

!        Explicit arguments :
!        --------------------
!           KULOUT : Logical unit for outputs.                   (input)
!           KFLEV  : Dimensioning                                (input)
!           KLEV   : Number of levels to print                   (input)
!           KNSMAX : Truncation                                  (input)
!           CDVAR  : Name of the variable                        (input)
!           PX     : Array containing the spectrums              (input)

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-23
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KLEV
INTEGER_M :: KNSMAX
INTEGER_M :: KULOUT

REAL_B :: PX(KFLEV,0:KNSMAX)
CHARACTER*4 CDVAR

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, I2, J1, JLEV, JN

!     ------------------------------------------------------------------

!*       1.    Prints.
!              -------

I1=(KNSMAX+1)/10
I2=MOD(KNSMAX+1,10)
DO JLEV=1,KLEV
  DO J1=1,I1
    WRITE(KULOUT,'(1X,A4,I3,10(2X,E10.4))')&
     &CDVAR,JLEV,(PX(JLEV,(J1-1)*10+JN-1),JN=1,10)
  ENDDO
  WRITE(KULOUT,'(1X,A4,I3,10(2X,E10.4))')&
   &CDVAR,JLEV,(PX(JLEV,I1*10+JN-1),JN=1,I2)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRTSPNO




