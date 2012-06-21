SUBROUTINE SUFFTP(KDLON,KFFTP0)

!**** *SUFFTP*  - Initialize possible numbers for FFT's

!     Purpose.
!     --------
!           Initialize possible numbers for FFT's

!**   Interface.
!     ----------
!        *CALL* *SUFFTP(KDLON,KFFTP0)

!        Explicit arguments :
!        --------------------
!        KFFTP0(KDLON) 0 ---> possible for FFT
!                      1 ---> impossible for FFT

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    none.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Philippe Courtier  *DMN*

!     Modifications.
!     --------------
!        Creation of cycle 4
!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDLON



!     ------------------------------------------------------------------

!     KFFTP0(J) : 0 ===> possible to use J for the FFT 's
!                 1 ===> not possible
INTEGER_M :: KFFTP0(KDLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I2MAX, I3MAX, I5MAX, IMIN, IN, J, J2, J3, J5


!     ------------------------------------------------------------------

!*       1.    Initialize up to IMIN-1
!              --------------------

IMIN=16
IF(KDLON <= IMIN-1)THEN
  CALL ABOR1(' ERROR IN SUFFTP0 ')
ENDIF

DO J=1,IMIN-1
  KFFTP0(J)=1
ENDDO

!     ------------------------------------------------------------------

!*       2.    Initialize from 16.
!              -------------------


I2MAX=INT(LOG(REAL(KDLON,JPRB))/LOG(_TWO_))+1
I3MAX=INT(LOG(REAL(KDLON,JPRB))/LOG(3._JPRB))+1
I5MAX=INT(LOG(REAL(KDLON,JPRB))/LOG(5._JPRB))+1
DO J=IMIN,KDLON

  IF(MOD(J,2) /= 0)THEN
    KFFTP0(J)=1
    GOTO 202
  ENDIF

  IN=J
  DO J2=1,I2MAX
    IF(MOD(IN,2) == 0)THEN
      IN=IN/2
    ENDIF
  ENDDO

  DO J3=1,I3MAX
    IF(MOD(IN,3) == 0)THEN
      IN=IN/3
    ENDIF
  ENDDO

  DO J5=1,I5MAX
    IF(MOD(IN,5) == 0)THEN
      IN=IN/5
    ENDIF
  ENDDO

  IF(IN /= 1)THEN
    KFFTP0(J)=1
  ELSE
    KFFTP0(J)=0
  ENDIF
  202 continue
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUFFTP



