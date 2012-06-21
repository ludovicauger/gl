SUBROUTINE COMMNSEC1(KSEC1,KDIM)

!**** *COMMNSEC1* Send NSEC1 from PE1 to all other PE's


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMNSEC1(KSEC1,KDIM) 

!        Explicit arguments : KSEC1  - data
!        -------------------- KDIM   - dimension

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-08-08 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
USE YOMTAG   , ONLY : MTAGLCZ
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



INTEGER_M :: KSEC1(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, IOMASTER, ISEND, ISENDR, ITAG1, ITAGR, JROC


IOMASTER=1
ITAG1=MTAGLCZ

CALL MPL_BROADCAST(KSEC1(1:KDIM),KROOT=IOMASTER,KTAG=ITAG1, &
 &   CDSTRING='COMMNSEC1:')

RETURN
END SUBROUTINE COMMNSEC1
