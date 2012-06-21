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

IF (MYPROC == IOMASTER) THEN

  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPL_SEND(KSEC1(1:KDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG1, &
             &   CDSTRING='COMMNSEC1:')
  ENDDO
ELSE
  CALL MPL_RECV(KSEC1(1:KDIM),KSOURCE=NPRCIDS(IOMASTER),KTAG=ITAG1, &
   & KOUNT=IMSGLEN,CDSTRING='COMMNSEC1:')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMNSEC1 : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMNSEC1
