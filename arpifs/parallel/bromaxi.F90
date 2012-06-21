SUBROUTINE BROMAXI(KMAXI)

!**** *BROMAXI*  Communicate and calculate global max.
!               Broadcast the global max.


!     Purpose.
!     --------
!         Gather max integer values from all other PEs and
!         calculate the global maximum.
!         This is done in a reproducible manner. 


!**   Interface.
!     ----------
!        *CALL* *BROMAXI(KMAXI)

!        Explicit arguments : KMAXI    - MAX INTEGER VALUE
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  - communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton *ECMWF*   (after BROMAX)

!     Modifications.
!     --------------
!        Original: 00-02-10 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGBRMX
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE


IMPLICIT NONE


INTEGER_M,INTENT(INOUT) :: KMAXI        

!     LOCAL INTEGER SCALARS
INTEGER_M               :: IMAXI
INTEGER_M :: IBFLEN, IMAX, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JROC


IBFLEN=1

! Gather max wind contributions on PE1 from all other PE's

ITAG1=MTAGBRMX
IF (MYPROC == 1) THEN
  DO JROC=1,NPROC-1
    CALL MPL_RECV(IMAXI,KTAG=ITAG1, &
   & KOUNT=IMSGLEN,CDSTRING='BROMAXI:')
    IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAXI : RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

    KMAXI=MAX(KMAXI,IMAXI)

  ENDDO
ELSE
  IMAXI=KMAXI
  CALL MPL_SEND(IMAXI,KDEST=NPRCIDS(1),KTAG=ITAG1, &
             &   CDSTRING='BROMAXI:')
ENDIF

! The global max is now available on PE1. Now it will be
! broadcasted back to all other PE's.

ITAG2=MTAGBRMX+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPL_SEND(IMAXI,KDEST=NPRCIDS(JROC),KTAG=ITAG2, &
             &   CDSTRING='BROMAXI:')
  ENDDO
ELSE
  CALL MPL_RECV(IMAXI,KSOURCE=NPRCIDS(1),KTAG=ITAG2, &
   & KOUNT=IMSGLEN,CDSTRING='BROMAXI:')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAXI : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROMAXI
