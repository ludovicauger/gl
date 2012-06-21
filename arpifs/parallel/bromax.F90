SUBROUTINE BROMAX(PVMAX)

!**** *BROMAX*  Communicate and calculate global max.
!               Broadcast the global max.


!     Purpose.
!     --------
!         Gather max wind contributions from all other PEs and
!         calculate the global maximum.
!         This is done in a reproducible manner. 


!**   Interface.
!     ----------
!        *CALL* *BROMAX(PVMAX)

!        Explicit arguments : PVMAX    - MAX WIND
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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original: 95-10-01 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVG
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGBRMX
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(INOUT) :: PVMAX(NFLEVG)

REAL_B :: ZVMAXREC(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JLEV, JROC


IBFLEN=NFLEVG

! Gather max wind contributions on PE1 from all other PE's

ITAG1=MTAGBRMX
IF (MYPROC == 1) THEN
  DO JROC=1,NPROC-1
    CALL MPL_RECV(ZVMAXREC(1:IBFLEN),KTAG=ITAG1, &
   & KOUNT=IMSGLEN,CDSTRING='BROMAX:')
    IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAX : RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

    DO JLEV=1,NFLEVG
      PVMAX(JLEV)=MAX(PVMAX(JLEV),ZVMAXREC(JLEV))
    ENDDO

  ENDDO
ELSE
  CALL MPL_SEND(PVMAX(1:NFLEVG),KDEST=NPRCIDS(1),KTAG=ITAG1, &
             &   CDSTRING='BROMAX:')
ENDIF

! The global max is now available on PE1. Now it will be
! broadcasted back to all other PE's.

ITAG2=MTAGBRMX+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPL_SEND(PVMAX(1:NFLEVG),KDEST=NPRCIDS(JROC),KTAG=ITAG2, &
             &   CDSTRING='BROMAX:')
  ENDDO
ELSE
  CALL MPL_RECV(PVMAX(1:IBFLEN),KTAG=ITAG2, &
   & KOUNT=IMSGLEN,CDSTRING='BROMAX:')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAX : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROMAX
