SUBROUTINE COMMFCE2(PEGRID,KNPTE,KNFLDS)

!**** *COMMFCE2* Communicates Forecast error grid parameters - part 2


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMFCE2(..) 

!        Explicit arguments : PEGRID  - data
!        -------------------- KNPTE, KNFLDS  - dimensions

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
!        Original: 96-05-05 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC  ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNFLDS
INTEGER_M :: KNPTE



REAL_B :: PEGRID(KNPTE*KNFLDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLENR, ICHUNK, IERR, ILEN, ILREC, IMSGLEN,&
             &IOMASTER, ISENDR, ITAG1, ITAGR, JOFF, JROC

!     LOCAL REAL SCALARS
REAL_B :: ZSIGN


IBFLENR=KNPTE*KNFLDS
ICHUNK=MAX(1, NCOMBFLEN/MAX((NPROC-1),1) )
ZSIGN=_ONE_

IOMASTER=1
ITAG1=MTAGFCE+2

IF (MYPROC == IOMASTER) THEN

  DO JROC=2,NPROC
    DO JOFF=1,IBFLENR,ICHUNK
      ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
      CALL MPE_SEND(PEGRID(JOFF),ILEN,MREALT,NPRCIDS(JROC),ITAG1,0,0,0,IERR)
      IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_SEND.1')
      CALL MPE_RECV(ZSIGN,1,MREALT,NPRCIDS(JROC),&
       &ITAG1,0,0,0,ILREC,ISENDR,ITAGR,IERR)
      IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_RECV.1')
    ENDDO
  ENDDO

ELSE

  IMSGLEN=0
  DO JOFF=1,IBFLENR,ICHUNK
    ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
    CALL MPE_RECV(PEGRID(JOFF),ILEN,MREALT,NPRCIDS(IOMASTER),&
     &ITAG1,0,0,0,ILREC,ISENDR,ITAGR,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_RECV.2')
    IMSGLEN=IMSGLEN+ILREC
    CALL MPE_SEND(ZSIGN,1,MREALT,NPRCIDS(IOMASTER),ITAG1,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_SEND.2')
  ENDDO
  IF (IMSGLEN /= IBFLENR) CALL ABOR1('COMMFCE2 : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

ENDIF

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF( NPROC > 1 )THEN
  CALL MPE_BARRIER(IERR)
  IF( IERR /= 0 )THEN
    CALL ABOR1('COMMFCE2: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF

RETURN
END SUBROUTINE COMMFCE2
