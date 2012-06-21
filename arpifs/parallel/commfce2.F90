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
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNFLDS
INTEGER_M :: KNPTE



REAL_B :: PEGRID(KNPTE,KNFLDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLENR, IERR, IMSGLEN, IOMASTER, ISENDR, ITAG1, ITAGR, JROC


IBFLENR=KNPTE*KNFLDS

IOMASTER=1
ITAG1=MTAGFCE+2

IF (MYPROC == IOMASTER) THEN

  DO JROC=2,NPROC
    CALL MPE_SEND(PEGRID,IBFLENR,MREALT,NPRCIDS(JROC),ITAG1,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(PEGRID,IBFLENR,MREALT,NPRCIDS(IOMASTER),ITAG1,0,&
   &0,0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' COMMFCE2 : ERROR IN MPE_RECV')
  IF (IMSGLEN /= IBFLENR) CALL ABOR1('COMMFCE2 : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMFCE2
