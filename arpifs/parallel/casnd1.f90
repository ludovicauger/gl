SUBROUTINE CASND1(KLOC,KTOT,KDIM,KTAG)


!**** *CASND1*  Communicate one array to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CASND1(ZLOC,ZTOT,KDIM)

!        Explicit arguments : 
!        -------------------- 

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
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-12 
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MINTET


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KTAG



INTEGER_M :: KLOC(KDIM),KTOT(KDIM),KBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAGR, JROC

!     ------------------------------------------------------------------

IBFLEN=KDIM

IF ( NPROC > 1.AND. LMESSP ) THEN

  ITAG1=MTAGGSUM+KTAG
  IF (MYPROC == 1) THEN
    KTOT=KLOC
    DO JROC=1,NPROC-1
      CALL MPE_RECV(KBUF,IBFLEN,MINTET,-1,ITAG1,0,0,0,IMSGLEN,&
       &ISENDR,ITAGR,IERR)
      IF (IMSGLEN /= IBFLEN) CALL ABOR1('CASND1 : RECEIVED'//&
       &' MESSAGE LENGTH OF WRONG SIZE')
      KTOT=KTOT+KBUF
    ENDDO
  ELSE
    CALL MPE_SEND(KLOC,KDIM,MINTET,NPRCIDS(1),ITAG1,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' CASND1 : ERROR IN MPE_SEND')
  ENDIF
ELSE
  KTOT(:)=KLOC(:)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CASND1
