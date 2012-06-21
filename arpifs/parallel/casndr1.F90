SUBROUTINE CASNDR1(PLOC,PTOT,KDIM,KTAG)


!**** *CASNDR1*  Communicate one real array to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CASNDR1(PLOC,PTOT,KDIM,KTAG)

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
!        Original: 98-02-19 
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KTAG



REAL_B :: PLOC(KDIM),PTOT(KDIM),ZBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAGR, JROC

!     ------------------------------------------------------------------

IBFLEN=KDIM

IF ( NPROC > 1.AND. LMESSP ) THEN

  ITAG1=MTAGGSUM+KTAG
  IF (MYPROC == 1) THEN
    PTOT=PLOC
    DO JROC=1,NPROC-1
      CALL MPE_RECV(ZBUF,IBFLEN,MREALT,-1,ITAG1,0,0,0,IMSGLEN,&
       &ISENDR,ITAGR,IERR)
      IF (IMSGLEN /= IBFLEN) CALL ABOR1('CASNDR1 : RECEIVED'//&
       &' MESSAGE LENGTH OF WRONG SIZE')
      PTOT=PTOT+ZBUF
    ENDDO
  ELSE
    CALL MPE_SEND(PLOC,KDIM,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' CASNDR1 : ERROR IN MPE_SEND')
  ENDIF
ELSE
  PTOT(:)=PLOC(:)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CASNDR1
