SUBROUTINE DISTDDH(PCOMM,LDFLAG)

!**** *DISTDDH* Communicate and calculate global max.
!               Distance of single points for sumddh


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *DISTDDH(PCOMM,LDFLAG)

!        Explicit arguments : PCOMM       - things to communicate
!        -------------------- LDFLAG      - Flag processor that owns
!                                          global naximum 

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original: 95-10-01 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDDH1
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULERR


IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDFLAG



REAL_B :: PCOMM(7),ZCOMMIN(7),ZCOMMOUT(8)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JROC, IMAXPROC

!     LOCAL REAL SCALARS
REAL_B :: ZDMAX


IBFLEN=SIZE(ZCOMMIN)
LDFLAG=.FALSE.

ITAG1=MTAGDDH1

IF (MYPROC == 1) THEN
  ZDMAX=PCOMM(1)
  ZCOMMOUT(1:7)=PCOMM(:)
  ZCOMMOUT(8)=NPRCIDS(1)
  IMAXPROC=NPRCIDS(1)
  DO JROC=2,NPROC
    CALL MPE_RECV(ZCOMMIN,IBFLEN,MREALT,NPRCIDS(JROC),ITAG1,&
     &0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
    IF (IMSGLEN /= IBFLEN) THEN
      WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN
      CALL ABOR1('DISTDDH: RECEIVED'//' MESSAGE LENGTH OF WRONG SIZE')
    ENDIF

    IF(ZCOMMIN(1) > ZDMAX) THEN
      ZDMAX=ZCOMMIN(1)
      ZCOMMOUT(1:7)=ZCOMMIN(:)
!       record in ZCOMMOUT(8) the PE number which owns the point which is
!       closest to the DDH point.
!       If more than one PE has the same distance to a DDH point,
!       only the first such processor is selected.
      ZCOMMOUT(8)=NPRCIDS(JROC)
      IMAXPROC=NPRCIDS(JROC)
    ENDIF
  ENDDO

ELSE
  ZCOMMIN(:)=PCOMM(:)
  CALL MPE_SEND(ZCOMMIN,IBFLEN,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' DISTDDH: ERROR IN MPE_SEND')
ENDIF

! The global max is now available on the root node. Now it will be
! broadcasted back.

IBFLEN=SIZE(ZCOMMOUT)
ITAG2=MTAGDDH1+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPE_SEND(ZCOMMOUT,IBFLEN,MREALT,NPRCIDS(JROC),ITAG2,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' DISTDDH : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(ZCOMMOUT,IBFLEN,MREALT,NPRCIDS(1),ITAG2,0,0,0,&
   &IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' DISTDDH : ERROR IN MPE_RECV')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('DISTDDH : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
  ZDMAX=ZCOMMOUT(1)
  IMAXPROC=ZCOMMOUT(8)
ENDIF

PCOMM(:)=ZCOMMOUT(1:7)

!      LDFLAG = true for the processor that owns the point
!              false otherwise

IF(IMAXPROC == MYPROC) LDFLAG=.true.

RETURN
END SUBROUTINE DISTDDH
