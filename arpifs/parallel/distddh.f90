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



REAL_B :: PCOMM(7),ZCOMM(7)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JROC

!     LOCAL REAL SCALARS
REAL_B :: ZDISTMAX, ZDMAX, ZDMAXR


ZDISTMAX=PCOMM(1)
IBFLEN=SIZE(PCOMM)
LDFLAG=.FALSE.

ITAG1=MTAGDDH1
IF (MYPROC == 1) THEN
  ZDMAX=ZDISTMAX
  DO JROC=2,NPROC
    CALL MPE_RECV(ZCOMM,IBFLEN,MREALT,NPRCIDS(JROC),ITAG1,&
     &0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
    IF (IMSGLEN /= IBFLEN) THEN
      WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN
      CALL ABOR1('DISTDDH: RECEIVED'//' MESSAGE LENGTH OF WRONG SIZE')
    ENDIF

    ZDMAXR=ZCOMM(1)
    IF(ZDMAXR > ZDMAX) THEN
      ZDMAX=ZDMAXR
      PCOMM(:)=ZCOMM(:)
    ENDIF
  ENDDO

ELSE
  ZCOMM(:)=PCOMM(:)
  CALL MPE_SEND(ZCOMM,IBFLEN,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' DISTDDH: ERROR IN MPE_SEND')
ENDIF

! The global max is now available on the root node. Now it will be
! broadcasted back.

ITAG2=MTAGDDH1+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPE_SEND(PCOMM,IBFLEN,MREALT,NPRCIDS(JROC),ITAG2,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' DISTDDH : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(PCOMM,IBFLEN,MREALT,NPRCIDS(1),ITAG2,0,0,0,&
   &IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' DISTDDH : ERROR IN MPE_RECV')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('DISTDDH : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
  ZDMAX=PCOMM(1)
ENDIF

!      LDFLAG = true for the processor that owns the point
!              false otherwise

IF(ZDMAX == ZDISTMAX) LDFLAG=.true.

RETURN
END SUBROUTINE DISTDDH
