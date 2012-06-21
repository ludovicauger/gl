SUBROUTINE GATHERSUM(PLOC,PTOT,KDIM)

!**** *GATHERSUM*  Communicate and calculate global sum on PE1.
!                  Broadcast the result back to all other PE's.
!                  Results are not reproducible (only used for 
!                  diagnostic purposes).


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *GATHERSUM(PLOC,PTOT,KDIM)

!        Explicit arguments : PLOC - input array with local data
!        -------------------- PTOT - array used for accumulating the
!                                    global sum
!                             KDIM - dimension of PLOC and PTOT

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-04-04 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



REAL_B,INTENT(IN)    :: PLOC(KDIM)
REAL_B,INTENT(INOUT) :: PTOT(KDIM)

REAL_B :: ZBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JL, JROC


IBFLEN=KDIM
PTOT(:)=PLOC(:)
ZBUF(:)=PLOC(:)

ITAG1=MTAGGSUM
IF (MYPROC == 1) THEN
  DO JROC=1,NPROC-1
    CALL MPE_RECV(ZBUF,IBFLEN,MREALT,-1,ITAG1,0,0,0,IMSGLEN,&
     &ISENDR,ITAGR,IERR)
    IF (IMSGLEN /= IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

!          Messages are received in random order     

    DO JL=1,KDIM
      PTOT(JL)=PTOT(JL)+ZBUF(JL)
    ENDDO

  ENDDO
ELSE
  CALL MPE_SEND(PLOC,KDIM,MREALT,NPRCIDS(1),ITAG1,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_SEND')
ENDIF

! The global sum is now available on the root node. Now it will be
! broadcasted to all other PE's.

ITAG2=MTAGGSUM+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPE_SEND(PTOT,KDIM,MREALT,NPRCIDS(JROC),ITAG2,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(PTOT,IBFLEN,MREALT,NPRCIDS(1),ITAG2,0,0,0,&
   &IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' GATHERSUM : ERROR IN MPE_RECV')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE GATHERSUM
