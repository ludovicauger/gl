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
!        MPL_SEND, MPL_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-04-04 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        C. Fischer 01-03-08 - receive in prescribed order for reproducibility
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC, MYRECVG
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



REAL_B,INTENT(IN)    :: PLOC(KDIM)
REAL_B,INTENT(INOUT) :: PTOT(KDIM)

REAL_B :: ZBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ITAG1, ITAG2, JL, JROC&
           &,IRECV


IBFLEN=KDIM
PTOT(:)=PLOC(:)
ZBUF(:)=PLOC(:)

ITAG1=MTAGGSUM
IF (MYPROC == 1) THEN
  DO JROC=1,NPROC-1
    IRECV=MYRECVG(JROC)
    CALL MPL_RECV(ZBUF(1:IBFLEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG1, &
     & KOUNT=IMSGLEN,CDSTRING='GATHERSUM:')
    IF (IMSGLEN /= IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

!          Messages are received in prescribed order -> Reproducibility is ok

    DO JL=1,KDIM
      PTOT(JL)=PTOT(JL)+ZBUF(JL)
    ENDDO

  ENDDO
ELSE
  CALL MPL_SEND(PLOC(1:KDIM),KDEST=NPRCIDS(1),KTAG=ITAG1, &
           &   CDSTRING='GATHERSUM:')
ENDIF

! The global sum is now available on the root node. Now it will be
! broadcasted to all other PE's.

ITAG2=MTAGGSUM+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPL_SEND(PTOT(1:KDIM),KDEST=NPRCIDS(JROC),KTAG=ITAG2, &
           &   CDSTRING='GATHERSUM:')
  ENDDO
ELSE
  CALL MPL_RECV(PTOT(1:IBFLEN),KSOURCE=NPRCIDS(1),KTAG=ITAG2, &
   & KOUNT=IMSGLEN,CDSTRING='GATHERSUM:')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('GATHERSUM : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE GATHERSUM
