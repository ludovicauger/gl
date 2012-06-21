SUBROUTINE CASND1(KLOC,KTOT,KDIM,KTAG,KOPT)


!**** *CASND1*  Communicate one array to the first processor

!     Purpose.
!     --------
!        Communicate one array to the first processor; that's all if KOPT=1,
!        and send this value to the other processors if KOPT/=1.

!**   Interface.
!     ----------
!        *CALL* *CASND1(KLOC,KTOT,KDIM,KTAG,KOPT)

!        Explicit arguments : 
!        -------------------- 
!          - KLOC: array from each processor
!          - KTOT: array sum of each KLOC
!          - KDIM: size of KLOC AND KTOT
!          - KTAG: tag for message passing
!          - KOPT: option for passing KTOT to all the processors

!        Implicit arguments :
!        --------------------

!     Author.
!     -------
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original:   98-02-12 
!        F. Taillefer : 12/00  add KOPT option 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM,KTAG,KOPT

INTEGER_M :: KLOC(KDIM),KTOT(KDIM),KBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAGR, JPROC

!     ------------------------------------------------------------------

IBFLEN=KDIM

IF ( NPROC > 1 ) THEN

  ITAG1=MTAGGSUM+KTAG
  IF (MYPROC == 1) THEN
    KTOT(:)=KLOC(:)
    DO JPROC = 1,NPROC-1
      CALL MPL_RECV(KBUF(1:IBFLEN),KTAG=ITAG1, &
       & KOUNT=IMSGLEN,CDSTRING='CASND1:')
      IF (IMSGLEN /= IBFLEN) CALL ABOR1('CASND1 : RECEIVED'//&
              &' MESSAGE LENGTH OF WRONG SIZE')
      KTOT(:)=KTOT(:)+KBUF(:)
    ENDDO
  ELSE
    CALL MPL_SEND(KLOC(1:KDIM),KDEST=NPRCIDS(1),KTAG=ITAG1, &
             &   CDSTRING='CASND1:')
  ENDIF

  IF (KOPT /= 1) THEN
    IF (MYPROC == 1) THEN
      DO JPROC = 2,NPROC
        ITAG1=MTAGGSUM+JPROC
        CALL MPL_SEND(KTOT(1:KDIM),KDEST=NPRCIDS(JPROC),KTAG=ITAG1, &
                 &   CDSTRING='CASND1:')
      ENDDO
    ELSE
      ITAG1=MTAGGSUM+MYPROC
      CALL MPL_RECV(KLOC(1:KDIM),KTAG=ITAG1,KOUNT=IMSGLEN,CDSTRING='CASND1:')
      KTOT(:)=KLOC(:)
    ENDIF
  ENDIF
ELSE
  KTOT(:)=KLOC(:)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CASND1
