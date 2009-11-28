SUBROUTINE DRESDDH(PRESULT,KTID,KMASK)

!**** *DRESDDH* Communicate intermediate results to master

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *

!        Explicit arguments : presult  - local result(in) on master
!        --------------------            global result(out)
!                             ktid     - flag to distinguish cases
!                                        global (0), bands (1) and
!                                        domaines/points (-1)
!                             KMASK    - domain number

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
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        S. Serrar     07-Sep-2006   PRESULT and ZBUFFER extended to include intial
!                                    values of Free Style variables
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVG
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDDH4
USE YOMMDDH  , ONLY : NDHCVSU  ,NDHCSSU  ,NDHVV    ,NDHVS ,NDHVFS
USE YOMPADDH , ONLY : NGLALIST ,NGPUMASK
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(INOUT) :: PRESULT((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+NDHVFS+1)
INTEGER(KIND=JPIM),INTENT(IN) :: KTID 
INTEGER(KIND=JPIM),INTENT(IN) :: KMASK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZRESULTS(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUFFER(:)

INTEGER(KIND=JPIM) :: I, IBFLEN, IMSGLEN, IRCV, ISIZE,&
 & ISND, ITAG1, ITAG11, J, JROC,JJ  

LOGICAL :: LLFLAG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DRESDDH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(NPROC == 1 .AND. LHOOK) CALL DR_HOOK('DRESDDH',1,ZHOOK_HANDLE)
IF(NPROC == 1) RETURN

ALLOCATE(ZBUFFER ((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+NDHVFS+1))

!     domaines and points

ISIZE=SIZE(ZBUFFER)
IBFLEN=ISIZE

!gm   write(nulout,'(" dresddh: KTID=",i6," isize=",i6)')KTID,isize

IF( MYPROC == 1)THEN
  ALLOCATE(ZRESULTS ((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+NDHVFS+1))
ENDIF

IF( KTID == -1 )THEN

!     if master initialize global result array

  IF( MYPROC == 1)THEN
    DO JJ=1,(NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+NDHVFS+1
      ZRESULTS(JJ)=0.0_JPRB
    ENDDO
  ENDIF

  ITAG1=MTAGDDH4+10*KMASK

!    send local results to master 

  CALL GSTATS(520,0)
  IF( NGPUMASK(KMASK,MYPROC) == 1 )THEN
    ITAG11=ITAG1+MYPROC
    ISND=NPRCIDS(1)
    CALL MPL_SEND(PRESULT(1:IBFLEN),KDEST=NPRCIDS(ISND),KTAG=ITAG11, &
     & CDSTRING='DRESDDH:')  
  ENDIF
  CALL GSTATS(520,1)

!    if master receive local result and derive global results

  IF (MYPROC == 1) THEN
    DO JROC = 1,NPROC
      IF( NGPUMASK(KMASK,JROC) == 1) THEN
        ITAG11=ITAG1+JROC
        IRCV=NPRCIDS(JROC)
        CALL GSTATS(520,0)
        CALL MPL_RECV(ZBUFFER(1:IBFLEN),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG11, &
         & KOUNT=IMSGLEN,CDSTRING='DRESDDH:')  
        CALL GSTATS(520,1)
        IF( IMSGLEN /= IBFLEN )THEN
          CALL ABOR1('DRESDDH: ERROR IN RECEIVED MESSAGE LENGTH')
        ENDIF
        ZRESULTS(:)=ZRESULTS(:)+ZBUFFER(:)
      ENDIF
    ENDDO

!   if master put global results back in original array

    PRESULT(:)=ZRESULTS(:)
  ENDIF

ELSE

!     global domain or latitude bands

  IF(MYPROC == 1) THEN
    LLFLAG=.FALSE.
    IF (KTID == 0) THEN
      ZRESULTS(:)=PRESULT(:)
      LLFLAG=.TRUE.
    ELSE
      DO J=2,NGLALIST(1,MYPROC)+1
        IF(NGLALIST(J,MYPROC) == KTID) THEN
          ZRESULTS(:)=PRESULT(:)
          LLFLAG=.TRUE.
        ENDIF
      ENDDO
    ENDIF
    IF(.NOT.LLFLAG) THEN
      ZRESULTS(:)=0.0_JPRB
    ENDIF
  ENDIF

  ITAG1=MTAGDDH4
  IF (MYPROC == 1) THEN

    DO JROC=2,NPROC
      LLFLAG=.FALSE.
      IF(KTID == 0) THEN
        LLFLAG=.TRUE.
      ELSE
        DO I=2,NGLALIST(1,JROC)+1
          IF(NGLALIST(I,JROC) == KTID) LLFLAG=.TRUE.
        ENDDO
      ENDIF
      IF(LLFLAG) THEN
        CALL GSTATS(520,0)
        CALL MPL_RECV(PRESULT(1:IBFLEN),KTAG=ITAG1, &
         & KOUNT=IMSGLEN,CDSTRING='DRESDDH:')  
        CALL GSTATS(520,1)
        ZRESULTS(:)=ZRESULTS(:)+PRESULT(:)
      ENDIF
    ENDDO

    PRESULT(:)=ZRESULTS(:)

  ELSE

    LLFLAG=.FALSE.
    IF( KTID == 0 )THEN
      LLFLAG=.TRUE.
    ELSE
      DO I=2,NGLALIST(1,MYPROC)+1
        IF(NGLALIST(I,MYPROC) == KTID) LLFLAG=.TRUE.
      ENDDO
    ENDIF
    CALL GSTATS(520,0)
    IF( LLFLAG )THEN
      CALL MPL_SEND(PRESULT(1:IBFLEN),KDEST=NPRCIDS(1),KTAG=ITAG1, &
       & CDSTRING='DRESDDH:')  
    ENDIF
    CALL GSTATS(520,1)
  ENDIF

ENDIF

IF( MYPROC == 1)THEN
  IF (ALLOCATED(ZRESULTS)) DEALLOCATE(ZRESULTS)
ENDIF
IF (ALLOCATED(ZBUFFER)) DEALLOCATE(ZBUFFER)

IF( NPROC > 1 )THEN
  CALL MPL_BARRIER(CDSTRING='DRESDDH:')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DRESDDH',1,ZHOOK_HANDLE)
END SUBROUTINE DRESDDH
