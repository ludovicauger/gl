      SUBROUTINE SUSTATS

!**** *SUSTATS*  - Measure parallel start up time

!     PURPOSE.
!     --------
!      Measure parallel start up time
!       
!
!**   INTERFACE.
!     ----------
!       *CALL* *SUSTATS

!        EXPLICIT ARGUMENTS   None
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------
!        Module YOMSTATS

!     METHOD.
!     -------
!        

!     EXTERNALS.   USER_CLOCK - timing routine
!     ----------   MPE_SEND
!                  MPE_RECV

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Mats Hamrud ECMWF

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-11-15
!     ------------------------------------------------------------------

      USE YOMSTATS    , ONLY : TIME_START,TIMELCALL
      USE YOMCT0   , ONLY : NPROC
      USE YOMMPI   , ONLY : MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGTIME

      IMPLICIT NONE

      INTERFACE
#include "user_clock.h"
      END INTERFACE
      REAL ZTBUF(2),ZCLOCK,ZCLOCKB
      INTEGER ITAG,ILSEND,ILBUF,IERR,JROC,IRECV,ISEND
      INTEGER ILRECV,IRCVID,IRCVTAG

! MEASURE PARALLELL START UP TIME
      
      IF(NPROC > 1) THEN
        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCKB)
        CALL MPE_BARRIER(IERR)
        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
        ITAG = MTAGTIME
        IF (MYPROC /= 1) THEN
          ZTBUF(1) = ZCLOCKB
          ZTBUF(2) = ZCLOCK
          ILSEND = 2
          ISEND = 1
          CALL MPE_SEND(ZTBUF,ILSEND,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &     IERR)
          IF(IERR < 0) CALL ABOR1('SUSTATS:ERROR IN MPE_SEND')
        ELSE
          ILBUF = 2
          ALLOCATE(TIME_START(NPROC))
          TIME_START(1) = ZCLOCKB - TIMELCALL(0)
          DO JROC=2,NPROC
            IRECV = JROC
            CALL MPE_RECV(ZTBUF,ILBUF,MREALT,NPRCIDS(IRECV),ITAG,
     &       0,0,0,ILRECV,IRCVID,IRCVTAG,IERR)
            IF(IERR < 0) CALL ABOR1('SUSTATS:ERROR IN MPE_RECV')
            TIME_START(JROC) = ZTBUF(1) - TIMELCALL(0) -
     &       (ZTBUF(2)-ZCLOCK)
          ENDDO
        ENDIF
      ENDIF
           
      RETURN
      END



