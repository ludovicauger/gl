      SUBROUTINE SRGEVENT(CDACT,KEVENTWR,KEVENT,KEVENTVL)

!**** SUBROUTINE SRGEVENT - SET/REMOBVE/GET  EVENT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REPORT's EVENTS (PART 1)

!**   INTERFACE
!     ---------

!        CALL SRGEVENT(CDACT,KEVENTWR,KEVENT,KEVENTVL)
!     WHERE:
!           CDACT   = ACTION
!           KEVENTWR= EVENTS WORD
!           KEVENT  = AN EVENT
!           KEVENTVL= EVENT VALUE

!        SRGEVENT CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE REPORT/DATUM EVENT IS: SET, REMOVED OR EXTRACTED.


!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMNMEV  , ONLY : NEVBITOC ,NEVUPLIM ,NEVLVLIM
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDACT

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             SET/REMOVE/GET REPORT EVENT
!                       ---------------------------


!*          1.1         AN EVENT IS DESCRIBED BY ITS POS.

      IEVENTBP = KEVENT - 1

!*          1.2         SET AN EVENT         

      IF(CDACT.EQ.'SET E')                   THEN
        IF(KEVENTVL.LT.NEVLVLIM.OR.
     &   KEVENTVL.GT.NEVUPLIM    )        THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE SRGEVENT'')')
          WRITE(NOUT,'('' EVENT VALUE NOT ACCEPTED'',I10)') KEVENTVL
          WRITE(NOUT,'('' EVENT VALUE:'',I10)') KEVENTVL
          WRITE(NOUT,'('' LOWER LIMIT:'',I10)') NEVLVLIM
          WRITE(NOUT,'('' UPPER LIMIT:'',I10)') NEVUPLIM
          CALL ENDRUN
        ENDIF
        KEVENTWR = INSERT(KEVENTWR,KEVENTVL,IEVENTBP)

!*          1.3         REMOVE AN EVENT         

      ELSEIF(CDACT.EQ.'REMOVE E')           THEN
        KEVENTWR = IBCLR(KEVENTWR,IEVENTBP)

!*          1.4         GET AN EVENT         

      ELSEIF(CDACT.EQ.'GET E')              THEN
        KEVENTVL = IBITS(KEVENTWR,IEVENTBP,       NEVBITOC )

!*          1.5         UNKNOWN ACTION

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSEV1'')')
        WRITE(NOUT,'('' UNKNOWN ACTION:'',A)') CDACT
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SRGEVENT
