      SUBROUTINE GSTATS(KNUM,KSWITCH)

!**** *GSTATS*  - Gather timing statistics

!     PURPOSE.
!     --------
!       To gather timings for subsequent output by routine STATS_OUTPUT 
!       
!
!**   INTERFACE.
!     ----------
!       *CALL* *GSTATS(KNUM,KSWITCH)

!        EXPLICIT ARGUMENTS
!        --------------------
!        KNUM - timing event number (for list of already defined events
!               see routine STATS_OUTPUT)
!        KSWITCH  - KSWITCH=0 - switch on timer
!                   KSWITCH=1 - switch off timer
!                   KSWITCH=2 - suspend timer
!                   KSWITCH=3 - resume  timer

!        IMPLICIT ARGUMENTS
!        --------------------
!        Module YOMSTATS

!     METHOD.
!     -------
!        

!     EXTERNALS.   USER_CLOCK - timing routine
!     ----------   MPE_BARRIER - syncronization of processors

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
      
      USE YOMSTATS
      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULERR
      IMPLICIT NONE
      INTEGER,INTENT(IN) :: KNUM
      INTEGER,INTENT(IN) :: KSWITCH

      INTEGER IMOD,IERR
      REAL ZTIMED,ZCLOCK,ZTIME,ZTCPU,ZVCPU
      LOGICAL :: LLFIRST=.TRUE.
     
      INTERFACE
#include "user_clock.h"
      END INTERFACE

!     ------------------------------------------------------------------

      IF(LSTATS) THEN
        IF(KNUM/=0) THEN
          IF(LSYNCSTATS .AND. NPROC>1 .AND.
     &     (KSWITCH==0 .OR. KSWITCH==2)) THEN
            CALL MPE_BARRIER(IERR)
          ENDIF
        ENDIF
        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
        IF (LSTATSCPU.OR.KNUM==0) THEN
          CALL USER_CLOCK(PTOTAL_CP=ZTCPU,PVECTOR_CP=ZVCPU)
        ENDIF

        IF (LLFIRST) THEN
          NCALLS(:) = 0
          TIMESUM(:) = 0.0
          TIMESQSUM(:) = 0.0
          TIMEMAX(:) = 0.0
          TIMESUMB(:) = 0.0
          TTCPUSUM(:) = 0.0
          TVCPUSUM(:) = 0.0
          TIMELCALL(:) = ZCLOCK
          TIME_LAST_CALL = ZCLOCK
          LLFIRST = .FALSE.
        ENDIF

        IF(KNUM < 0 .OR. KNUM > JPMAXSTAT) CALL ABOR1('GSTATS')
        IF(KSWITCH == 0 .OR. KSWITCH == 1) THEN
          NCALLS(KNUM) = NCALLS(KNUM)+1
        ENDIF
        IMOD = MOD(NCALLS(KNUM),2)
        IF(.NOT.((KSWITCH == 0 .AND. IMOD == 1) .OR.
     &           (KSWITCH == 2 .AND. IMOD == 1) .OR.
     &           (KSWITCH == 3 .AND. IMOD == 1) .OR.
     &           (KSWITCH == 1 .AND. IMOD == 0))) THEN
          WRITE(NULERR,*) 'KNUM,KSWITCH,IMOD,NCALLS(KNUM)',
     &     KNUM,KSWITCH,IMOD,NCALLS(KNUM)
          CALL ABOR1('GSTATS')
        ENDIF
        
        IF( KSWITCH == 0 ) THEN
! Start timing event
          ZTIMED = ZCLOCK-TIME_LAST_CALL
          TIMESUMB(KNUM) = TIMESUMB(KNUM)+ZTIMED
          THISTIME(KNUM) = 0.0
          TIMELCALL(KNUM) = ZCLOCK
          TTCPULCALL(KNUM) = ZTCPU
          TVCPULCALL(KNUM) = ZVCPU
          THISTCPU(KNUM) = 0.0
          THISVCPU(KNUM) = 0.0
        ELSEIF( KSWITCH == 1 ) THEN 
! Finish timing event
          ZTIME = THISTIME(KNUM)+(ZCLOCK-TIMELCALL(KNUM))
          TIMESUM(KNUM) = TIMESUM(KNUM)+ZTIME
          TIMESQSUM(KNUM) = TIMESQSUM(KNUM)+ZTIME**2
          TIMEMAX(KNUM) = MAX(TIMEMAX(KNUM),ZTIME)
          TTCPUSUM(KNUM) = TTCPUSUM(KNUM)+THISTCPU(KNUM)+
     &     ZTCPU-TTCPULCALL(KNUM)
          TVCPUSUM(KNUM) = TVCPUSUM(KNUM)+THISVCPU(KNUM)+
     &     ZVCPU-TVCPULCALL(KNUM)
        ELSEIF( KSWITCH == 2 ) THEN 
! Suspend timing event
          ZTIMED = ZCLOCK-TIMELCALL(KNUM)
          THISTIME(KNUM) = THISTIME(KNUM)+ZTIMED
          THISTCPU(KNUM) = THISTCPU(KNUM)+ZTCPU-TTCPULCALL(KNUM)
          THISVCPU(KNUM) = THISVCPU(KNUM)+ZVCPU-TVCPULCALL(KNUM)
        ELSEIF( KSWITCH == 3 ) THEN 
! Resume timing event
          TIMELCALL(KNUM) = ZCLOCK
          TTCPULCALL(KNUM) = ZTCPU
          TVCPULCALL(KNUM) = ZVCPU
        ENDIF
        TIME_LAST_CALL = ZCLOCK
      ENDIF
      
      END SUBROUTINE GSTATS
