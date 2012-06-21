RECURSIVE SUBROUTINE CNT0


#include "tsmbkind.h"

USE YOMCT0B  , ONLY : LECMWF
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,LCRAYPVP ,LELAM    ,&
            &LFPART2  ,LOPDIS  ,LOUTPUT  ,LMPOFF
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMOP    , ONLY : NFDBREF
USE YOMMP    , ONLY : NOUTTYPE,MYPROC    ,NPRCIDS
USE YOMMPI   , ONLY : MINTET
USE YOMIO    , ONLY : LPPTSF
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMLCZ   , ONLY : LJACDAV
USE YOMFPCT0 , ONLY : NFPCT0
USE MPL_MODULE

#ifdef DOC

!**** *CNT0*  - Routine which controls the job at level 0.

!     Purpose.
!     --------
!           Controls the job at level 0, the lowest level. The parameter
!       NCONF decides which path to follow.

!**   Interface.
!     ----------
!        *CALL* *CNT0

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        D. Giard : 83-06-15 closing NMI MIO files
!        R. El Khatib : 94-03-02 prepare inplementation of NCONF=927
!        M.Hamrud : 94-05-09  SDS statistics
!        D. Giard : 94-07-26 closing matrix files
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        M. Deque : 97-06-01 New config 903
!        D.Dent   : 97-10-01 add final timing reports
!        R. El Khatib : 99-03-09 LFPART2=NFPCT0.EQ.0
!        F.Taillefer: 99-07-15 new config 931
!        D.Dent   :   00-09-01 : MPE to MPL conversion
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ICLOSEFDB


LOGICAL :: LLFIRSTCALL=.TRUE.

INTEGER_M :: ISTACK
!     LOCAL INTEGER SCALARS
INTEGER_M :: I, ICONFI, ISTAT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEND

!     LOCAL REAL SCALARS
REAL_B :: ZCT, ZVT, ZWT


INTERFACE
#include "user_clock.h"
END INTERFACE

INTEGER_M, EXTERNAL :: GETHWM
INTEGER_M :: getstackusage

CHARACTER*9 CDCONF

!     ------------------------------------------------------------------

!*       1.    Initialize level 0 commons.
!              ---------------------------

!*       1.0   Statistics gathering

IF(LLFIRSTCALL) THEN
  CALL GSTATS(0,0)
  LLFIRSTCALL = .FALSE.
ENDIF

!*       1.1   Control post-processing

LFPART2=NFPCT0 == 0

!*       1.2   Setups up to and including main array allocations

CALL SU0YOMA

!*       1.3   Setups after main array allocations

CALL SU0YOMB

!     ------------------------------------------------------------------

!*       2.    Decide on configuration of job.
!              -------------------------------

ICONFI=IABS(NCONF)/100

!*       2.0   Integration job.

IF(ICONFI == 0)THEN
  WRITE(UNIT=NULOUT,FMT='('' INTEGRATION JOB'',2I6)')ICONFI,NCONF
  CALL CNT1

!*       2.1   Variational job.


ELSEIF(ICONFI == 1)THEN
  IF (LJACDAV) THEN
    WRITE(UNIT=NULOUT,&
     &FMT='('' HESSIAN SINGULAR VECTOR JOB '',2I6)')&
     &ICONFI,NCONF
    CALL CUN3
  ELSE
    WRITE(UNIT=NULOUT,FMT='('' VARIATIONAL JOB'',2I6)')ICONFI,NCONF
    CALL CVA1
  ENDIF

!*       2.2   2D integration job.

ELSEIF(ICONFI == 2)THEN
  WRITE(UNIT=NULOUT,FMT='('' 2D INTEGR.  JOB'',2I6)')ICONFI,NCONF
  CALL CNT1

!*       2.3   Kalman filter job.

ELSEIF(ICONFI == 3)THEN
  WRITE(UNIT=NULOUT,FMT='('' KALMAN FILTER JOB'',2I6)')ICONFI,NCONF
  CALL COV1

!*       2.4   Test of the adjoint.

ELSEIF(ICONFI == 4)THEN
  WRITE(UNIT=NULOUT,FMT='('' TEST OF THE ADJOINT'',2I6)')ICONFI,NCONF
  CALL CAD1

!*       2.5   Test of the tangent linear.

ELSEIF(ICONFI == 5)THEN
  WRITE(UNIT=NULOUT,FMT='('' TEST OF THE TANGENT'',2I6)')ICONFI,NCONF
  CALL CTL1

!*       2.6   Search for most unstable modes.

ELSEIF(ICONFI == 6)THEN
  WRITE(UNIT=NULOUT,FMT='('' UNSTABLE MODES     '',2I6)')ICONFI,NCONF
  CALL CUN1

!*       2.7   Optimal Interpolation job.

ELSEIF(ICONFI == 7)THEN
  WRITE(UNIT=NULOUT,FMT='('' OPTIMAL INTER JOB'',2I6)')ICONFI,NCONF
  CALL CAN1

!*       2.8   Sensitivity job

ELSEIF(ICONFI == 8)THEN
  WRITE(UNIT=NULOUT,FMT='('' SENSITIVITY JOB'',2I6)')ICONFI,NCONF
  CALL CGR1

!*       2.9   Setting up the initial conditions.

ELSEIF(ICONFI == 9)THEN
  IF (NCONF < 950) THEN
    WRITE(UNIT=NULOUT,FMT='('' SETTING UP INITIAL CONDITIONS''&
     &,2I6)')ICONFI,NCONF
    IF (NCONF == 940) THEN
      CALL CORMASS
    ELSEIF (NCONF == 923) THEN
      CALL INCLI0
    ELSEIF (NCONF == 903) THEN
      CALL CPREP5
    ELSEIF (NCONF == 931) THEN
      CALL INCLITC
    ELSE
      CALL CPREP1
    ENDIF
  ELSEIF (NCONF == 951) THEN
    WRITE(UNIT=NULOUT,FMT='('' SETTING UP FINAL CONDITIONS''&
     &,2I6)')ICONFI,NCONF
    CALL CPREP2
  ELSEIF (NCONF == 952) THEN
    WRITE(UNIT=NULOUT,FMT='('' SETTING UP FINAL CONDITIONS''&
     &,2I6)')ICONFI,NCONF
    CALL CPREP3
  ENDIF
ELSE
  WRITE(UNIT=NULOUT,FMT='('' ERROR CNT0  JOB'',2I6)')ICONFI,NCONF
  CALL ABOR1('CALLED IN CNT0')
ENDIF
!     ------------------------------------------------------------------

!*       3.    RUN DOWN
!              --------


!*       3.4   CLOSE FDB AND OTHER POST PROCESSING FILES

IF(NOUTTYPE == 2) THEN
  ISTAT=ICLOSEFDB(NFDBREF)
ENDIF
CALL PPFLUSH
CALL PPCLOSE
CALL PPSTAT

!*       3.5   CLOSING MATRIX FILES

IF (.NOT.LECMWF) THEN
  CALL MATCLOSE(2)
ENDIF

!*       3.6 STATISTICS

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
CDCONF='000000000'
IF(LCRAYPVP) THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' CNT0   '',A9,4F8.3)')&
   &NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT
ELSE
  WRITE(NULOUT,'('' NSTEP ='',I6,'' CNT0   '',A9,4F8.3,I12)')&
   &NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT,GETHWM()
ENDIF

IF (LOPDIS) THEN
  RSTART=RSTART+ZCT
  RVSTART=RVSTART+ZVT
  RTIMEF=RTIMEF+ZWT
  CALL OPDIS(CDCONF,'CNT0    ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
ENDIF

LLEND=.NOT.LFPART2
IF (LLEND) THEN
  CALL GSTATS(0,1)
  CALL GSTATS_OUTPUT_IFS
ENDIF

WRITE(NULOUT,*) ' *** END CNT0 *** '

IF(LLEND.AND..NOT.LMPOFF) THEN
!           gather stack usage statistics
    ISTACK = GETSTACKUSAGE()
    IF(MYPROC == 1) THEN
      WRITE(NULOUT,9000) istack

      9000 FORMAT("Stack Utilisation Information",/,&
       &"=============================",//,&
       &"Node           Size(Bytes)",/,&
       &"====           ===========",//,&
       &"   1",11x,I10)

      DO I=2,NPROC
        CALL MPL_RECV(ISTACK,KSOURCE=NPRCIDS(I),KTAG=I, &
         & CDSTRING='CNT0:')
        WRITE(NULOUT,'(I4,11X,I10)') I,ISTACK
      ENDDO
    ELSE
      CALL MPL_SEND(ISTACK,KDEST=NPRCIDS(1),KTAG=MYPROC, &
             &   CDSTRING='CNT0:')
    ENDIF
    IF (NPROC > 1) THEN
      IF(LOUTPUT) THEN
        CLOSE(NULOUT)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='CNT0:')
    ENDIF
    CALL MPL_END
ENDIF

!      -----------------------------------------------------------

RETURN
END
