MODULE YOMGSTATS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
! Module for timing statistics. Module is internal to the GSTATS package -
! routines GSTATS, SUSTATS and STATS_OUTPUT. The logical switches are
! re-initialized in SUMPINI

! LSTATS - TRUE for gathering timing statistics
! LSTATSCPU - TRUE for gathering CPU timing  statistics
! LSYNCSTATS - TRUE for syncronization (call to barrier) at the 
!              start of timing event
! LDETAILED_STATS - TRUE for more detail in output
! LSTATS_OMP - TRUE for gathering timing statistics on OpenMP regions
!                 1001-1999
! LSTATS_COMMS - TRUE for gathering detailed timing of Message passing
!                 501-1000
! NTRACE_STATS    - max number of entries in trace
! LTRACE_STATS    - True for trace of all calls to gstats
! JPMAXSTAT - max number of separate  timers in gstats
! JPOBCOUNT_BASE - first counter for obs types
! NCALLS - number of times a timer has been switched on
! TIMESUM - total time spent with timer on
! TIMESQSUM - sum of the squares of times
! TIMEMAX - max time of all calls
! TIMESUMB - sum of times between previous timer was invoked and this
!            timer was switched on ( to be used for finding out which parts
!            of the code that is not being timed)
! TIMELCALL - time when event was switched on or resumed
! TTCPUSUM - total cpu time
! TVCPUSUM - total vector cpu time
! THISTIME - total accumulated time for this call to timing event (necessary
!            to be able to suspend and resume timer and still have it counted
!            as one timing event)
! THISTCPU - as THISTIME but for CPU time
! THISVCPU - as THISTIME but for vector CPU time
! TTCPULCALL - as TIMELCALL but for CPU time
! TVCPULCALL - as TIMELCALL but for vector CPU time
! TIME_LAST_CALL - last time GSTATS was called
! TIME_START - used for recording parallel startup time


LOGICAL :: LSTATS = .TRUE.
LOGICAL :: LSTATS_OMP = .FALSE.
LOGICAL :: LSTATS_COMMS = .FALSE.
LOGICAL :: LSTATS_MEM = .FALSE.
LOGICAL :: LSTATS_ALLOC = .FALSE.
LOGICAL :: LSTATSCPU = .TRUE.
LOGICAL :: LSYNCSTATS = .FALSE.
LOGICAL :: LDETAILED_STATS = .TRUE.
LOGICAL :: LTRACE_STATS = .FALSE.
INTEGER_M,PARAMETER :: JPMAXSTAT=2000
INTEGER_M,PARAMETER :: JPOBCOUNT_BASE=201
INTEGER_M :: NTRACE_STATS=0
INTEGER_M :: NCALLS(0:JPMAXSTAT)
INTEGER_M :: NCALLS_TOTAL=0
INTEGER_M,ALLOCATABLE :: NCALL_TRACE(:)
REAL_B :: TIMESUM(0:JPMAXSTAT)
REAL_B :: TIMESQSUM(0:JPMAXSTAT)
REAL_B :: TIMEMAX(0:JPMAXSTAT)
REAL_B :: TIMESUMB(0:JPMAXSTAT)
REAL_B :: TIMELCALL(0:JPMAXSTAT)
REAL_B :: TTCPUSUM(0:JPMAXSTAT)
REAL_B :: TVCPUSUM(0:JPMAXSTAT)
REAL_B :: THISTIME(0:JPMAXSTAT)
REAL_B :: THISTCPU(0:JPMAXSTAT)
REAL_B :: THISVCPU(0:JPMAXSTAT)
REAL_B :: TTCPULCALL(0:JPMAXSTAT)
REAL_B :: TVCPULCALL(0:JPMAXSTAT)
REAL_B :: TIME_LAST_CALL
REAL_B,ALLOCATABLE :: TIME_START(:)
REAL_B,ALLOCATABLE :: TIME_TRACE(:)
INTEGER_M,PARAMETER :: JPERR=0
INTEGER_M,PARAMETER :: JPTAGSTAT=20555
CHARACTER*50 :: CCDESC(0:JPMAXSTAT) = ""


INTEGER_M :: NPROC_STATS = 1
INTEGER_M :: MYPROC_STATS = 1
INTEGER_M,ALLOCATABLE :: NPRCIDS_STATS(:)

INTEGER_M :: NTMEM(0:JPMAXSTAT,5)=0
INTEGER_M :: NSTATS_MEM=0

END MODULE YOMGSTATS




