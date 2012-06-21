SUBROUTINE SHUFFLE_ODB(log_io, shuffle_all, force_writable, force_swapout, &
                       kandat, kantim, &
                       ktbmar, ktfmar, &
                       num_time_slots, &
                       kprocA, kprocB)

!== The main driver to shuffle observational data using ODB software
!

#include "tsmbkind.h"
#include "yomdb_defs.h"

USE yomwt, only : NWTMETHOD, LWTINDEP, LWTREMAP
USE yomdb
USE yomstdin, only : MIN_YEAR, WRITE_MAP
USE YOMSTDIN , ONLY : CLUSTER_CHECK, CLUSTER_TOL
USE yomparallel, only : COLLECT_NODE, MYPROC
USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB
USE YOMSTDIN , ONLY : NULOUT, DUPLICATE_CHECK, PRINT_NFIRST_OBS
USE yomvar, only : NUPTRA
USE MPL_MODULE, ONLY : MPL_MYRANK

implicit none

INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
#include "bool_setparam_obsort.h"
END INTERFACE

INTERFACE
#include "wtfunc_obsort.h"
END INTERFACE

INTEGER_M :: info(6), iversion
INTEGER_M, external :: isopendb
INTEGER_M, intent(in) :: log_io, kprocA, kprocB
INTEGER_M, intent(inout) :: kandat, kantim
INTEGER_M, intent(in) :: ktbmar, ktfmar, num_time_slots
logical  , intent(in) :: shuffle_all, force_writable, force_swapout
character(len=20) :: dbase_in, dbase_out
INTEGER_M :: iall, iret, npools, j, iuptra
INTEGER_M :: i_hour, i_min, i_sec
INTEGER_M :: i_start_time, i_start_date, i_time_delta
INTEGER_M :: i_yyyy,     i_mm,     i_day,     i_day_incr
INTEGER_M :: i_yyyy_new, i_mm_new, i_day_new
logical opened_here, is_writable
REAL_B :: ZINFO
character(len=30) :: cltransmode
character(len=100) :: env

#include "openmp_obs.h"

!== The following database combinations are valid
!   Valid for : ECMASCR --> ECMA  (everything will be shuffled)
!               ECMA    --> CCMA  (only the active ones are shuffled)
!

if (shuffle_all) then
  dbase_in  = 'ECMASCR'
  dbase_out = 'ECMA'
  cltransmode = 'ECMASCR --> ECMA'
  if (.not.L_reduc) then
    iall = 1
  else
    iall = 2
  endif
else
  dbase_in  = 'ECMA'
  dbase_out = 'CCMA'
  cltransmode = 'ECMA --> CCMA'
  if (.not.L_canari) then
      iversion = 0
      iall = 0
  else
      iversion = 1
      iall = 1
      if (L_canalt) iall = 2
      if (L_reduc) iall = -iall
  endif
endif

MYPROC = mpl_myrank()
write(0,*) MYPROC,': Entering SHUFFLE_ODB for '//trim(cltransmode)

!== Initialize obsproc (routine is in ODB-lib)

CALL obsproc_init(log_io, .FALSE.)

!== Set virtual no. of procs

vnprocA = kprocA
if (kprocB /= 0) then
  vnprocB = kprocB
  vnproc  = vnprocA * vnprocB
  COLLECT_NODE = -1
else
  vnprocB = 1
  vnproc  =1
  COLLECT_NODE = 1
endif

NULOUT = log_io
PRINT_NFIRST_OBS = 0
WRITE_MAP = .false.

!== Open input database (if not already open)

iuptra = NUPTRA
NUPTRA = -9999 ! Turn translator mode on

j = isopendb(dbase_in)
is_writable = force_writable
L_swapout = force_swapout

if (j == 0) then
  info(1) = 0  ! The actual no. of pools upon return
  if (is_writable) then
    CALL OPENDB(dbase_in, 'OLD', info, 1)
  else
    CALL OPENDB(dbase_in, 'READONLY', info, 1)
  endif
  npools = info(1)
  opened_here = .TRUE.
else
  CALL ctxinitdb(dbase_in, ' ', 0)
  npools = NPOOLSDB(j)
  opened_here = .FALSE.
endif

!==   Calculate start time & date to be supplied for OBSORT

if (kandat == 0) then
 info(1)=-1
 CALL GETATDB('@DESC', -1, INFO, 1)
 kandat=ROBHDR(1,MDB_ANDATE_AT_DESC)
 kantim=ROBHDR(1,MDB_ANTIME_AT_DESC)
 info(1)=-1
 CALL PUTATDB('@DESC', -1, INFO, 1)
endif
call getenv("ODB_ANALYSIS_DATE",env)
if (env == ' ') then
  write(env,'(''ODB_ANALYSIS_DATE='',i8)') kandat
  call putenv(env)
  write(env,'(''ODB_ANALYSIS_TIME='',i6.6)') kantim
  call putenv(env)
endif

i_hour = KANTIM/10000 - abs(KTBMAR)/60
i_min  = mod(KANTIM/100,100) - mod(abs(KTBMAR),60)
i_sec  = mod(KANTIM,100)

if (i_min < 0) then
  i_min = 60 - abs(i_min)
  i_hour = i_hour - 1
endif

i_yyyy = KANDAT/10000
i_mm   = mod(KANDAT/100,100)
i_day  = mod(KANDAT,100)

if (i_hour < 0) then
  i_hour = 24 - abs(i_hour)

  i_day_incr = -1
  CALL updcal2(&
   &i_day,     i_mm,     i_yyyy,&
   &i_day_incr,&
   &i_day_new, i_mm_new, i_yyyy_new)

  i_day  = i_day_new
  i_mm   = i_mm_new
  i_yyyy = i_yyyy_new
endif

i_start_time = i_hour * 10000 + i_min * 100 + i_sec
i_start_date = i_yyyy * 10000 + i_mm  * 100 + i_day

MIN_YEAR = i_yyyy  ! Needed in REF_TIME-subroutine

CALL setparam_obsort(log_io,'TIME_INIT_YYYYMMDD',i_start_date,iret)
CALL setparam_obsort(log_io,'TIME_INIT_HHMMSS',i_start_time,iret)
CALL setparam_obsort(log_io,'NUM_TIME_SLOTS',num_time_slots,iret)
if (num_time_slots > 1) then
  i_time_delta = (KTFMAR - KTBMAR)/(num_time_slots-1)
else
  i_time_delta = (KTFMAR - KTBMAR)
endif
CALL setparam_obsort(log_io,'TIME_DELTA_4DVAR',i_time_delta,iret)
CALL setparam_obsort(log_io,'TIMERANGE_CHECK',.TRUE.,iret)

!== And now generate timeslots

call gen_timeslot_data(log_io)

!== Weighting parameters (now hardcoded to avoid unexpected results)

DUPLICATE_CHECK = .true. 
NWTMETHOD = 107      ! Special handling for obstypes #7
LWTINDEP  = .true.   ! Every obstype treated separately (needed for #107) ?
LWTREMAP  = .true.   ! Remap (Randomize) obs. after logical partitioning ?
CLUSTER_CHECK = .false. ! Spatial cluster checking across proc. boundaries
!CLUSTER_CHECK = .true. ! Spatial cluster checking across proc. boundaries
CLUSTER_TOL = 10000    ! Spatial cluster checking tolerance in microdegrees

!== Establish destination processors

info(:) =  0
info(1) =  0
info(2) = -1
info(6) = iall

iret = 0
 CALL GETDB('OBSORT', iversion, iret, info(4), 3, ZINFO, 0, &
          -1, MDIDB, -1, MDIDB, MDIDB)

 if (iret > 0) then
   CALL SORT_PREPARE_ODB(log_io)
   CALL OBS_SORT_ODB(log_io)  
   CALL PUTDB('OBSORT', iversion, iret, info, 0, ZINFO, 0)
 endif

!== Open output database

info(1) = vnproc ! *** ?? What if vnproc < ODBMP_nproc ? Answer: ODB currently aborts ;-(
CALL OPENDB(dbase_out, 'NEW', info, 1)

!== Do the actual shuffle

CALL SHUFFLEDB(dbase_in, dbase_out, iall, kandat, kantim)

!== Handle the remaining tables

CALL UPDATE_DDR_ODB(log_io, dbase_in, dbase_out, kandat, kantim)

!== Save outgoing DB

CALL setactivedb(dbase_out)
CALL CLOSEDB(.TRUE.)

!== Switch back to source (in) database and update "target@index" (if allowed)

CALL setactivedb(dbase_in)

if (is_writable) then
  CALL swapoutdb('@index', -1, .TRUE.) ! Save physically the modified "target@index"
endif

!== Close source (in) database

if (opened_here) then
  CALL CLOSEDB(is_writable) ! Do not attempt to save anything (else than "target@index" above)
endif

!== Restore non-translator (or whatever was previous) mode
NUPTRA = iuptra

write(0,*) MYPROC,': Leaving SHUFFLE_ODB for '//trim(cltransmode)

END SUBROUTINE SHUFFLE_ODB
