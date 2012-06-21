SUBROUTINE SHUFFLE_ODB(log_io, shuffle_all, &
                       kandat, kantim, &
                       ktbmar, ktfmar, &
                       num_time_slots, &
                       kprocA, kprocB)

!== The main driver to shuffle observational data using ODB software
!

#include "tsmbkind.h"

USE yomwt, only : NWTMETHOD, LWTINDEP, LWTREMAP
USE yomdb, only : NPOOLSDB, MDIDB, L_canari
USE yomstdin, only : MIN_YEAR, WRITE_MAP
USE YOMSTDIN , ONLY : CLUSTER_CHECK, CLUSTER_TOL
USE yomparallel, only : COLLECT_NODE, MYPROC
USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB
USE YOMSTDIN , ONLY : NULOUT, DUPLICATE_CHECK, PRINT_NFIRST_OBS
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
INTEGER_M, intent(in) :: log_io, kandat, kantim, kprocA, kprocB
INTEGER_M, intent(in) :: ktbmar, ktfmar, num_time_slots
logical  , intent(in) :: shuffle_all
character(len=20) :: dbase, dbase_in, dbase_out
INTEGER_M :: iall, iret, npools, j
INTEGER_M :: i_hour, i_min, i_sec
INTEGER_M :: i_start_time, i_start_date, i_time_delta
INTEGER_M :: i_yyyy,     i_mm,     i_day,     i_day_incr
INTEGER_M :: i_yyyy_new, i_mm_new, i_day_new
logical opened_here, is_writable
REAL_B :: ZINFO

!== Initialize obsproc (routine is in ODB-lib)

CALL obsproc_init(log_io, .FALSE.)

!== Set virtual no. of procs

vnprocA = kprocA
vnprocB = kprocB
vnproc  = vnprocA * vnprocB

COLLECT_NODE = -1

MYPROC = mpl_myrank()

NULOUT = log_io
PRINT_NFIRST_OBS = 0
WRITE_MAP = .false.

!== The following database combinations are valid
!   Valid for : ECMASCR --> ECMA  (everything will be shuffled)
!               ECMA    --> CCMA  (only the active ones are shuffled)
!

if (shuffle_all) then
  dbase_in  = 'ECMASCR'
  dbase_out = 'ECMA'
  iall = 1
else
  dbase_in  = 'ECMA'
  dbase_out = 'CCMA'
  iall = 0
endif

!==   Calculate start time & date to be supplied for OBSORT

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

j = isopendb(dbase_in)
if (j == 0) then
  dbase = dbase_in
  info(1) = 0  ! The actual no. of pools upon return
  CALL OPENDB(dbase, 'OLD', info, 1) ! Writable !!
  npools = info(1)
  opened_here = .TRUE.
  is_writable = .TRUE.
else
  npools = NPOOLSDB(j)
  opened_here = .FALSE.
  is_writable = .FALSE. ! The safest option at present
endif

info(:) =  0
info(1) =  0
info(2) = -1
info(6) = iall

iret = 0
if (.not.L_canari) then
  iversion = 0
else
  iversion = 1
endif
CALL GETDB('OBSORT', iversion, iret, info(4), 3, ZINFO, 0, &
           -1, MDIDB, -1, MDIDB, MDIDB)

if (iret > 0) then
  CALL SORT_PREPARE_ODB(log_io)
  CALL OBS_SORT_ODB(log_io)
  CALL PUTDB('OBSORT', iversion, iret, info, 0, ZINFO, 0)
endif


!== Do the actual shuffle

dbase = dbase_out
info(1) = vnproc ! *** ?? What if vnproc < ODBMP_nproc ? Ans: ODB blows up !!
CALL OPENDB(dbase, 'NEW', info, 1)

CALL SHUFFLEDB(dbase_in, dbase_out, iall, kandat, kantim)

!== Handle the remaining tables
CALL UPDATE_DDR_ODB(log_io, dbase_in, dbase_out, kandat, kantim)

!== Save outgoing DB
CALL setactivedb(dbase_out)
CALL CLOSEDB(.TRUE.)

!== Close source (in) database
if (opened_here) then
  CALL setactivedb(dbase_in)
  if (is_writable) then
    CALL swapoutdb('@index', -1, .TRUE.) ! Save physically the modified "target@index"
  endif
  CALL CLOSEDB(.FALSE.) ! Do not attempt to save anything
endif

END SUBROUTINE SHUFFLE_ODB
