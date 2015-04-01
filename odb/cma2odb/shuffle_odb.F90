SUBROUTINE SHUFFLE_ODB(log_io, dbase_in, dbase_out,   &
                     & force_writable, force_swapout, &
                     & kandat, kantim, knmxupd,       &
                     & ktbmar, ktfmar,                &
                     & num_time_slots,                &
                     & kprocA, kprocB,                &
                     & KWTMETHOD, LdWTINDEP, LdWTREMAP, LIFS, kobs_averaged, & 
                     & force_all) 

!== The main driver to shuffle observational data using ODB software
!  R. El Khatib 21-Jan-2011 Env.variable force_all <=> force selection of all observations
!  V. Guidard   12-Jun-2012 Properly initialize new variable LL_ecmwf

USE PARKIND1  ,ONLY   : JPIM     ,JPRB
USE YOMHOOK   ,ONLY   : LHOOK,   DR_HOOK

USE yomancs, only     : NMDI
USE yomwt, only       : NWTMETHOD, LWTINDEP, LWTREMAP
USE yomdb
USE yomstdin, only    : MIN_YEAR, WRITE_MAP
USE YOMSTDIN , ONLY   : CLUSTER_CHECK, CLUSTER_TOL
USE yomparallel, only : COLLECT_NODE, MYPROC
USE yomvirt  , ONLY   : vnproc, vnprocA, vnprocB
USE YOMSTDIN , ONLY   : NULOUT, DUPLICATE_CHECK, PRINT_NFIRST_OBS
USE yomvar, only      : NUPTRA
USE MPL_MODULE, ONLY  : MPL_MYRANK, MPL_NPROC
USE yomct0, only      : LECMWF

USE odb_module

implicit none
#include "getactivedb.h"
#include "getatdb.h"
#include "putatdb.h"
#include "opendb.h"
#include "ctxinitdb.h"
#include "update_obsdb.h"
#include "getdb.h"
#include "putdb.h"
#include "shuffledb.h"
#include "setactivedb.h"
#include "closedb.h"
#include "swapoutdb.h"
#include "sort_prepare_odb.h"
#include "obs_sort_odb.h"
#include "ref_time.h"
#include "create_averaged_values.h"
#include "create_averaged_values_over_angles.h"

INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
#include "bool_setparam_obsort.h"
END INTERFACE

#include "wtfunc_obsort.h"

INTEGER(KIND=JPIM) :: info(7), iversion, ipes
INTEGER(KIND=JPIM), external :: isopendb
INTEGER(KIND=JPIM), intent(in) :: log_io, kprocA, kprocB
INTEGER(KIND=JPIM), intent(inout) :: kandat, kantim, num_time_slots  !XXX num_time_slots (out)
INTEGER(KIND=JPIM), intent(in) :: ktbmar, ktfmar, knmxupd
INTEGER(KIND=JPIM), intent(in) :: KWTMETHOD
logical  , intent(in) :: force_writable, force_swapout, LdWTINDEP, LdWTREMAP, LIFS
logical  , intent(in), optional :: force_all
character(len=*), intent(in) :: dbase_in, dbase_out
INTEGER(KIND=JPIM), optional, intent(in) :: kobs_averaged
INTEGER(KIND=JPIM) :: iall, iret, npools, j, iuptra, imxupd, nb_obs_per_pools
INTEGER(KIND=JPIM) :: i_hour, i_min, i_sec, iobs_averaged
INTEGER(KIND=JPIM) :: i_start_time, i_start_date, i_time_delta
INTEGER(KIND=JPIM) :: i_yyyy,     i_mm,     i_day,     i_day_incr
INTEGER(KIND=JPIM) :: i_yyyy_new, i_mm_new, i_day_new
INTEGER(KIND=JPIM) :: ihandle, imxupd_db, imxenkf_db, imxenda_db, imxfcdiag_db, inumtsl
INTEGER(KIND=JPIM) :: init_ref_time, i_end_time, i_end_date, iend_ref_time  
INTEGER(KIND=JPIM) :: nmypools, irows, ipoolno, jpool
INTEGER(KIND=JPIM) :: idistribtype_db
INTEGER(KIND=JPIM), allocatable :: mypools(:)
logical :: opened_here, is_writable, LLtransform, LLshuffle, LLddr_init, LLmake_tslotindex
logical :: LLfeedback
REAL(KIND=JPRB) :: ZINFO(0)
character(len=30) :: cltransmode
character(len=64) ::  cdname
character(len=100) :: env
REAL(KIND=JPRB) :: ZHOOK_HANDLE
integer(KIND=JPIM), allocatable :: itnumtsl(:)

real (KIND=JPRB), allocatable :: stat_hdr(:), stat_body(:) ! *dp*

#include "openmp_obs.h"

!== The following database combinations are valid
!   Valid for : ECMASCR --> ECMA  (everything will be shuffled)
!               ECMA    --> CCMA  (only the active ones are shuffled)
!               ECMA    --> ECMA  (no shuffle performed; ECMA only updated)


IF (LHOOK) CALL DR_HOOK('SHUFFLE_ODB',0,ZHOOK_HANDLE)

CALL GSTATS(1773,0)

!===================================================================
write (log_io,*) 'shuffle_odb called with kandat=',kandat, &
             & ' kantim=',kantim,&
             & ' ktbmar=',ktbmar,&
             & ' ktfmar=',ktfmar,&
             & ' num_time_slots=',num_time_slots
if (present(kobs_averaged)) write (log_io,*) ' kobs_averaged=', kobs_averaged
!===================================================================
cltransmode = trim(dbase_in)//' --> '//trim(dbase_out)
LLshuffle = (dbase_in /= dbase_out)
is_writable = force_writable
iversion=0
LLtransform = .FALSE.
idistribtype_db = NMDI
if(PRESENT(force_all))then
  if(force_all)then
    iall=1
  else
    iall=0
  endif
endif
if (L_setactive) then
!*AF I do not want to change the original ECMA
  is_writable=.false.
endif
if (.NOT.LECMWF) then
  if (dbase_out == 'CCMA') then
    if (.not.L_canari) then
      iall = 0  
    else
      iversion = 1
      iall = 1
      if (L_canalt) iall = 2
    endif
  endif
  if (.not.LLshuffle) iall=0   !XXXX ecma-> ecma
endif

MYPROC = mpl_myrank()
if (MYPROC == 1) write(0,*) 'Entering SHUFFLE_ODB for '//trim(cltransmode)

!== Open input database (if not already open)  

iuptra = NUPTRA
NUPTRA = -9999 ! Turn translator mode on

j = isopendb(dbase_in)
L_swapout = force_swapout

imxupd = knmxupd

if (j == 0) then
  info(1) = 0  ! The actual no. of pools upon return
  if (is_writable) then
    CALL OPENDB(dbase_in, 'OLD', info, 2)
  else
    CALL OPENDB(dbase_in, 'READONLY', info, 2)
  endif
  if (knmxupd == -1) imxupd = info(2)
  npools = info(1)
  opened_here = .TRUE.
  if(.not.LLshuffle) call init_odb_tables  ! *dp*  ecma->ecma
else
  ihandle = getactivedb()
  imxupd_db = ODB_getval(ihandle, '$nmxupd')
  imxenkf_db = ODB_getval(ihandle, '$nmxenkf')
  imxenda_db = ODB_getval(ihandle, '$nmxenda')
  imxfcdiag_db = ODB_getval(ihandle, '$nmxfcdiag')
  if (imxupd == -1) imxupd = imxupd_db        ! Got it right now ... uh ?
  CALL ctxinitdb(dbase_in, ' ', 0, imxupd_db, imxenkf_db, imxenda_db, imxfcdiag_db) ! Need *TRUE* $NMXUPD here ?!
  npools = NPOOLSDB(j)
  opened_here = .FALSE.
endif

iobs_averaged=0
if (L_setactive .and. dbase_out == 'CCMA') then
!*AF compute averaged values
  if (present(kobs_averaged)) then
    iobs_averaged=kobs_averaged
  else
    iobs_averaged=0
  endif
  DUPLICATE_CHECK=.FALSE.
  LLtransform=.TRUE.
  if (myproc == 1) then
    write(0,*) 'LECMWF = ', LECMWF, ' L_setactive = ', L_setactive, ' dbase_out = ', dbase_out, ' iobs_averaged = ', iobs_averaged
  endif
  if (iobs_averaged <0) then
    call create_averaged_values_over_angles()
  else
    call create_averaged_values(myproc, iobs_averaged)
  endif
  iret = 0 
  if (iobs_averaged<0) then
    iversion=1
  else
    iversion=0
  endif
  CALL GETDB('SET_ACTIVE',iversion,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)

!*AF set active data of obsvalue!=true_obsvalue to keep new obsvalue only
  if (iret > 0) then
    idistribtype_db = ROBHDR(1,MDB_DISTRIBTYPE_AT_HDR) ! we assume they all have the same distribtype (we do not mix in a given database)
    do j=1,iret
     ROBHDR(j,MDBDSTA) = IBSET(int(ROBHDR(j,MDBDSTA)),0) ! *dp*
     ROBHDR(j,MDBRST) = IBSET(int(ROBHDR(j,MDBRST)),0) ! *dp*
     ROBHDR(j, MDB_DISTRIBTYPE_AT_HDR) = 0
    enddo
  endif
  CALL PUTDB('SET_ACTIVE',iversion,iret,info,0,ZINFO,0)
 
if(iall==1 .or. iobs_averaged /= 0)then
  ihandle = getactivedb()
  nmypools = ODB_poolinfo(ihandle)
  allocate(mypools(nmypools))
  nmypools = ODB_poolinfo(ihandle, mypools)

  do jpool=1,nmypools
    ipoolno = mypools(jpool)

    iret = 0
    iversion = 0
    CALL GETDB('SIZE_HDR', iversion, iret, info, 0, ZINFO, 0, &
              & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB)

    irows = iret
    CALL PUTDB('SIZE_HDR', iversion, iret, info, 0, ZINFO, 0)
!
! How many rows in index table for this pool? --> same than in hdr table
! create table @index to be able to set distribtype = 1 for SSMI RAIN
!-- Index (initial & unsorted) --
    iret = ODB_remove(ihandle, '@index', poolno=IPOOLNO)
    INFO(1) = irows
    INFO(2) = IPOOLNO
    INFO(3) = -1  ! means we do not want to sort data by tslot_at_index
    INFO(4) = 1  ! means we want to set links
    CALL GETATDB('@INDEX', -1, INFO, 2)
    DO J=1,irows
      ROBHDR(J,MDB_PROCID_AT_INDEX) = IPOOLNO
      ROBHDR(J,MDB_ABNOB_AT_INDEX) = -abs(MDIDB)
      ROBHDR(J,MDB_MAPOMM_AT_INDEX) = -abs(MDIDB)
      ROBHDR(J,MDB_MAPTOVSCV_AT_INDEX) = -abs(MDIDB)
      ROBHDR(J,MLNK_INDEX2HDR(1)) = 0  ! initialise offset to 0; will be rest in putatdb
      ROBHDR(J,MLNK_INDEX2HDR(2)) = 1
    ENDDO
    CALL PUTATDB('@INDEX', -1, INFO, 4)
  end do
  deallocate(mypools)
endif

endif

!== Initialize obsproc (routine is in ODB-lib)

CALL obsproc_init(log_io)

!== Set virtual no. of procs

if (MYPROC == 1) then
  write(0,'(1x,a,5i12)')'SHUFFLE_ODB: KWTMETHOD,kprocA,kprocB=',&
       &                              KWTMETHOD,kprocA,kprocB
endif

vnprocA = kprocA
if (kprocB /= 0) then
  vnprocB = kprocB
  vnproc  = vnprocA * vnprocB
  COLLECT_NODE = -1
else
  vnprocB = 1
  vnproc  = 1
  COLLECT_NODE = 1
endif

if (trim(dbase_out) == 'CCMA') then
  ipes = MPL_NPROC()
else
  ipes = vnproc
endif

if (MYPROC == 1) then
  write(0,'(1x,a,5i12)')'SHUFFLE_ODB: vnprocA,vnprocB,vnproc,ipes,COLLECT_NODE=',&
       &                              vnprocA,vnprocB,vnproc,ipes,COLLECT_NODE
endif

NULOUT = log_io
PRINT_NFIRST_OBS = 0
WRITE_MAP = .false.

!==   Calculate start time & date to be supplied for OBSORT

i_time_delta=0
if (LECMWF) then   !  internal read on DDRS if parameter not present
!-- this will fail, if DDRs are not yet present, as just after ECMWF/bufr2odb
!   therefore under LECMWF = true  (see shuffle.F90) kandat & num_time_slots must be defined
!   otherwise we abort already in shuffle.F90
  if ((kandat == 0).or.(num_time_slots <= 0)) then
    iret=0
!*AF BEGIN CHANGES 13/04/2010
    CALL GETDB('TIME_INFO',0,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
    if (kandat == 0) then
      kandat = int(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
      kantim = int(ROBDDR(1, MDB_ANTIME_AT_DESC))
    endif
    i_start_date=int(ROBDDR(1, MDB_INIDATE_AT_DESC))
    i_start_time=int(ROBDDR(1, MDB_INITIME_AT_DESC))
    num_time_slots=int(ROBDDR(1, MDB_NUMTSL_AT_DESC))
    CALL PUTDB('TIME_INFO',0,iret,info,0,ZINFO,0)
    iret=0
    CALL GETDB('TIME_INFO',1,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
    if (iret > 0) then
      if (num_time_slots <= 0) then
         CALL ref_time(i_start_date,i_start_time,init_ref_time)
         i_end_date=int(ROBHDR(iret, MDB_ENDDATE_AT_TIMESLOT_INDEX)) ! last row contains last timeslot because it is ordered in time_info.sql
         i_end_time=int(ROBHDR(iret, MDB_ENDTIME_AT_TIMESLOT_INDEX))
         CALL ref_time(i_end_date,i_end_time,iend_ref_time)
         if (num_time_slots > 1) then
            i_time_delta = (iend_ref_time - init_ref_time)/(num_time_slots-1)
         else
            i_time_delta = iend_ref_time - init_ref_time
         endif
      endif

    CALL PUTDB('TIME_INFO',1,iret,info,0,ZINFO,0)
    endif
  endif
else ! .not.LECMWF
  iret=0
!*AF BEGIN CHANGES 13/04/2010
  CALL GETDB('TIME_INFO',0,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
  kandat = int(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
  kantim = int(ROBDDR(1, MDB_ANTIME_AT_DESC))
  i_start_date=int(ROBDDR(1, MDB_INIDATE_AT_DESC))
  i_start_time=int(ROBDDR(1, MDB_INITIME_AT_DESC))
  num_time_slots=int(ROBDDR(1, MDB_NUMTSL_AT_DESC))
  CALL PUTDB('TIME_INFO',0,iret,info,0,ZINFO,0)
  iret=0
  CALL GETDB('TIME_INFO',1,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
  if (iret > 0) then
    if (num_time_slots <= 0) then
!MTO  num_time_slots=int(maxval(ROBHDR(:, MDB_TIMESLOT_AT_TIMESLOT_INDEX))) !PB ???
      allocate(itnumtsl(iret)) 
        itnumtsl(:)=int(ROBHDR(1:iret,MDB_TIMESLOT_AT_TIMESLOT_INDEX))
        num_time_slots=maxval(itnumtsl) ; deallocate(itnumtsl)
      CALL ref_time(i_start_date,i_start_time,init_ref_time)
      i_end_date=int(ROBHDR(iret, MDB_ENDDATE_AT_TIMESLOT_INDEX)) ! last row contains last timeslot because it is ordered in time_info.sql
      i_end_time=int(ROBHDR(iret, MDB_ENDTIME_AT_TIMESLOT_INDEX))
      CALL ref_time(i_end_date,i_end_time,iend_ref_time)
      if (num_time_slots > 1) then
        i_time_delta = (iend_ref_time - init_ref_time)/(num_time_slots-1)
      else
        i_time_delta = iend_ref_time - init_ref_time
      endif
    endif

    CALL PUTDB('TIME_INFO',1,iret,info,0,ZINFO,0)
  endif
  info(1)=-1
  CALL GETATDB('@DESC', -1, INFO, 1)
  env=TRANSFER(ROBHDR(1,MDB_EXPVER_AT_DESC),env)
  call codb_putenv('EXPVER='//trim(env))
  info(1)=-1
  call PUTATDB('@DESC',-1,info,1)
endif

if (LECMWF.and.(kandat == 0)) then
  info(1)=-1
  CALL GETATDB('@DESC', -1, INFO, 1)
  kandat=ROBHDR(1,MDB_ANDATE_AT_DESC)
  kantim=ROBHDR(1,MDB_ANTIME_AT_DESC)
  info(1)=-1
  CALL PUTATDB('@DESC', -1, INFO, 1)
endif

if (LECMWF.or.(i_time_delta==0)) then
  i_hour = KANTIM/10000 - abs(KTBMAR)/60
  i_min  = mod(KANTIM/100,100) - mod(abs(KTBMAR),60)
  i_sec  = mod(KANTIM,100)

  do while (i_min < 0)
    i_min = i_min + 60
    i_hour = i_hour - 1
  enddo

  i_yyyy = KANDAT/10000
  i_mm   = mod(KANDAT/100,100)
  i_day  = mod(KANDAT,100)

  do while (i_hour < 0)
    i_hour = i_hour + 24

    i_day_incr = -1
    CALL updcal2(&
     & i_day,     i_mm,     i_yyyy,&
     & i_day_incr,&
     & i_day_new, i_mm_new, i_yyyy_new) 

    i_day  = i_day_new
    i_mm   = i_mm_new
    i_yyyy = i_yyyy_new
  enddo

  i_start_time = i_hour * 10000 + i_min * 100 + i_sec
  i_start_date = i_yyyy * 10000 + i_mm  * 100 + i_day

  if (abs(num_time_slots) > 1) then
    i_time_delta = (KTFMAR - KTBMAR)/(abs(num_time_slots)-1)
  else
    i_time_delta = (KTFMAR - KTBMAR)
  endif
!===================================================================
write (log_io,*) 'shuffle_odb sets: i_start_date=',i_start_date, &
               & ' i_start_time=',i_start_time, &
               & ' num_time_slots=',num_time_slots, &
               & ' i_time_delta=',i_time_delta
!===================================================================
else
  i_yyyy = KANDAT/10000
endif

MIN_YEAR = i_yyyy  ! Needed in REF_TIME-subroutine

CALL setparam_obsort(log_io,'TIME_INIT_YYYYMMDD',i_start_date,iret)
CALL setparam_obsort(log_io,'TIME_INIT_HHMMSS',i_start_time,iret)
CALL setparam_obsort(log_io,'NUM_TIME_SLOTS',abs(num_time_slots),iret)
CALL setparam_obsort(log_io,'TIME_DELTA_4DVAR',i_time_delta,iret)
CALL setparam_obsort(log_io,'TIMERANGE_CHECK',.TRUE.,iret)

call codb_getenv('ODB_ANALYSIS_DATE',env)
if (env == ' ') then
  write(env,'("ODB_ANALYSIS_DATE=",i8.8)') kandat
  call codb_putenv(env)
  write(env,'("ODB_ANALYSIS_TIME=",i6.6)') kantim
  call codb_putenv(env)
endif

!== And now generate timeslots

call gen_timeslot_data(log_io)

!== Has this been a database created from feedback BUFR ?

LLfeedback=.false.
call codb_getenv("FEEDBACK_INPUT",env)
LLfeedback = (env=="yes" .or. env=="YES")

!== Weighting parameters (now hardcoded to avoid unexpected results)

DUPLICATE_CHECK = .true. 

!!NWTMETHOD = 107      ! Special handling for obstypes #7
!!LWTINDEP  = .true.   ! Every obstype treated separately (needed for #107 & #207) ?
!!LWTREMAP  = .true.   ! Remap (Randomize) obs. after logical partitioning ?

NWTMETHOD = KWTMETHOD
LWTINDEP = LdWTINDEP
LWTREMAP = LdWTREMAP

CLUSTER_CHECK = .false. ! Spatial cluster checking across proc. boundaries
!CLUSTER_CHECK = .true. ! Spatial cluster checking across proc. boundaries
CLUSTER_TOL = 10000    ! Spatial cluster checking tolerance in microdegrees

!== If input database was 'ECMASCR' or 'ECMA', and output is the same as input database,
!   then check whether BUFR-data was present.
!   If present, then we must initialize & fill some tables
!   (this is for bufr2odb-mode)

if ((dbase_in == 'ECMASCR' .or. dbase_in == 'ECMA') .AND. &
   & (dbase_out == dbase_in)) then 
  LLtransform = .FALSE.
  CALL update_obsdb(log_io, dbase_in, dbase_out, LLtransform, &
   & force_writable, force_swapout, kandat, kantim, imxupd, abs(num_time_slots), LLfeedback, LIFS) 
endif


!== Perform OBS_SORT if applicable

if (.not.LLshuffle) goto 100

if (L_setactive .and. dbase_out == 'CCMA') then
  !*AF data is in degrees
  if (iall==1) then
    LLtransform = .TRUE.
    DUPLICATE_CHECK=.FALSE.
  endif
endif

!== Establish destination processors

info(:) =  0
info(1) =  0
info(2) = -1
info(6) = iall
info(7) = ipes

iret = 0
info(4) = 1
CALL GETDB('OBSORT', 0, iret, info(4), 4, ZINFO, 0, &
         & -1, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

if (iret > 0) then
! MTO  ROBSU(:, MDB_TARGET_AT_INDEX) = ROBSU(:, MDB_DISTRIBID_AT_HDR) + MPL_NPROC()
  do j=1,iret
    ROBSU(j, MDB_TARGET_AT_INDEX) = ROBSU(j, MDB_DISTRIBID_AT_HDR) + MPL_NPROC()
  enddo
  CALL PUTDB('OBSORT', 0, iret, info, 0, ZINFO, 0)
endif

iret = 0
info(4) = 0
info(6) = iall
info(7) = ipes
CALL GETDB('OBSORT', 0, iret, info(4), 4, ZINFO, 0, &
 & -1, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

if (iret > 0) then
  CALL SORT_PREPARE_ODB(log_io, LLtransform)
  if (num_time_slots < 0) then
    inumtsl = 1
  else
    inumtsl = num_time_slots
  endif
  CALL OBS_SORT_ODB(log_io, inumtsl)
  CALL PUTDB('OBSORT', 0, iret, info, 0, ZINFO, 0)
endif

iret = 0
info(4) = 2  ! allsky observations have now a different distribtype
info(6) = iall

CALL GETDB('OBSORT', iversion, iret, info(4), 3, ZINFO, 0, &
 & -1, MDIDB, -1, MDIDB, MDIDB, MDIDB)

if (iret > 0) then
  nb_obs_per_pools = iret/vnprocA
  ipoolno = 1
  ROBSU(:, MDB_TARGET_AT_INDEX) = vnprocA
  do irows=1, IRET
    ROBSU(irows, MDB_TARGET_AT_INDEX) = ipoolno
    if (nb_obs_per_pools > 0 .and. MOD(irows, nb_obs_per_pools) == 0 .and. ipoolno < vnprocA) ipoolno = ipoolno + 1
  enddo
  
  
  CALL PUTDB('OBSORT', iversion, iret, info, 0, ZINFO, 0)
endif


!== Open output database

! *** A puzzle: What if vnproc < ODBMP_nproc ? 
!     The answer: ODB now allocates more pools (up to ODBMP_nproc) automatically !!

!!write(0,*)'SHUFFLE/DEBUG: vnproc=',vnproc
if (LECMWF .and. .not.L_setactive .and. iall /= 1 ) then
  info(1) = 0  ! The actual no. of pools upon return
  CALL OPENDB(dbase_out, 'OLD', info, 1)
else
  if(.not.LIFS) info(1)=vnproc  ! MTO
  CALL OPENDB(dbase_out, 'NEW', info, 1)
end if

!== Do the actual shuffle
!   Here we need the *TRUE* '$NMXUPD' as defined in data layout
!   (... before we go genuinely dynamic ...)

ihandle = getactivedb()
imxupd_db = ODB_getval(ihandle, '$nmxupd')
imxenkf_db = ODB_getval(ihandle, '$nmxenkf')
imxenda_db = ODB_getval(ihandle, '$nmxenda')
imxfcdiag_db = ODB_getval(ihandle, '$nmxfcdiag')
CALL GSTATS(1773,2)
CALL GSTATS(535,0)
CALL SHUFFLEDB(dbase_in, dbase_out, iall, kandat, kantim, imxupd_db, ipes)
CALL GSTATS(535,1)
CALL GSTATS(1773,3)

!== Handle the remaining tables

LLddr_init = .FALSE.    
LLmake_tslotindex = .FALSE. ! ... since @index already done in SHUFFLEDB
CALL UPDATE_DDR_ODB(log_io, dbase_in, dbase_out, &
 & kandat, kantim, -1, imxupd, &
 & LLtransform, LLddr_init, LLmake_tslotindex) 

!== Gather information for poolmask-table & save outgoing DB

CALL setactivedb(dbase_out)
CALL gather4poolmask(L_swapout)
if (L_setactive .and. dbase_out == 'CCMA') then
  if (iobs_averaged<0) then
    iversion=1
  else
    iversion=0
  endif
  CALL GETDB('SET_ACTIVE',iversion,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
!*AF reset datum_status to 0 for further "standard" processing
    do j=1,iret
      ROBHDR(j,MDBDSTA) = IBCLR(int(ROBHDR(j,MDBDSTA)),0) ! *dp*
      ROBHDR(j,MDBRST) = IBCLR(int(ROBHDR(j,MDBRST)),0) ! *dp*
      ROBHDR(j, MDB_DISTRIBTYPE_AT_HDR) = idistribtype_db
    enddo
  CALL PUTDB('SET_ACTIVE',iversion,iret,info,0,ZINFO,0)
endif
CALL CLOSEDB(.TRUE.)

!== Switch back to source (in) database and update "target@index" (if allowed)

100 continue

if (.not.LLshuffle) then
  !== Gather information for poolmask-table
  CALL setactivedb(dbase_out)
  CALL gather4poolmask(L_swapout)
endif

CALL setactivedb(dbase_in)

if (LLshuffle .and. is_writable) then
  cdname = '@index' 
  CALL swapoutdb(cdname, -1,.TRUE.) ! Save physically the modified "target@index"
endif

!== Close source (in) database

if (opened_here) then
  CALL CLOSEDB(is_writable) ! Do not attempt to save anything (else than "target@index" above)
endif

!== Restore non-translator (or whatever was the previous) mode
NUPTRA = iuptra

if (MYPROC == 1) write(0,*) 'Leaving SHUFFLE_ODB for '//trim(cltransmode)

CALL GSTATS(1773,1)

IF (LHOOK) CALL DR_HOOK('SHUFFLE_ODB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SHUFFLE_ODB
