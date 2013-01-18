SUBROUTINE DISTRIBUTE_ODB(log_io, dbase_in,           &
                     & force_writable, force_swapout, &
                     & kandat, kantim, knmxupd,       &
                     & ktbmar, ktfmar,                &
                     & num_time_slots)


!== The main driver to distribute observational data using ODB software

USE PARKIND1  ,ONLY : JPIM,    JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE yomparallel, only : MYPROC
USE yomvirt  , ONLY   : vnproc
USE YOMSTDIN , ONLY   : NULOUT
USE MPL_MODULE, ONLY  : MPL_MYRANK, MPL_NPROC, MPL_BARRIER

USE yomct0b, only     : LECMWF
USE yomstdin, only    : MIN_YEAR
USE odb_module

implicit none
INTERFACE
#include "getactivedb.h"
#include "opendb.h"
#include "ctxinitdb.h"
#include "getdb.h"
#include "putdb.h"
#include "distributedb.h"
#include "setactivedb.h"
#include "closedb.h"
#include "swapoutdb.h"
END INTERFACE


INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
#include "bool_setparam_obsort.h"
END INTERFACE

INTEGER(KIND=JPIM)                 :: info(7), iversion, ipes
INTEGER(KIND=JPIM), external       :: isopendb
INTEGER(KIND=JPIM), intent(in)     :: log_io
INTEGER(KIND=JPIM), intent(in)     :: ktbmar, ktfmar, knmxupd
INTEGER(KIND=JPIM), intent(inout)  :: kandat,kantim, num_time_slots
logical  , intent(in)              :: force_writable, force_swapout
character(len=*), intent(in)       :: dbase_in
INTEGER(KIND=JPIM)                 :: iall, iret, npools, i, j, k
INTEGER(KIND=JPIM)                 :: imxupd, imxupd_db, imxenkf_db, imxfcdiag_db
INTEGER(KIND=JPIM)                 :: nb_rows, nb_lpools
INTEGER(KIND=JPIM),allocatable     :: iobstype(:), icodetype(:), isensor(:), iwindow_offset(:)
INTEGER(KIND=JPIM)                 :: npoolmask_len
INTEGER(KIND=JPIM)                 :: ihandle
INTEGER(KIND=JPIM), allocatable    :: poolno_list(:,:)
logical                            :: opened_here
INTEGER(KIND=JPIM)                 :: i_hour, i_min, i_sec
INTEGER(KIND=JPIM)                 :: i_start_time, i_start_date, i_time_delta
INTEGER(KIND=JPIM)                 :: init_ref_time, ioffset, i_end_time, i_end_date, iend_ref_time  !XXXX
INTEGER(KIND=JPIM)                 :: i_yyyy,     i_mm,     i_day,     i_day_incr
INTEGER(KIND=JPIM)                 :: i_yyyy_new, i_mm_new, i_day_new, II
character(len=100)                 :: env

REAL(KIND=JPRB)                    :: ZINFO(0)
REAL(KIND=JPRB)                    :: ZHOOK_HANDLE

#include "openmp_obs.h"

!== The following database combinations are valid
!               ECMA    --> ECMA  (distribute on the model grid)
!               CCMA    --> CCMA  (distribute on the model grid)


IF (LHOOK) CALL DR_HOOK('DISTRIBUTE_ODB',0,ZHOOK_HANDLE)

!===================================================================

MYPROC = mpl_myrank()
if (MYPROC == 1) write(0,*) 'Entering DISTRIBUTE_ODB for '//trim(dbase_in)

if (.not. force_writable ) then
  if (MYPROC == 1) write(0,*) 'Warning *** DISTRIBUTE_ODB requires ODB ', &
             trim(dbase_in), 'to be writable. Nothing will be done...'
else

!== Open input database (if not already open)   

  j = isopendb(dbase_in)
  L_swapout = force_swapout

  if (j == 0) then
    info(1) = 0  ! The actual no. of pools upon return
!*AF    write(0,*) 'OPENDB in DISTRIBUTE_ODB ', dbase_in
    CALL OPENDB(dbase_in, 'OLD', info, 2)
    if (knmxupd == -1) imxupd = info(2)
    npools = info(1)
    opened_here = .TRUE.
  else
    ihandle = getactivedb()
    imxupd_db = ODB_getval(ihandle, '$nmxupd')
    imxenkf_db = ODB_getval(ihandle, '$nmxenkf')
    imxfcdiag_db = ODB_getval(ihandle, '$nmxfcdiag')
    if (knmxupd == -1) then 
        imxupd = imxupd_db        ! Got it right now ... uh ?
    else
       imxupd = knmxupd
    end if
    CALL ctxinitdb(dbase_in, ' ', 0, imxupd_db, imxenkf_db, imxfcdiag_db) ! Need *TRUE* $NMXUPD here ?!
    npools = NPOOLSDB(j)
    opened_here = .FALSE.
  endif

!== Initialize obsproc (routine is in ODB-lib)

  CALL obsproc_init(log_io)

  NULOUT = log_io
  if (trim(dbase_in) == 'CCMA') then
    vnproc = MPL_NPROC()
  end if
  ipes = vnproc
  if (MYPROC == 1) then
    write(0,'(1x,a,5i12)')'DISTRIBUTE_ODB: vnproc,ipes',&
         &                                 vnproc,ipes
  endif

if (LECMWF .and. trim(dbase_in) == 'CCMA') then
!*AF So here everything is in timeslot_index and desc tables
  num_time_slots = 0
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

end if

!== Establish destination processors

  iall = 0
  nb_rows = 0
  info(:) =  0
  info(1) =  0
  info(2) = -1
  info(6) = iall
  info(7) = ipes

   if (trim(dbase_in) .eq. 'CCMA') then     ! we process all pools having distribtype = 1
      iversion=1                            ! but window_offset by window_offset
   else
      iversion=0
   end if

  CALL GETDB('OBSDIST', iversion, nb_rows, info, 0, ZINFO, 0, &
           & -1, MDIDB, -1, -1, -1, -1) 
!*AF  write(0,*) 'DISTRIBUTE_ODB OBSDIST nb_rows = ', nb_rows
!*AF
! Loop over various (codetype,obstype,sensor)
! We assume we have only one (codetype,obstype,sensor) in the sub-database to redistribute
! problem if not true because we will destroy this database...
  if (nb_rows > 0) then
    allocate(iobstype(nb_rows))
    allocate(icodetype(nb_rows))
    allocate(isensor(nb_rows))
    allocate(iwindow_offset(nb_rows))

    if (trim(dbase_in) .eq. 'CCMA') then     ! fill window_offset
!    write(0,*) 'CCMA number of window_offset = ', nb_rows
       DO II=1,nb_rows
          iobstype(II) = -1
          icodetype(II) = -1
          isensor(II) =  -1
          iwindow_offset(II) =   ROBHDR (II, MDB_WINDOW_OFFSET) 
       ENDDO
    else ! ECMA
       DO II=1,nb_rows
          iobstype(II) = ROBHDR (II, MDBOTP)
          icodetype(II) = ROBHDR (II, MDB_CODETYPE_AT_HDR)
          isensor(II) = ROBHDR (II, MDBSSIA)
          iwindow_offset(II) = -1               
       ENDDO
    end if
    CALL PUTDB('OBSDIST', iversion, iret, info, 0, ZINFO, 0)
! Get list of pools having distribtype = 1
    if (trim(dbase_in) .eq. 'CCMA') then     ! we process at the same time all pools having distribtype = 1
       allocate(poolno_list(nb_rows,vnproc))
       do i=1, nb_rows                 ! nb_rows is the number of subwindows
         do j=1, vnproc
           poolno_list(i,j) = j + vnproc*nb_rows + (i - 1) * vnproc
         end do
       end do
    else 
       allocate(poolno_list(nb_rows,npools)) 
!*AF       write(0,*) 'DISTRIBUTE_ODB OBSDIST_POOLNO nb_rows = ', nb_rows
       poolno_list(:,:) = 0;
       do i= 1, nb_rows
         iret = 0
! for each (obstype,codetype,sensor), I will get the list of pools
         CALL GETDB('OBSDIST_POOLNO', iversion, iret, info, 0, ZINFO, 0, &
                  & -1, -1, -1, iobstype(i), icodetype(i), isensor(i)) 
!*AF         write(0,*) 'iobstype(i), icodetype(i), isensor(i) = ', iobstype(i), icodetype(i), isensor(i)
!*AF         write(0,*) 'OBSDIST_POOLNO = ', iret
         if (iret > 0) then
            nb_lpools = iret
            if (nb_lpools < vnproc) then
              nb_lpools = vnproc
            end if
            poolno_list(i, 1) = ROBSU(1, MDB_PROCID_AT_INDEX) ! min procid
            do j = 2, nb_lpools
              poolno_list(i, j) = poolno_list(i, j-1) + 1
            end do
!*AF            write(0,*) 'isensor = ', isensor(i), poolno_list(i, 1), &
!*AF                                                 poolno_list(i, nb_lpools) 
            CALL PUTDB('OBSDIST_POOLNO', iversion, iret, info, 0, ZINFO, 0)
         end if
       end do
    end if
! now we have the list of pools for this sub-database

!   if (trim(dbase_in) .eq. 'CCMA') then     ! we process all pools having distribtype = 1
! remove redundant pools in poolno_list
!     nb_rows = 1  ! we run distributedb only once
!   end if
!== Do the actual shuffle
     do i=1, nb_rows
         CALL DISTRIBUTEDB(dbase_in, iall, ipes, imxupd, &
              i, iobstype, icodetype, isensor, iwindow_offset, poolno_list (i,:))

         !== Handle the remaining tables

         if (trim(dbase_in) == 'CCMA') then
            !*AF check what else need to be done
            do j = 1, size(poolno_list(i,:))
               !*AF LLddr_init = .false.
               !*AF LLmake_timeslot = .false.
               if ( j /= 0) then ! because we may have eliminated some pools
                  CALL UPDATE_DDR_ODB(log_io, dbase_in, dbase_in,         &
                       & KANDAT, KANTIM, poolno_list(i,j), imxupd_db, &
                       & .FALSE., .FALSE.,.false.)
                  !*AF                         & KANDAT, KANTIM, -1, imxupd_db, &
                  !*AF                         & KANDAT, KANTIM, poolno_list(i,j), imxupd_db, &
               end if
            end do
         end if
         !*AF  CALL gather4poolmask(L_swapout)
      end do

!== Gather information for poolmask-table & save outgoing DB
! ... do be done?
!*AF if (trim(dbase_in) == 'CCMA') then
!*AF needs to be done if we want to use poolmask with CCMAs.
  CALL gather4poolmask(L_swapout)
!*AF end if

!== Close source (in) database

  deallocate(poolno_list)
  deallocate(iobstype)
  deallocate(icodetype)
  deallocate(isensor)
  deallocate(iwindow_offset)
end if
!*AFCALL CLOSEDB(.true.) ! Do not attempt to save anything
!*AFif (.not. opened_here) then
!*AF  info(1) = 0
!*AF  CALL OPENDB(dbase_in, 'OLD', info, 2)
!*AFend if
if (opened_here) then
  CALL CLOSEDB(.TRUE.) ! save ODB here if was opened here
endif

endif
if (MYPROC == 1) write(0,*) 'Leaving DISTRIBUTE_ODB for '//trim(dbase_in)
!*AFCALL MPL_BARRIER(CDSTRING='DISTRIBUTE_ODB')
IF (LHOOK) CALL DR_HOOK('DISTRIBUTE_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE DISTRIBUTE_ODB
