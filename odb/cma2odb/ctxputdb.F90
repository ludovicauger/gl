SUBROUTINE ctxputdb(khandle, kctxid, kretcode)

#include "tsmbkind.h"

USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
  JPCASE_ROBHDR,  JPCASE_MOBHDR,  JPCASE_ROBODY, &
  JPCASE_MOBODY,  JPCASE_SATHDR,  JPCASE_SATBODY, &
  JPCASE_SATPRED, JPCASE_SATSLEV, JPCASE_SATMLEV, &
  JPCASE_ROBSU,   JPCASE_MOBSU,   JPCASE_ROBDDR, &
  JP_TSTAMP_ADDVIEW, JP_TSTAMP_SELECT, JP_TSTAMP_GET, JP_TSTAMP_PUT
USE odb,   only : ODB_putindices
USE odbmp, only : ODBMP_myproc
implicit none

INTEGER_M, intent(in)  :: khandle, kctxid
INTEGER_M, intent(out) :: kretcode

INTEGER_M j, jloop, jref, ireplicate_PE, ich, iret, imaster
INTEGER_M inumview, imaxview, irows, icols, icase, ipoolno, ighost
INTEGER_M jpool, numpools

#include "openmp_obs.h"

kretcode = 0

if (.not.allocated(ctx)) then
  CALL abortdb('CTXPUTDB', 'Unable to put, when contexts not allocated',kctxid)
endif

!
!== Check context id
!

if (kctxid < 1 .or. kctxid > nmaxctx) then
  CALL abortdb('CTXPUTDB', 'Context id out of range', kctxid)
endif

!
!== Get no. of views and check whether retrieval has NOT been activated
!

if (.not.ctx(kctxid,it)%activated) then
  CALL abortdb('CTXPUTDB', 'Context not activated', kctxid)
endif

!
!== Search the largest view, where the processed is still .TRUE.
!

imaxview = ctx(kctxid,it)%numview
inumview = 0

do j=imaxview,1,-1
  if (ctx(kctxid,it)%view(j)%processed) then
    inumview = j
    exit
  endif
enddo

!
!== Remember the pool number and master view
!

ipoolno = ctx(kctxid,it)%poolno
imaster = ctx(kctxid,it)%master
imaster = max(1,min(imaster,inumview))

!
!== Handle shared indices (now for MOBHDR/MOBODY copying only)
!

do j=1,inumview
  if (.not.ctx(kctxid,it)%view(j)%processed) cycle
  jref = ctx(kctxid,it)%view(j)%shared_index
  if (jref >= 1 .and. jref <= inumview) then
    if (.not.ctx(kctxid,it)%view(jref)%processed) cycle        ! Skip this
    icase = ctx(kctxid,it)%view(j)%ncase
    irows = ctx(kctxid,it)%view(jref)%nrows ! From reference view (i.e.ROBHDR/ROBODY)
    icols = ctx(kctxid,it)%view(j)%ncols    ! Determined via intcoldb()-routine in CTXGETDB
    ighost = ctx(kctxid,it)%view(j)%nghost  ! Has no use here, though
    select case (icase)
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
          if (associated(ROBHDR)) then
            do jloop=1,icols
              if (ctx(kctxid,it)%view(jref)%colput(jloop)) then ! Taken from ref. view
                ROBHDR(1:irows, jloop) = MOBHDR(1:irows, jloop)
              endif
            enddo
          endif
          deallocate(MOBHDR)
          nullify(MOBHDR)
        endif
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
          if (associated(ROBODY)) then
            do jloop=1,icols
              if (ctx(kctxid,it)%view(jref)%colput(jloop)) then ! Taken from ref. view
                ROBODY(1:irows, jloop) = MOBODY(1:irows, jloop)
              endif
            enddo
          endif
          deallocate(MOBODY)
          nullify(MOBODY)
        endif
      case default ! A "nutcase"
        CALL abortdb('CTXPUTDB', 'Invalid case for shared indices', icase)
        goto 9999
    end select
    ctx(kctxid,it)%view(j)%processed = .FALSE.
  endif ! if (jref >= 1 .and. jref <= inumview)
enddo

!
!== Re-store indices if inside multi-threaded parallel region (OPENMP)
!

do j=1,inumview
  if (.not.ctx(kctxid,it)%view(j)%processed) cycle
  numpools = ctx(kctxid,it)%view(j)%saveidx%npools
!  write(0,*)ODBMP_myproc,': ctxputdb: j,kctxid,it,numpools,view=',&
!      j,kctxid,it,numpools,&
!      ctx(kctxid,it)%view(j)%name
  if (numpools > 0) then
  !-- *** Now using a very dangerous routine: ODB_putindices() !!!
    do jpool=1,numpools
      CALL ODB_putindices(khandle, &
           ctx(kctxid,it)%view(j)%name, '*', &
           ctx(kctxid,it)%view(j)%saveidx%nrows(jpool), &
           ctx(kctxid,it)%view(j)%saveidx%ncols(jpool), &
           ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool), &
           ctx(kctxid,it)%view(j)%saveidx%mypoolids(jpool), &
           ctx(kctxid,it)%view(j)%saveidx%indices)
    enddo
    if (associated(ctx(kctxid,it)%view(j)%saveidx%mypoolids)) then
       deallocate(ctx(kctxid,it)%view(j)%saveidx%mypoolids)
       nullify(ctx(kctxid,it)%view(j)%saveidx%mypoolids)
    endif
    if (associated(ctx(kctxid,it)%view(j)%saveidx%nrows)) then
       deallocate(ctx(kctxid,it)%view(j)%saveidx%nrows)
       nullify(ctx(kctxid,it)%view(j)%saveidx%nrows)
    endif
    if (associated(ctx(kctxid,it)%view(j)%saveidx%ncols)) then
       deallocate(ctx(kctxid,it)%view(j)%saveidx%ncols)
       nullify(ctx(kctxid,it)%view(j)%saveidx%ncols)
    endif
    if (associated(ctx(kctxid,it)%view(j)%saveidx%nstart_pos)) then
       deallocate(ctx(kctxid,it)%view(j)%saveidx%nstart_pos)
       nullify(ctx(kctxid,it)%view(j)%saveidx%nstart_pos)
    endif
    if (associated(ctx(kctxid,it)%view(j)%saveidx%indices)) then
       deallocate(ctx(kctxid,it)%view(j)%saveidx%indices)
       nullify(ctx(kctxid,it)%view(j)%saveidx%indices)
    endif
    ctx(kctxid,it)%view(j)%saveidx%npools = 0
  endif ! if (numpools > 0) then ...
enddo

!
!== do PUT & deallocate ==
!

do j=1,inumview
  if (ctx(kctxid,it)%view(j)%processed) then
    icase = ctx(kctxid,it)%view(j)%ncase
    irows = ctx(kctxid,it)%view(j)%nra
    icols = ctx(kctxid,it)%view(j)%ncols
    ighost = ctx(kctxid,it)%view(j)%nghost
    select case (icase)
      case (JPCASE_ROBHDR)
        if (associated(ROBHDR)) then
          CALL dput(ROBHDR, NROWS_ROBHDR, NCOLS_ROBHDR)
          deallocate(ROBHDR)
          nullify(ROBHDR)
        endif
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
          CALL iput(MOBHDR, NROWS_MOBHDR, NCOLS_MOBHDR)
          deallocate(MOBHDR)
          nullify(MOBHDR)
        endif
      case (JPCASE_ROBODY)
        if (associated(ROBODY)) then
          CALL dput(ROBODY, NROWS_ROBODY, NCOLS_ROBODY)
          deallocate(ROBODY)
          nullify(ROBODY)
        endif
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
          CALL iput(MOBODY, NROWS_MOBODY, NCOLS_MOBODY)
          deallocate(MOBODY)
          nullify(MOBODY)
        endif
      case (JPCASE_SATHDR)
        if (associated(SATHDR)) then
          CALL dput(SATHDR, NROWS_SATHDR, NCOLS_SATHDR)
          deallocate(SATHDR)
          nullify(SATHDR)
        endif
      case (JPCASE_SATBODY)
        if (associated(SATBODY)) then
          CALL dput(SATBODY, NROWS_SATBODY, NCOLS_SATBODY)
          deallocate(SATBODY)
          nullify(SATBODY)
        endif
      case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
        if (ALLOCATED_SATPRED .and. associated(SATPRED)) then
          CALL dput(SATPRED, NROWS_SATPRED, NCOLS_SATPRED)
          deallocate(SATPRED)
          nullify(SATPRED)
        else if (associated(SATPRED)) then
          nullify(SATPRED)
          NROWS_SATPRED = 0
          NCOLS_SATPRED = 0
        endif
        ALLOCATED_SATPRED = .FALSE.
      case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
        if (ALLOCATED_SATSLEV .and. associated(SATSLEV)) then
          CALL dput(SATSLEV, NROWS_SATSLEV, NCOLS_SATSLEV)
          deallocate(SATSLEV)
          nullify(SATSLEV)
        else if (associated(SATSLEV)) then
          nullify(SATSLEV)
          NROWS_SATSLEV = 0
          NCOLS_SATSLEV = 0
        endif
        ALLOCATED_SATSLEV = .FALSE.
      case (JPCASE_SATMLEV)
        if (associated(SATMLEV)) then
          CALL dput(SATMLEV, NROWS_SATMLEV, NCOLS_SATMLEV)
          deallocate(SATMLEV)
          nullify(SATMLEV)
        endif
      case (JPCASE_ROBDDR)
        if (associated(ROBDDR)) then
          CALL dput(ROBDDR, NROWS_ROBDDR, NCOLS_ROBDDR)
          deallocate(ROBDDR)
          nullify(ROBDDR)
        endif
      case (JPCASE_ROBSU)
        if (associated(ROBSU)) then
          CALL dput(ROBSU, NROWS_ROBSU, NCOLS_ROBSU)
          deallocate(ROBSU)
          nullify(ROBSU)
        endif
      case (JPCASE_MOBSU)
        if (associated(MOBSU)) then
          CALL iput(MOBSU, NROWS_MOBSU, NCOLS_MOBSU)
          deallocate(MOBSU)
          nullify(MOBSU)
        endif
      case default ! A "nutcase"
        CALL abortdb('CTXPUTDB', 'Invalid case to execute', icase)
        goto 9999
    end select
    CALL kancel()
!-- Fill return code
    if (j == imaster) then
      kretcode = ctx(kctxid,it)%view(j)%nrows
    endif
  endif  ! if (ctx(kctxid,it)%view(j)%processed) 
enddo

!
!== Release some memory by swapping out data (where applicable)
!

do j=1,inumview
  if (ctx(kctxid,it)%view(j)%processed .and. &
      ctx(kctxid,it)%view(j)%swapout) then
    CALL swappaa_ulos()
  endif
enddo

!
!== Deallocate MLNKH2B & MLNKH2SAT, if allocated
!

if (associated(MLNKH2B))   then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
if (associated(MLNKH2SAT)) then
  deallocate(MLNKH2SAT)
  nullify(MLNKH2SAT)
endif

!
!== Nullify SAT-arrays
!

if (associated(SATPRED))  nullify(SATPRED)
if (associated(SATSLEV))  nullify(SATSLEV)

!
!== Unmap variables i.e. reset MDBxxx to UNDEFDB
!

CALL unmapdb(it)

!
!== Reset "processed" flags
!

ctx(kctxid,it)%view(1:imaxview)%processed = .FALSE.

!
!== Common exit path
!

9999 continue

CONTAINS

SUBROUTINE dput(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_put
implicit none
REAL_B, intent(inout)     :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
if (.not.ctx(kctxid,it)%view(j)%cancel .and. &
     ANY(ctx(kctxid,it)%view(j)%colput)) then
  iret = ODB_put(khandle, &
                 ctx(kctxid,it)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 ctx(kctxid,it)%view(j)%nrows, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid,it)%view(j)%colput)
  ctx(kctxid,it)%view(j)%put_count = ctx(kctxid,it)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE dput

SUBROUTINE iput(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_put
implicit none
INTEGER_M, intent(inout)  :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
if (.not.ctx(kctxid,it)%view(j)%cancel .and. &
     ANY(ctx(kctxid,it)%view(j)%colput)) then
  iret = ODB_put(khandle, &
                 ctx(kctxid,it)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 ctx(kctxid,it)%view(j)%nrows, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid,it)%view(j)%colput)
  ctx(kctxid,it)%view(j)%put_count = ctx(kctxid,it)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE iput

SUBROUTINE update_timestamp(k)
implicit none
INTEGER_M, intent(in) :: k
INTEGER_M, external :: get_thread_id
CALL date_and_time(ctx(kctxid,it)%view(j)%cdate(k),ctx(kctxid,it)%view(j)%ctime(k))
END SUBROUTINE update_timestamp

SUBROUTINE kancel()
USE odb, only : ODB_cancel
implicit none
if (.not.ctx(kctxid,it)%view(j)%cancel) then
  iret = ODB_cancel(khandle, &
                    ctx(kctxid,it)%view(j)%name, &
                    poolno=ipoolno)
endif
END SUBROUTINE kancel

SUBROUTINE swappaa_ulos()
USE odb, only : ODB_swapout
implicit none
iret = ODB_swapout(khandle, &
                   ctx(kctxid,it)%view(j)%name, &
                   poolno=ipoolno, &
                   save=.FALSE.) ! No-save is the default anyway
END SUBROUTINE swappaa_ulos

END SUBROUTINE ctxputdb
