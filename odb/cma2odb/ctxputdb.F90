SUBROUTINE ctxputdb(khandle, kctxid, kretcode)

#include "tsmbkind.h"

USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
  JPCASE_ROBHDR,  JPCASE_MOBHDR,  JPCASE_ROBODY, &
  JPCASE_MOBODY,  JPCASE_SATHDR,  JPCASE_SATBODY, &
  JPCASE_SATPRED, JPCASE_SATSLEV, JPCASE_SATMLEV, &
  JPCASE_ROBSU,   JPCASE_MOBSU,   JPCASE_ROBDDR, &
  JP_TSTAMP_ADDVIEW, JP_TSTAMP_SELECT, JP_TSTAMP_GET, JP_TSTAMP_PUT, &
  allocated_SATPRED, allocated_SATSLEV

implicit none

INTEGER_M, intent(in)  :: khandle, kctxid
INTEGER_M, intent(out) :: kretcode

INTEGER_M j, jloop, jref, ireplicate_PE, ich, iret, imaster
INTEGER_M inumview, imaxview, irows, icols, icase, ipoolno, ighost

kretcode = 0

if (.not.allocated(ctx)) then
  CALL abortdb('CTXPUTDB', 'Unable to put, when contexts not allocated',kctxid)
  kretcode = -1
  goto 9999
endif

!
!== Check context id
!

if (kctxid < 1 .or. kctxid > nmaxctx) then
  CALL abortdb('CTXPUTDB', 'Context id out of range', kctxid)
  kretcode = -2
  goto 9999
endif

!
!== Get no. of views and check whether retrieval has NOT been activated
!

if (.not.ctx(kctxid)%activated) then
  CALL abortdb('CTXPUTDB', 'Context not activated', kctxid)
  kretcode = -3
  goto 9999
endif

!
!== Search the largest view, where the processed is still .TRUE.
!

imaxview = ctx(kctxid)%numview
inumview = 0

do j=imaxview,1,-1
  if (ctx(kctxid)%view(j)%processed) then
    inumview = j
    exit
  endif
enddo

!
!== Remember the pool number and master view
!

ipoolno = ctx(kctxid)%poolno
imaster = ctx(kctxid)%master
imaster = max(1,min(imaster,inumview))

!
!== Handle shared indices (now for MOBHDR/MOBODY copying only)
!

do j=1,inumview
  if (.not.ctx(kctxid)%view(j)%processed) cycle
  jref = ctx(kctxid)%view(j)%shared_index
  if (jref >= 1 .and. jref <= inumview) then
    if (.not.ctx(kctxid)%view(jref)%processed) cycle        ! Skip this
    icase = ctx(kctxid)%view(j)%ncase
    irows = ctx(kctxid)%view(jref)%nrows ! From reference view (i.e.ROBHDR/ROBODY)
    icols = ctx(kctxid)%view(j)%ncols    ! Determined via intcoldb()-routine in CTXGETDB
    ighost = ctx(kctxid)%view(j)%nghost  ! Has no use here, though
    select case (icase)
      case (JPCASE_MOBHDR)
        if (allocated(MOBHDR)) then
          if (allocated(ROBHDR)) then
            do jloop=1,icols
              if (ctx(kctxid)%view(jref)%colput(jloop)) then ! Taken from ref. view
                ROBHDR(1:irows, jloop) = MOBHDR(1:irows, jloop)
              endif
            enddo
          endif
          deallocate(MOBHDR)
        endif
      case (JPCASE_MOBODY)
        if (allocated(MOBODY)) then
          if (allocated(ROBODY)) then
            do jloop=1,icols
              if (ctx(kctxid)%view(jref)%colput(jloop)) then ! Taken from ref. view
                ROBODY(1:irows, jloop) = MOBODY(1:irows, jloop)
              endif
            enddo
          endif
          deallocate(MOBODY)
        endif
      case default ! A "nutcase"
        CALL abortdb('CTXPUTDB', 'Invalid case for shared indices', icase)
        goto 9999
    end select
    ctx(kctxid)%view(j)%processed = .FALSE.
  endif ! if (jref >= 1 .and. jref <= inumview)
enddo

!
!== do PUT & deallocate ==
!

do j=1,inumview
  if (ctx(kctxid)%view(j)%processed) then
    icase = ctx(kctxid)%view(j)%ncase
    irows = ctx(kctxid)%view(j)%nra
    icols = ctx(kctxid)%view(j)%ncols
    ighost = ctx(kctxid)%view(j)%nghost
    select case (icase)
      case (JPCASE_ROBHDR)
        if (allocated(ROBHDR)) then
          CALL rput(ROBHDR, NROWS_ROBHDR, NCOLS_ROBHDR)
          deallocate(ROBHDR)
        endif
      case (JPCASE_MOBHDR)
        if (allocated(MOBHDR)) then
          CALL iput(MOBHDR, NROWS_MOBHDR, NCOLS_MOBHDR)
          deallocate(MOBHDR)
        endif
      case (JPCASE_ROBODY)
        if (allocated(ROBODY)) then
          CALL rput(ROBODY, NROWS_ROBODY, NCOLS_ROBODY)
          deallocate(ROBODY)
        endif
      case (JPCASE_MOBODY)
        if (allocated(MOBODY)) then
          CALL iput(MOBODY, NROWS_MOBODY, NCOLS_MOBODY)
          deallocate(MOBODY)
        endif
      case (JPCASE_SATHDR)
        if (allocated(SATHDR)) then
          CALL rput(SATHDR, NROWS_SATHDR, NCOLS_SATHDR)
          deallocate(SATHDR)
        endif
      case (JPCASE_SATBODY)
        if (allocated(SATBODY)) then
          CALL rput(SATBODY, NROWS_SATBODY, NCOLS_SATBODY)
          deallocate(SATBODY)
        endif
      case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
        if (allocated_SATPRED .and. associated(SATPRED)) then
          CALL rput(SATPRED, NROWS_SATPRED, NCOLS_SATPRED)
          deallocate(SATPRED)
          nullify(SATPRED)
        else if (associated(SATPRED)) then
          nullify(SATPRED)
          NROWS_SATPRED = 0
          NCOLS_SATPRED = 0
        endif
        allocated_SATPRED = .FALSE.
      case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
        if (allocated_SATSLEV .and. associated(SATSLEV)) then
          CALL rput(SATSLEV, NROWS_SATSLEV, NCOLS_SATSLEV)
          deallocate(SATSLEV)
          nullify(SATSLEV)
        else if (associated(SATSLEV)) then
          nullify(SATSLEV)
          NROWS_SATSLEV = 0
          NCOLS_SATSLEV = 0
        endif
        allocated_SATSLEV = .FALSE.
      case (JPCASE_SATMLEV)
        if (allocated(SATMLEV)) then
          CALL rput(SATMLEV, NROWS_SATMLEV, NCOLS_SATMLEV)
          deallocate(SATMLEV)
        endif
      case (JPCASE_ROBDDR)
        if (allocated(ROBDDR)) then
          CALL rput(ROBDDR, NROWS_ROBDDR, NCOLS_ROBDDR)
          deallocate(ROBDDR)
        endif
      case (JPCASE_ROBSU)
        if (allocated(ROBSU)) then
          CALL rput(ROBSU, NROWS_ROBSU, NCOLS_ROBSU)
          deallocate(ROBSU)
        endif
      case (JPCASE_MOBSU)
        if (allocated(MOBSU)) then
          CALL iput(MOBSU, NROWS_MOBSU, NCOLS_MOBSU)
          deallocate(MOBSU)
        endif
      case default ! A "nutcase"
        CALL abortdb('CTXPUTDB', 'Invalid case to execute', icase)
        goto 9999
    end select
    CALL kancel()
!-- Fill return code
    if (j == imaster) then
      kretcode = ctx(kctxid)%view(j)%nrows
    endif
  endif  ! if (ctx(kctxid)%view(j)%processed) 
enddo

!
!== Release some memory by swapping out data (where applicable)
!

do j=1,inumview
  if (ctx(kctxid)%view(j)%processed .and. &
      ctx(kctxid)%view(j)%swapout) then
    CALL swappaa_ulos()
  endif
enddo

!
!== Deallocate MLNKH2B & MLNKH2SAT, if allocated
!

if (allocated(MLNKH2B))   deallocate(MLNKH2B)
if (allocated(MLNKH2SAT)) deallocate(MLNKH2SAT)

!
!== Nullify SAT-arrays
!

if (associated(SATPRED))  nullify(SATPRED)
if (associated(SATSLEV))  nullify(SATSLEV)

!
!== Unmap variables i.e. reset MDBxxx to UNDEFDB
!

CALL unmapdb()

!
!== Reset "processed" flags
!

ctx(kctxid)%view(1:imaxview)%processed = .FALSE.

!
!== Common exit path
!

9999 continue

CONTAINS

SUBROUTINE rput(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_put
implicit none
REAL_B, intent(inout)     :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
if (.not.ctx(kctxid)%view(j)%cancel .and. &
     ANY(ctx(kctxid)%view(j)%colput)) then
  iret = ODB_put(khandle, &
                 ctx(kctxid)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 ctx(kctxid)%view(j)%nrows, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid)%view(j)%colput)
  ctx(kctxid)%view(j)%put_count = ctx(kctxid)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE rput

SUBROUTINE iput(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_put
implicit none
INTEGER_M, intent(inout)  :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
if (.not.ctx(kctxid)%view(j)%cancel .and. &
     ANY(ctx(kctxid)%view(j)%colput)) then
  iret = ODB_put(khandle, &
                 ctx(kctxid)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 ctx(kctxid)%view(j)%nrows, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid)%view(j)%colput)
  ctx(kctxid)%view(j)%put_count = ctx(kctxid)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE iput

SUBROUTINE update_timestamp(k)
implicit none
INTEGER_M, intent(in) :: k
CALL date_and_time(ctx(kctxid)%view(j)%cdate(k),ctx(kctxid)%view(j)%ctime(k))
END SUBROUTINE update_timestamp

SUBROUTINE kancel()
USE odb, only : ODB_cancel
implicit none
if (.not.ctx(kctxid)%view(j)%cancel) then
  iret = ODB_cancel(khandle, &
                    ctx(kctxid)%view(j)%name, &
                    poolno=ipoolno)
endif
END SUBROUTINE kancel

SUBROUTINE swappaa_ulos()
USE odb, only : ODB_swapout
implicit none
iret = ODB_swapout(khandle, &
                   ctx(kctxid)%view(j)%name, &
                   poolno=ipoolno, &
                   save=.FALSE.) ! No-save is the default anyway
END SUBROUTINE swappaa_ulos

END SUBROUTINE ctxputdb
