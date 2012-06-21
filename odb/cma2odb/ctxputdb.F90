#ifdef RS6K
@PROCESS NOEXTCHK
#endif
SUBROUTINE ctxputdb(khandle, kctxid, kretcode)

#include "tsmbkind.h"

USE yomdb
USE context
USE yomvar, only : NUPTRA
USE yomlun, only : NULOUT, NULERR
USE odb_module

implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE

INTEGER_M, intent(in)  :: khandle, kctxid
INTEGER_M, intent(out) :: kretcode

INTEGER_M j, jloop, jref, ireplicate_PE, ich, iret, imaster
INTEGER_M inumview, imaxview, irows, icols, icase, ipoolno, ighost
INTEGER_M jpool, numpools, iproc

logical, save :: first_time = .TRUE.
logical, save :: really_put = .TRUE. ! for debugging : ODB_put can be turned off
logical, save :: LLP = .false.
integer, save :: IU = 6
character(len=10) env
logical LLtranslator
#ifndef SGI
INTEGER_B, external :: loc_addr
#endif
integer, parameter :: IU_dump = 6
logical, save :: LLdump = .FALSE.

#include "openmp_obs.h"

 9    FORMAT(1X,'DEALLOCATING ARRAY   ',A10,' addr=0x',z16.16,' ',8I10)
 10   FORMAT(1X,'DEALLOCATING POINTER ',A10,' addr=0x',z16.16,' ',8I10)

kretcode = 0

!== First time stuff

if (first_time) then
  CALL cODB_getenv('ODB_PUT', env)
  really_put = (env == ' ' .or. env /= '0')
  if (.not.really_put) then
    if (ODBMP_myproc == 1) then
      write(0,*)'***Warning in ctxputdb(): ODB_put() will NOT be performed ; be aware of consequences !!!'
    endif
  endif
  LLtranslator = (NUPTRA == -9999) 
  CALL cODB_getenv('ODB_CTX_ALLOC_PRINT', env)
  if (env /= ' ') then
    if (env == '0') IU = 0
    if (env == '6') IU = 6
    if (env == '20') IU = 20
    if (.not.LLtranslator .and. (env == 'NULOUT' .or. env == 'nulout')) IU = NULOUT
    if (.not.LLtranslator .and. (env == 'NULERR' .or. env == 'nulerr')) IU = NULERR
    LLP = .true.
  else
    LLP = .false.
  endif
  CALL cODB_getenv('ODB_ARRAY_DUMP', env)
  if (env /= ' ') then
    read(env,*) iproc
    if (iproc == ODBMP_myproc .or. iproc == -1) LLdump = .TRUE.
    if (LLdump) then
       CALL cODB_getenv('ODB_ARRAY_MAX_DUMP_COUNT', env)
       if (env /= ' ') read(env,*) max_dump_count
       write(0,*) &
       '***Warning in ctxputdb(): Massive ODB_ARRAY_DUMPs will be produced from PE#',&
       ODBMP_myproc,' : max_dump_count=',max_dump_count 
    endif
  endif
  first_time = .FALSE.
endif

if (.not.allocated(ctx)) then
  CALL abortdb('CTXPUTDB', 'Unable to put, when contexts not allocated',kctxid)
endif


!
!== Check context id
!

if (kctxid < 1 .or. kctxid > nmaxctx) then
  CALL abortdb('CTXPUTDB', 'Context id out of range', kctxid)
endif

if (LLP) write(IU,*) 'CTXPUTDB: retrieval="'//trim(ctx(kctxid,it)%retrieval)//'"'
if (LLP) call flush(IU)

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
    if (.not.associated(ctx(kctxid,it)%view(jref)%colput)) cycle
    icase = ctx(kctxid,it)%view(j)%ncase
    irows = ctx(kctxid,it)%view(jref)%nrows ! From reference view (i.e.ROBHDR/ROBODY)
    icols = ctx(kctxid,it)%view(j)%ncols    ! Determined via intcoldb()-routine in CTXGETDB
    ighost = ctx(kctxid,it)%view(j)%nghost  ! Has no use here, though
    select case (icase)
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'MOBHDR    ',loc_addr(MOBHDR),SIZE(MOBHDR),SHAPE(MOBHDR)
          if (LLP) call flush(IU)
#endif
          if (associated(ROBHDR)) then
#ifndef SGI
            if (LLdump) CALL odb_iarray_dump(khandle, 'MOBHDR ==> ROBHDR', '#iput#'//ctx(kctxid,it)%view(jref)%name, &
                                             ctx(kctxid,it)%view(jref)%colnames, ctx(kctxid,it)%view(jref)%colput, &
                                             ctx(kctxid,it)%view(jref)%mdbnames, &
                                             NCOLS_MOBHDR, IU_dump, &
                                             MOBHDR, size(MOBHDR, dim=1), &
                                             NROWS_MOBHDR, NCOLS_MOBHDR, 1)
#endif
            do jloop=1,NCOLS_MOBHDR
              if (ctx(kctxid,it)%view(jref)%colput(jloop)) then ! Taken from the ref. view
                ROBHDR(1:NROWS_MOBHDR, jloop) = MOBHDR(1:NROWS_MOBHDR, jloop)
              endif
            enddo
          endif
          deallocate(MOBHDR)
          nullify(MOBHDR)
          NROWS_MOBHDR = 0
          NCOLS_MOBHDR = 0
        endif
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'MOBODY    ',loc_addr(MOBODY),SIZE(MOBODY),SHAPE(MOBODY)
          if (LLP) call flush(IU)
#endif
          if (associated(ROBODY)) then
#ifndef SGI
            if (LLdump) CALL odb_iarray_dump(khandle, 'MOBODY ==> ROBODY', '#iput#'//ctx(kctxid,it)%view(jref)%name, &
                                             ctx(kctxid,it)%view(jref)%colnames, ctx(kctxid,it)%view(jref)%colput, &
                                             ctx(kctxid,it)%view(jref)%mdbnames, &
                                             NCOLS_MOBODY, IU_dump, &
                                             MOBODY, size(MOBODY, dim=1), &
                                             NROWS_MOBODY, NCOLS_MOBODY, 1)
#endif
            do jloop=1,NCOLS_MOBODY
              if (ctx(kctxid,it)%view(jref)%colput(jloop)) then ! Taken from the ref. view
                ROBODY(1:NROWS_MOBODY, jloop) = MOBODY(1:NROWS_MOBODY, jloop)
              endif
            enddo
          endif
          deallocate(MOBODY)
          nullify(MOBODY)
          NROWS_MOBODY = 0
          NCOLS_MOBODY = 0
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
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'ROBHDR    ',loc_addr(ROBHDR),SIZE(ROBHDR),SHAPE(ROBHDR)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() ROBHDR', ROBHDR, NROWS_ROBHDR, NCOLS_ROBHDR)
          deallocate(ROBHDR)
          nullify(ROBHDR)
        endif
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'MOBHDR    ',loc_addr(MOBHDR),SIZE(MOBHDR),SHAPE(MOBHDR)
          if (LLP) call flush(IU)
#endif
          CALL iput('iput() MOBHDR', MOBHDR, NROWS_MOBHDR, NCOLS_MOBHDR)
          deallocate(MOBHDR)
          nullify(MOBHDR)
        endif
      case (JPCASE_ROBODY)
        if (associated(ROBODY)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'ROBODY    ',loc_addr(ROBODY),SIZE(ROBODY),SHAPE(ROBODY)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() ROBODY', ROBODY, NROWS_ROBODY, NCOLS_ROBODY)
          deallocate(ROBODY)
          nullify(ROBODY)
        endif
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'MOBODY    ',loc_addr(MOBODY),SIZE(MOBODY),SHAPE(MOBODY)
          if (LLP) call flush(IU)
#endif
          CALL iput('iput() MOBODY', MOBODY, NROWS_MOBODY, NCOLS_MOBODY)
          deallocate(MOBODY)
          nullify(MOBODY)
        endif
      case (JPCASE_SATHDR)
        if (associated(SATHDR)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'SATHDR    ',loc_addr(SATHDR),SIZE(SATHDR),SHAPE(SATHDR)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() SATHDR', SATHDR, NROWS_SATHDR, NCOLS_SATHDR)
          deallocate(SATHDR)
          nullify(SATHDR)
        endif
      case (JPCASE_SATBODY)
        if (associated(SATBODY)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'SATBODY   ',loc_addr(SATBODY),SIZE(SATBODY),SHAPE(SATBODY)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() SATBODY', SATBODY, NROWS_SATBODY, NCOLS_SATBODY)
          deallocate(SATBODY)
          nullify(SATBODY)
        endif
      case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
        if (ALLOCATED_SATPRED .and. associated(SATPRED)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'SATPRED   ',loc_addr(SATPRED),SIZE(SATPRED),SHAPE(SATPRED)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() SATPRED', SATPRED, NROWS_SATPRED, NCOLS_SATPRED)
          deallocate(SATPRED)
          nullify(SATPRED)
        else if (associated(SATPRED)) then
#ifndef SGI
          IF(LLP)WRITE(IU,10) 'SATPRED   ',loc_addr(SATPRED),SIZE(SATPRED),SHAPE(SATPRED)
          if (LLP) call flush(IU)
#endif
          nullify(SATPRED)
          NROWS_SATPRED = 0
          NCOLS_SATPRED = 0
        endif
        ALLOCATED_SATPRED = .FALSE.
      case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
        if (ALLOCATED_SATSLEV .and. associated(SATSLEV)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'SATSLEV   ',loc_addr(SATSLEV),SIZE(SATSLEV),SHAPE(SATSLEV)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() SATSLEV', SATSLEV, NROWS_SATSLEV, NCOLS_SATSLEV)
          deallocate(SATSLEV)
          nullify(SATSLEV)
        else if (associated(SATSLEV)) then
#ifndef SGI
          IF(LLP)WRITE(IU,10) 'SATSLEV   ',loc_addr(SATSLEV),SIZE(SATSLEV),SHAPE(SATSLEV)
          if (LLP) call flush(IU)
#endif
          nullify(SATSLEV)
          NROWS_SATSLEV = 0
          NCOLS_SATSLEV = 0
        endif
        ALLOCATED_SATSLEV = .FALSE.
      case (JPCASE_SATMLEV)
        if (associated(SATMLEV)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'SATMLEV   ',loc_addr(SATMLEV),SIZE(SATMLEV),SHAPE(SATMLEV)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() SATMLEV', SATMLEV, NROWS_SATMLEV, NCOLS_SATMLEV)
          deallocate(SATMLEV)
          nullify(SATMLEV)
        endif
      case (JPCASE_ROBDDR)
        if (associated(ROBDDR)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'ROBDDR    ',loc_addr(ROBDDR),SIZE(ROBDDR),SHAPE(ROBDDR)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() ROBDDR', ROBDDR, NROWS_ROBDDR, NCOLS_ROBDDR)
          deallocate(ROBDDR)
          nullify(ROBDDR)
        endif
      case (JPCASE_ROBSU)
        if (associated(ROBSU)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'ROBSU     ',loc_addr(ROBSU),SIZE(ROBSU),SHAPE(ROBSU)
          if (LLP) call flush(IU)
#endif
          CALL dput('dput() ROBSU', ROBSU, NROWS_ROBSU, NCOLS_ROBSU)
          deallocate(ROBSU)
          nullify(ROBSU)
        endif
      case (JPCASE_MOBSU)
        if (associated(MOBSU)) then
#ifndef SGI
          IF(LLP)WRITE(IU,9) 'MOBSU     ',loc_addr(MOBSU),SIZE(MOBSU),SHAPE(MOBSU)
          if (LLP) call flush(IU)
#endif
          CALL iput('iput() MOBSU', MOBSU, NROWS_MOBSU, NCOLS_MOBSU)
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
#ifndef SGI
  IF(LLP)WRITE(IU,9) 'MLNKH2B   ',loc_addr(MLNKH2B),SIZE(MLNKH2B),SHAPE(MLNKH2B)
  if (LLP) call flush(IU)
#endif
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
if (associated(MLNKH2SAT)) then
#ifndef SGI
  IF(LLP)WRITE(IU,9) 'MLNKH2SAT ',loc_addr(MLNKH2SAT),SIZE(MLNKH2SAT),SHAPE(MLNKH2SAT)
  if (LLP) call flush(IU)
#endif
  deallocate(MLNKH2SAT)
  nullify(MLNKH2SAT)
endif

!
!== Nullify SAT-arrays
!

if (associated(SATPRED))  then 
#ifndef SGI
  IF(LLP)WRITE(IU,10) 'SATPRED   ',loc_addr(SATPRED),SIZE(SATPRED),SHAPE(SATPRED)
  if (LLP) call flush(IU)
#endif
  nullify(SATPRED)
  NROWS_SATPRED = 0
  NCOLS_SATPRED = 0
  ALLOCATED_SATPRED = .FALSE.
endif

if (associated(SATSLEV))  then
#ifndef SGI
  IF(LLP)WRITE(IU,10) 'SATSLEV   ',loc_addr(SATSLEV),SIZE(SATSLEV),SHAPE(SATSLEV)
  if (LLP) call flush(IU)
#endif
  nullify(SATSLEV)
  NROWS_SATSLEV = 0
  NCOLS_SATSLEV = 0
  ALLOCATED_SATSLEV = .FALSE.
endif

!
!== Unmap variables i.e. reset MDBxxx to UNDEFDB_actual (from ODBSHARED-module)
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

if (LLP) call flush(IU)

CONTAINS

SUBROUTINE dput(dump_name, array, NROWS_array, NCOLS_array)
implicit none
character(len=*), intent(in) :: dump_name
REAL_B, intent(inout)     :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
INTEGER_M jcol, flag(0), count_inf, count_tiny, count_nan
logical LLabort
if (really_put .AND. ctx(kctxid,it)%view(j)%putdb) then
 if (ANY(ctx(kctxid,it)%view(j)%colput)) then
#ifndef SGI
  if (LLdump) CALL odb_darray_dump(khandle, dump_name, '(dput)'//ctx(kctxid,it)%view(j)%name, &
                                   ctx(kctxid,it)%view(j)%colnames, ctx(kctxid,it)%view(j)%colput, &
                                   ctx(kctxid,it)%view(j)%mdbnames, &
                                   NCOLS_array, IU_dump, &
                                   array, size(array, dim=1), &
                                   NROWS_array, NCOLS_array, lbound(array, dim=2))
#endif
  if (NROWS_array > 0) then
    LLabort = .FALSE.
    do jcol=1,NCOLS_array
      if (ctx(kctxid,it)%view(j)%colput(jcol)) then
        CALL odb_flpcheck(array(1,jcol), NROWS_array, flag, size(flag), &
                          count_inf, count_tiny, count_nan)
        if (count_inf > 0 .or. count_nan > 0 .or. count_tiny > 0) then
          write(0,*)'CTXPUTDB: Invalid real*8-number(s) detected in retr='//&
                    trim(ctx(kctxid,it)%retrieval)//&
                    ', view='//trim(ctx(kctxid,it)%view(j)%name)//&
                    ': jcol#, ipoolno, it, count_inf, count_tiny, count_nan=', &
                       jcol,  ipoolno, it, count_inf, count_tiny, count_nan
          write(0,*)'          DDL-variable name='//trim(ctx(kctxid,it)%view(j)%colnames(jcol))
          write(0,*)'          MDB-variable name='//trim(ctx(kctxid,it)%view(j)%mdbnames(jcol))
          LLabort = LLabort .or. (count_inf > 0 .or. count_nan > 0) ! don't fail for tiny (?)
        endif
      endif
    enddo
    if (LLabort) CALL abortdb('CTXPUTDB:dput()', 'Invalid floating point number(s) detected', -1)
  endif

  iret = ODB_put(khandle, &
                 ctx(kctxid,it)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 NROWS_array, &
                 ncols=NCOLS_array, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid,it)%view(j)%colput)
  ctx(kctxid,it)%view(j)%put_count = ctx(kctxid,it)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
 endif
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE dput

SUBROUTINE iput(dump_name, array, NROWS_array, NCOLS_array)
implicit none
character(len=*), intent(in) :: dump_name
INTEGER_M, intent(inout)  :: array(:,0:)
INTEGER_M, intent(inout)  :: NROWS_array, NCOLS_array
if (really_put .AND. ctx(kctxid,it)%view(j)%putdb) then
 if (ANY(ctx(kctxid,it)%view(j)%colput)) then
#ifndef SGI
  if (LLdump) CALL odb_iarray_dump(khandle, dump_name, '(iput)'//ctx(kctxid,it)%view(j)%name, &
                                   ctx(kctxid,it)%view(j)%colnames, ctx(kctxid,it)%view(j)%colput, &
                                   ctx(kctxid,it)%view(j)%mdbnames, &
                                   NCOLS_array, IU_dump, &
                                   array, size(array, dim=1), &
                                   NROWS_array, NCOLS_array, lbound(array, dim=2))
#endif
  iret = ODB_put(khandle, &
                 ctx(kctxid,it)%view(j)%name, &
                 array(:,0:NCOLS_array), &
                 NROWS_array, &
                 ncols=NCOLS_array, &
                 poolno=ipoolno, &
                 colput=ctx(kctxid,it)%view(j)%colput)
  ctx(kctxid,it)%view(j)%put_count = ctx(kctxid,it)%view(j)%put_count + 1
  CALL update_timestamp(JP_TSTAMP_PUT)
 endif
endif
NROWS_array = 0
NCOLS_array = 0
END SUBROUTINE iput

SUBROUTINE update_timestamp(k)
implicit none
INTEGER_M, intent(in) :: k
CALL date_and_time(ctx(kctxid,it)%view(j)%cdate(k),ctx(kctxid,it)%view(j)%ctime(k))
END SUBROUTINE update_timestamp

SUBROUTINE kancel()
implicit none
!if (ctx(kctxid,it)%view(j)%putdb) then
  iret = ODB_cancel(khandle, &
                    ctx(kctxid,it)%view(j)%name, &
                    poolno=ipoolno)
!endif
END SUBROUTINE kancel

SUBROUTINE swappaa_ulos()
implicit none
iret = ODB_swapout(khandle, &
                   ctx(kctxid,it)%view(j)%name, &
                   poolno=ipoolno, &
                   save=ctx(kctxid,it)%view(j)%swapout_save)
END SUBROUTINE swappaa_ulos

END SUBROUTINE ctxputdb
