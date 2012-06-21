!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE ctxgetdb(khandle, kctxid, &
                    LDexecv, kexecv, &
                    kset, ktslot, kpoolno, kobstype, kcodetype, &
                    khdr_min, khdr_max, kall, &
                    kretcode)

#include "tsmbkind.h"

USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
  JPCASE_ROBHDR,  JPCASE_MOBHDR,  JPCASE_ROBODY, &
  JPCASE_MOBODY,  JPCASE_SATHDR,  JPCASE_SATBODY, &
  JPCASE_SATPRED, JPCASE_SATSLEV, JPCASE_SATMLEV, &
  JPCASE_ROBSU,   JPCASE_MOBSU,   JPCASE_ROBDDR, &
  JP_TSTAMP_ADDVIEW, JP_TSTAMP_SELECT, JP_TSTAMP_GET, JP_TSTAMP_PUT
USE odb, only : ODB_select, ODB_getindices
USE odbshared, only : maxvarlen
USE odbutil, only : ODB_poolinfo

implicit none

INTEGER_M, intent(in)  :: kexecv
logical  , intent(in)  :: LDexecv(kexecv)
INTEGER_M, intent(in)  :: khandle, kctxid
INTEGER_M, intent(in)  :: kset, ktslot, kpoolno, kobstype, kcodetype
INTEGER_M, intent(in)  :: khdr_min, khdr_max, kall
INTEGER_M, intent(out) :: kretcode

INTEGER_M j, jloop, jref, imaxview, ireplicate_PE, ich, imaster, ighost
INTEGER_M inumview, irows, icols, icase, ira, iret, ipa, istart_col
INTEGER_M, parameter :: jpnumvar = 7
INTEGER_M, save :: inumvar = -1
character(len=maxvarlen), save :: CL_setvars(jpnumvar)
REAL_B :: zvalues(jpnumvar)
INTEGER_M :: idxvar(jpnumvar)
logical LLbad, LLempty
character(len=32) cldbname
INTEGER_M jpool, numpools, maxrows, maxcols

#include "openmp_obs.h"

kretcode = 0

if (.not.allocated(ctx)) then
  CALL abortdb('CTXGETDB','Context processing not initialized',NMAXCTX_ALLOC)
endif

!
!== Define all possible SET-variables
!

if (inumvar < 0) then
  inumvar = jpnumvar
!-- Do only once, since from now on inumvar will always be >= 0
  CL_setvars(1) = '$kset'
  CL_setvars(2) = '$tslot'
  CL_setvars(3) = '$obstype'
  CL_setvars(4) = '$codetype'
  CL_setvars(5) = '$hdr_min'
  CL_setvars(6) = '$hdr_max'
  CL_setvars(7) = '$all'
endif

!
!== Check context id
!

if (kctxid < 1 .or. kctxid > NMAXCTX) then
  CALL abortdb('CTXGETDB', 'Context id out of range', kctxid)
endif

!
!== Get max no. of views for this context (retrieval)
!   and CALL addviewdb() if not yet activated
!

imaxview = ctx(kctxid,it)%numview
if (imaxview <= 0) goto 9999

if (.not.ctx(kctxid,it)%activated) then
!-- Add view(s)
  if (NACTIVEDB >= 1 .and. NACTIVEDB <= JPMAXSIMDB) then
    cldbname = COPENDB(NACTIVEDB)
  else
    cldbname = '<unknown>'
  endif
  do j=1,imaxview
    if (ctx(kctxid,it)%view(j)%execute) then
      CALL addviewdb(cldbname, ctx(kctxid,it)%view(j)%name, .FALSE., iret)
      ctx(kctxid,it)%view(j)%handle = iret
      CALL update_timestamp(JP_TSTAMP_ADDVIEW)
      CALL kolnames()
    endif
  enddo
!-- Determine intcol's (if applicable)
  do j=1,imaxview
    if (ctx(kctxid,it)%view(j)%execute) cycle
    jref = ctx(kctxid,it)%view(j)%shared_index
    if (jref /= j .and. jref >= 1 .and. jref <= imaxview) then
      CALL intcoldb(khandle, &
                    ctx(kctxid,it)%view(jref)%name, &
                    icols, LLbad)
      if (LLbad) then
        CALL abortdb('GETDB', &
        'Mixture of ints/non-ints found before break-even '// &
        ' column for view="'// &
        trim(ctx(kctxid,it)%view(jref)%name)//'"', icols)
      endif
      ctx(kctxid,it)%view(j)%ncols = icols
    endif
  enddo
  ctx(kctxid,it)%activated = .TRUE.
endif

ctx(kctxid,it)%view(1:imaxview)%processed = .FALSE.

!
!== The actual number of views will be judged according 
!   to the max. no. of views, length of LDexecv(:) and 
!   of its largest index position that contains .TRUE.
!

inumview = min(imaxview, kexecv)
do while ( inumview > 0 )
  if (LDexecv(inumview)) exit
  inumview = inumview - 1
enddo
if (inumview <= 0) goto 9999

!
!== Determine how many (if any) and which SET-parameters to pass into ODB_select()
!

inumvar = 0

if (kset /= MDIDB .and. kset >= 1) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 1 ! Index to CL_setvars, where '$kset' is situated
  zvalues(inumvar) = kset
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%kset = kset
  end where
endif

if (ktslot /= MDIDB .and. ktslot >= 1) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 2 ! Index to CL_setvars, where '$tslot' is situated
  zvalues(inumvar) = ktslot
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%tslot = ktslot
  end where
endif

if (kobstype /= MDIDB .and. kobstype >= 1) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 3 ! Index to CL_setvars, where '$obstype' is situated
  zvalues(inumvar) = kobstype
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%obstype = kobstype
  end where
endif

if (kcodetype /= MDIDB .and. kcodetype > 0) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 4 ! Index to CL_setvars, where '$codetype' is situated
  zvalues(inumvar) = kcodetype
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%codetype = kcodetype
  end where
endif

if (khdr_min /= MDIDB .and. khdr_min > 0) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 5 ! Index to CL_setvars, where '$hdr_min' is situated
  zvalues(inumvar) = khdr_min
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%hdr_min = khdr_min
  end where
endif

if (khdr_max /= MDIDB .and. khdr_max > 0) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 6 ! Index to CL_setvars, where '$hdr_max' is situated
  zvalues(inumvar) = khdr_max
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%hdr_max = khdr_max
  end where
endif

if (kall == 0 .or. kall == 1 .or. kall == 2) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 7 ! Index to CL_setvars, where '$all' is situated
  zvalues(inumvar) = kall
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%all = kall
  end where
endif

!
!== Perform SELECT ==
!

ctx(kctxid,it)%poolno = kpoolno
ireplicate_PE = ctx(kctxid,it)%replicate_PE

if (ireplicate_PE == MDIDB .or. &
    (ireplicate_PE < 1 .and. ireplicate_PE /= -1)) then
  ireplicate_PE = 0 ! i.e. no replication
endif

imaster = ctx(kctxid,it)%master
imaster = max(1,min(imaster,inumview))

LLempty = .FALSE.

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    iret = ODB_select(khandle, &
                      ctx(kctxid,it)%view(j)%name, &
                      irows, icols, nra=ira, &
                      poolno=kpoolno, &
                      setvars=CL_setvars(idxvar(1:inumvar)), &
                      values=zvalues(1:inumvar), &
                      PEvar=ctx(kctxid,it)%PEvar, &
                      replicate_PE=ireplicate_PE)
    CALL update_timestamp(JP_TSTAMP_SELECT)
    ctx(kctxid,it)%view(j)%nra   = ira   ! no. of rows allocated
    ctx(kctxid,it)%view(j)%nrows = irows ! no. of rows used (<= ira)
    ctx(kctxid,it)%view(j)%ncols = icols ! no. of columns
!--- Check if the master view did not contain any rows; triggers immediate return
    if (j == imaster .and. irows == 0 .and. ctx(kctxid,it)%PEvar == ' ') then
      LLempty = .TRUE.
      exit
    endif

!-- Store indices if inside multi-threaded parallel region (OPENMP)
    if (.not.ctx(kctxid,it)%view(j)%cancel .and. &
        ANY(ctx(kctxid,it)%view(j)%colput) .and. &
        OML_IN_PARALLEL()) then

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
          
      if (kpoolno == -1) then
        numpools = ODB_poolinfo(khandle)
        allocate(ctx(kctxid,it)%view(j)%saveidx%mypoolids(numpools))
        numpools = ODB_poolinfo(khandle, &
                   ctx(kctxid,it)%view(j)%saveidx%mypoolids)
      else
        numpools = 1
      endif
      ctx(kctxid,it)%view(j)%saveidx%npools = numpools

      allocate(ctx(kctxid,it)%view(j)%saveidx%nrows(numpools))
      allocate(ctx(kctxid,it)%view(j)%saveidx%ncols(numpools))

      maxrows = 0
      maxcols = 0
      do jpool=1,numpools
        CALL ODB_getindices(khandle, &
             ctx(kctxid,it)%view(j)%name, '*', &
             ctx(kctxid,it)%view(j)%saveidx%nrows(jpool), &
             ctx(kctxid,it)%view(j)%saveidx%ncols(jpool), &
             0, &
             ctx(kctxid,it)%view(j)%saveidx%mypoolids(jpool))
        maxcols = max(maxcols, ctx(kctxid,it)%view(j)%saveidx%ncols(jpool))
        maxrows = maxrows + ctx(kctxid,it)%view(j)%saveidx%nrows(jpool)
      enddo

      maxrows = maxrows + mod(maxrows+1,2)
      allocate(ctx(kctxid,it)%view(j)%saveidx%indices(maxrows,maxcols))
      
      allocate(ctx(kctxid,it)%view(j)%saveidx%nstart_pos(numpools))
      ctx(kctxid,it)%view(j)%saveidx%nstart_pos(1) = 1
      do jpool=2,numpools
        ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool) = &
          ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool-1) + &
          ctx(kctxid,it)%view(j)%saveidx%nrows(jpool-1)
      enddo

      do jpool=1,numpools
        CALL ODB_getindices(khandle, &
             ctx(kctxid,it)%view(j)%name, '*', &
             ctx(kctxid,it)%view(j)%saveidx%nrows(jpool), &
             ctx(kctxid,it)%view(j)%saveidx%ncols(jpool), &
             ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool), &
             ctx(kctxid,it)%view(j)%saveidx%mypoolids(jpool), &
             ctx(kctxid,it)%view(j)%saveidx%indices)
      enddo
    endif ! if (... .and. OML_IN_PARALLEL()) then ...

  endif
enddo

!
!== Fill in the return code
!

j = imaster
if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
  kretcode = ctx(kctxid,it)%view(j)%nrows
!--  Leave the routine if the master (master view#) turns out to have no rows
  if (LLempty) then
    CALL kancel()
    goto 9999
  endif
endif

!
!== Allocate apppropriate arrays & do GET ==
!

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    icase = ctx(kctxid,it)%view(j)%ncase
    irows = ctx(kctxid,it)%view(j)%nra     ! Note: %nra, not %nrows !!
    icols = ctx(kctxid,it)%view(j)%ncols
    ighost = ctx(kctxid,it)%view(j)%nghost
    select case (icase)
      case (JPCASE_ROBHDR)
        if (associated(ROBHDR)) then
          deallocate(ROBHDR)
          nullify(ROBHDR)
        endif
        allocate(ROBHDR(irows,0:icols+ighost))
        CALL dget(ROBHDR, NROWS_ROBHDR, NCOLS_ROBHDR)
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
          deallocate(MOBHDR)
          nullify(MOBHDR)
        endif
        allocate(MOBHDR(irows,0:icols+ighost))
        CALL iget(MOBHDR, NROWS_MOBHDR, NCOLS_MOBHDR)
      case (JPCASE_ROBODY)
        if (associated(ROBODY)) then
          deallocate(ROBODY)
          nullify(ROBODY)
        endif
        allocate(ROBODY(irows,0:icols+ighost))
        CALL dget(ROBODY, NROWS_ROBODY, NCOLS_ROBODY)
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
          deallocate(MOBODY)
          nullify(MOBODY)
        endif
        allocate(MOBODY(irows,0:icols+ighost))
        CALL iget(MOBODY, NROWS_MOBODY, NCOLS_MOBODY)
      case (JPCASE_SATHDR)
        if (associated(SATHDR)) then
          deallocate(SATHDR)
          nullify(SATHDR)
        endif
        allocate(SATHDR(irows,0:icols+ighost))
        CALL dget(SATHDR, NROWS_SATHDR, NCOLS_SATHDR)
      case (JPCASE_SATBODY)
        if (associated(SATBODY)) then
          deallocate(SATBODY)
          nullify(SATBODY)
        endif
        allocate(SATBODY(irows,0:icols+ighost))
        CALL dget(SATBODY, NROWS_SATBODY, NCOLS_SATBODY)
      case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
        if (associated(SATPRED)) then
          if (ALLOCATED_SATPRED) deallocate(SATPRED)
          nullify(SATPRED)
        endif
        allocate(SATPRED(irows,0:icols+ighost))
        ALLOCATED_SATPRED = .TRUE.
        CALL dget(SATPRED, NROWS_SATPRED, NCOLS_SATPRED)
      case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
        if (associated(SATSLEV)) then
          if (ALLOCATED_SATSLEV) deallocate(SATSLEV)
          nullify(SATSLEV)
        endif
        allocate(SATSLEV(irows,0:icols+ighost))
        ALLOCATED_SATSLEV = .TRUE.
        CALL dget(SATSLEV, NROWS_SATSLEV, NCOLS_SATSLEV)
      case (JPCASE_SATMLEV)
        if (associated(SATMLEV)) then
          deallocate(SATMLEV)
          nullify(SATMLEV)
        endif
        allocate(SATMLEV(irows,0:icols+ighost))
        CALL dget(SATMLEV, NROWS_SATMLEV, NCOLS_SATMLEV)
      case (JPCASE_ROBDDR)
        if (associated(ROBDDR)) then
          deallocate(ROBDDR)
          nullify(ROBDDR)
        endif
        allocate(ROBDDR(irows,0:icols+ighost))
        CALL dget(ROBDDR, NROWS_ROBDDR, NCOLS_ROBDDR)
      case (JPCASE_ROBSU)
        if (associated(ROBSU)) then
          deallocate(ROBSU)
          nullify(ROBSU)
        endif
        allocate(ROBSU(irows,0:icols+ighost))
        CALL dget(ROBSU, NROWS_ROBSU, NCOLS_ROBSU)
      case (JPCASE_MOBSU)
        if (associated(MOBSU)) then
          deallocate(MOBSU)
          nullify(MOBSU)
        endif
        allocate(MOBSU(irows,0:icols+ighost))
        CALL iget(MOBSU, NROWS_MOBSU, NCOLS_MOBSU)
      case default ! A "nutcase"
        CALL abortdb('CTXGETDB', 'Invalid case to execute', icase)
        goto 9999
    end select
    if (ctx(kctxid,it)%view(j)%cancel) CALL kancel()
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif  ! if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) 
enddo

!
!== Handle shared indices (now for MOBHDR/MOBODY copying only)
!

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) cycle
  jref = ctx(kctxid,it)%view(j)%shared_index
  if (jref /= j .and. jref >= 1 .and. jref <= inumview) then
    if (.not.LDexecv(jref)) cycle        ! Skip this
    icase = ctx(kctxid,it)%view(j)%ncase
    ira   = ctx(kctxid,it)%view(jref)%nra   ! no. of rows allocated ( = or +1 of irows)
    irows = ctx(kctxid,it)%view(jref)%nrows ! From reference view (i.e.ROBHDR/ROBODY)
    icols = ctx(kctxid,it)%view(j)%ncols    ! Determined via intcoldb()-routine
    ighost = ctx(kctxid,it)%view(j)%nghost  ! Ghost columns (normally not present)
    select case (icase)
      case (JPCASE_MOBHDR)
        if (associated(MOBHDR)) then
          deallocate(MOBHDR)
          nullify(MOBHDR)
        endif
        if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_ROBHDR) cycle
        allocate(MOBHDR(ira,1:icols+ighost))
        MOBHDR(1:irows, 1:icols) = ROBHDR(1:irows, 1:icols)
      case (JPCASE_MOBODY)
        if (associated(MOBODY)) then
          deallocate(MOBODY)
          nullify(MOBODY)
        endif
        if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_ROBODY) cycle
        allocate(MOBODY(ira,1:icols+ighost))
        MOBODY(1:irows, 1:icols) = ROBODY(1:irows, 1:icols)
      case default ! A "nutcase"
        CALL abortdb('CTXGETDB', 'Invalid case for shared indices', icase)
        goto 9999
    end select
    ctx(kctxid,it)%view(j)%nra   = ira   ! no. of rows allocated
    ctx(kctxid,it)%view(j)%nrows = irows ! no. of rows used (<= ira)
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif ! if (jref /= j .and. jref >= 1 .and. jref <= inumview)
enddo

!
!== Handle shared arrays
!

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) cycle
  jref = ctx(kctxid,it)%view(j)%shared_array
  if (jref /= j .and. jref >= 1 .and. jref <= inumview) then
    if (.not.LDexecv(jref)) cycle        ! Skip this
    icase = ctx(kctxid,it)%view(j)%ncase
    irows = ctx(kctxid,it)%view(jref)%nra
    icols = ctx(kctxid,it)%view(jref)%ncols
    select case (icase)
      case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
        if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_SATHDR) cycle
        if (ALLOCATED_SATPRED) deallocate(SATPRED)
        ALLOCATED_SATPRED = .FALSE.
        SATPRED => SATHDR
      case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
        if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_SATHDR) cycle
        if (ALLOCATED_SATSLEV) deallocate(SATSLEV)
        ALLOCATED_SATSLEV = .FALSE.
        SATSLEV => SATHDR
      case default ! A "nutcase"
        CALL abortdb('CTXGETDB', 'Invalid case for shared arrays', icase)
        goto 9999
    end select
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif ! if (jref /= j .and. jref >= 1 .and. jref <= inumview)
enddo

!
!== Map variables
!

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    icols = ctx(kctxid,it)%view(j)%ncols
    CALL mapvardb(1, ctx(kctxid,it)%view(j)%name, icols)
  endif
enddo

!
!== Create ROBHDR/MOBHDR -> ROBODY/MOBODY links where applicable
!

do j=1,inumview
  if (ctx(kctxid,it)%view(j)%ncase /= JPCASE_MOBHDR) cycle ! Current view "j" isn't MOBHDR
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed) then

!-- The abs("jref") should refer to ctx(kctxid,it)%view(jref) where MOBODY resides
    jref = ctx(kctxid,it)%view(j)%mlnkh2b     ! jref should refer to MOBODY
 
    if (jref /= j .and. jref >= 1 .and. jref <= inumview .and. &
        MLNK_HDR2BODY(2) /= UNDEFDB) then
!-- If "jref" greater than zero, then use LNKDB2() routine for creating MLNKH2B
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_MOBODY) cycle ! "jref" not a MOBODY
      if (.not.ctx(kctxid,it)%view(jref)%processed) cycle     ! MOBODY not processed -> skip this
      ipa = ctx(kctxid,it)%view(j)%nrows
      if (associated(MLNKH2B)) then
        deallocate(MLNKH2B)
        nullify(MLNKH2B)
      endif
      allocate(MLNKH2B(ipa+1))
      icols = ctx(kctxid,it)%view(j)%ncols
      ighost = ctx(kctxid,it)%view(j)%nghost
      if (ctx(kctxid,it)%view(j)%execute) then
        istart_col = 0   ! MOBHDR has been allocated from 0:icols+ighost
      else
        istart_col = 1   ! MOBHDR has been allocated from 1:icols+ighost
      endif
      ira   = ctx(kctxid,it)%view(j)%nra
      irows = ctx(kctxid,it)%view(j)%nrows
      CALL lnkdb2(1, &
                  MOBHDR, ira, irows, istart_col, icols+ighost, &
                  MLNK_HDR2BODY(2), MLNKH2B)
    else if (jref /= -j .and. jref >= -inumview .and. jref <= -1 .and. &
            MDBONM /= UNDEFDB) then
!-- If "jref" less than zero, then use LNKDB() routine
      jref = abs(jref)
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_MOBODY) cycle ! "jref" not a MOBODY
      if (.not.ctx(kctxid,it)%view(jref)%processed) cycle     ! MOBODY not processed -> skip this
      ipa = ctx(kctxid,it)%view(j)%nrows
      if (associated(MLNKH2B)) then
        deallocate(MLNKH2B)
        nullify(MLNKH2B)
      endif
      allocate(MLNKH2B(ipa+1))
      ich = ctx(kctxid,it)%view(jref)%nrows
      CALL lnkdb(MOBHDR(1,MDBONM), ipa, MOBODY(1,MDBONM), ich, MLNKH2B, iret)
    endif
  endif  !  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed)
enddo

!
!== Create SATHDR -> SATMLEV links where applicable
!

if (MDBONM /= UNDEFDB) then
  do j=1,inumview
    if (ctx(kctxid,it)%view(j)%ncase /= JPCASE_SATHDR) cycle ! Current view "j" isn't SATHDR
    if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed) then

!-- The abs("jref") should refer to ctx(kctxid,it)%view(jref) where SATMLEV resides
      jref = ctx(kctxid,it)%view(j)%mlnkh2sat   ! jref should refer to SATMLEV
 
      if (jref /= -j .and. jref >= -inumview .and. jref <= -1) then
!-- If "jref" less than zero, then use RLNKDB() routine
        jref = abs(jref)
        if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_SATMLEV) cycle ! "jref" not a SATMLEV
        if (.not.ctx(kctxid,it)%view(jref)%processed) cycle      ! SATMLEV not processed -> skip this
        ipa = ctx(kctxid,it)%view(j)%nrows
        if (associated(MLNKH2SAT)) then
          deallocate(MLNKH2SAT)
          nullify(MLNKH2SAT)
        endif
        allocate(MLNKH2SAT(ipa+1))
        ich = ctx(kctxid,it)%view(jref)%nrows
        CALL rlnkdb(SATHDR(1,MDBONM), ipa, SATMLEV(1,MDBONM), ich, MLNKH2SAT, iret)
      endif
    endif  !  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed)
  enddo
endif

!
!== Common exit path
!

9999 continue

CONTAINS

SUBROUTINE dget(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_get
implicit none
REAL_B, intent(inout)     :: array(:,0:)
INTEGER_M, intent(out)    :: NROWS_array, NCOLS_array
NROWS_array = ctx(kctxid,it)%view(j)%nrows
NCOLS_array = ctx(kctxid,it)%view(j)%ncols
iret = ODB_get(khandle, &
               ctx(kctxid,it)%view(j)%name, &
               array(:,0:NCOLS_array), &
               ctx(kctxid,it)%view(j)%nrows, &
               poolno=kpoolno)
ctx(kctxid,it)%view(j)%get_count = ctx(kctxid,it)%view(j)%get_count + 1
CALL update_timestamp(JP_TSTAMP_GET)
END SUBROUTINE dget

SUBROUTINE iget(array, NROWS_array, NCOLS_array)
USE odb, only : ODB_get
implicit none
INTEGER_M, intent(inout)  :: array(:,0:)
INTEGER_M, intent(out)    :: NROWS_array, NCOLS_array
NROWS_array = ctx(kctxid,it)%view(j)%nrows
NCOLS_array = ctx(kctxid,it)%view(j)%ncols
iret = ODB_get(khandle, &
               ctx(kctxid,it)%view(j)%name, &
               array(:,0:NCOLS_array), &
               ctx(kctxid,it)%view(j)%nrows, &
               poolno=kpoolno)
ctx(kctxid,it)%view(j)%get_count = ctx(kctxid,it)%view(j)%get_count + 1
CALL update_timestamp(JP_TSTAMP_GET)
END SUBROUTINE iget

SUBROUTINE check_colput()
use odbutil, only : ODB_varindex
implicit none
INTEGER_M :: jj, isize
INTEGER_M, allocatable :: col_index(:)
if (.not.associated(ctx(kctxid,it)%view(j)%colput)) then
  allocate(ctx(kctxid,it)%view(j)%colput(1:ctx(kctxid,it)%view(j)%ncols))
!-- The default colput()-values taken from "...%update_col_flip" as follows:
!   Flip is .FALSE. ==> NOTHING is put back to database from this view [default]
!   Flip is .TRUE.  ==> EVERY column will be updated
  ctx(kctxid,it)%view(j)%colput(:) = ctx(kctxid,it)%view(j)%update_col_flip
!-- Now check for columns to be updated
  if (associated(ctx(kctxid,it)%view(j)%update_col)) then
    isize = size(ctx(kctxid,it)%view(j)%update_col)
    allocate(col_index(isize))
    col_index(:) = 0
    iret = ODB_varindex(khandle, ctx(kctxid,it)%view(j)%name, &
                        ctx(kctxid,it)%view(j)%update_col(:), &
                        col_index(:))
    if (any(col_index(:) == 0)) then
      write(0,*) '*** Problems in CTXGETDB with column indices of view="'// &
                  trim(ctx(kctxid,it)%view(j)%name)//'"'
      do jj=1,isize
        if (col_index(jj) == 0) then
          write(0,'(i5,a,i12)') jj,' : '//ctx(kctxid,it)%view(j)%update_col(jj)// &
                                   ' : column#', col_index(jj)
        endif
      enddo
      CALL abortdb('CTXGETDB', &
                   'Unable to find some column indices for view="'// &
                   trim(ctx(kctxid,it)%view(j)%name)//'"', &
                   kctxid)
    endif
!-- Another (and consistent) use of "...%update_col_flip" :
!   Flip is .FALSE. ==> Do update the explicitly defined columns ("update_col()")
!   Flip is .TRUE.  ==> Do *NOT* update the explicitly defined columns
    ctx(kctxid,it)%view(j)%colput(col_index(:)) = .NOT.ctx(kctxid,it)%view(j)%update_col_flip
    deallocate(col_index)
  endif
endif
END SUBROUTINE check_colput

SUBROUTINE update_timestamp(k)
implicit none
INTEGER_M, intent(in) :: k
INTEGER_M, external :: get_thread_id
CALL date_and_time(ctx(kctxid,it)%view(j)%cdate(k),ctx(kctxid,it)%view(j)%ctime(k))
END SUBROUTINE update_timestamp

SUBROUTINE kancel()
USE odb, only : ODB_cancel
implicit none
iret = ODB_cancel(khandle, &
                  ctx(kctxid,it)%view(j)%name, &
                  poolno=kpoolno)
END SUBROUTINE kancel

SUBROUTINE kolnames()
USE odb    , only : ODB_getsize
USE odbutil, only : ODB_getnames
implicit none
INTEGER_M :: iirows, iicols, jj
if (.not.associated(ctx(kctxid,it)%view(j)%colnames)) then
  iret = ODB_getsize(khandle, &
                     ctx(kctxid,it)%view(j)%name, &
                     iirows, iicols)
  ctx(kctxid,it)%view(j)%ncols = iicols
  allocate(ctx(kctxid,it)%view(j)%colnames(iicols))
  iret = ODB_getnames(khandle, ctx(kctxid,it)%view(j)%name, 'name', &
                      ctx(kctxid,it)%view(j)%colnames(:))
  allocate(ctx(kctxid,it)%view(j)%mdbnames(iicols))
  do jj=1,iicols
    CALL cmdb_name(trim(ctx(kctxid,it)%view(j)%colnames(jj)),&
                        ctx(kctxid,it)%view(j)%mdbnames(jj), iret)
    if (iret < 0) ctx(kctxid,it)%view(j)%mdbnames(jj) = 'MDBxxxxx'
  enddo
endif
CALL check_colput()
END SUBROUTINE kolnames

END SUBROUTINE ctxgetdb
