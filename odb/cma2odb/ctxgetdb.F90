#ifdef RS6K
@PROCESS NOEXTCHK
#endif
!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE ctxgetdb(khandle, kctxid, &
 & LDexecv, kexecv, &
 & kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
 & khdr_min, khdr_max, kall, &
 & kretcode) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE context
USE yomvar, only : NUPTRA
USE yomlun, only : NULOUT, NULERR
USE odb_module

implicit none
INTERFACE
#include "abortdb.h"
#include "intcoldb.h"
#include "mapvardb.h"
#include "lnkdb2.h"
#include "lnkdb.h"
#include "rlnkdb.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in)  :: kexecv
logical  , intent(in)  :: LDexecv(kexecv)
INTEGER(KIND=JPIM), intent(in)  :: khandle, kctxid
INTEGER(KIND=JPIM), intent(in)  :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in)  :: khdr_min, khdr_max, kall
INTEGER(KIND=JPIM), intent(out) :: kretcode

INTEGER(KIND=JPIM) :: j, jloop, jref, imaxview, ireplicate_PE, ich, imaster, ighost
INTEGER(KIND=JPIM) :: inumview, irows, icols, icolsv(1),icase, ira, iret, ipa, istart_col
INTEGER(KIND=JPIM), parameter :: jpnumvar = 8
INTEGER(KIND=JPIM), save :: inumvar = -1
character(len=maxvarlen), save :: CL_setvars(jpnumvar)
REAL(KIND=JPRB) :: zvalues(jpnumvar)
INTEGER(KIND=JPIM) :: idxvar(jpnumvar)
logical :: LLbad, LLempty
character(len=32) ::  cldbname
INTEGER(KIND=JPIM) :: jpool, numpools, maxrows, maxcols, iproc
logical, save :: first_time = .TRUE.
logical, save :: LLP = .false.
integer, save :: IU = 6
integer, save :: IU_MDB = -1
integer, save :: only_active_MDBs = 1
integer, parameter :: IU_dump = 6
logical, save :: LLdump = .FALSE.
character(len=10) ::  env
logical :: LLtranslator
character(len=256) ::  clinfo
character(len=maxvarlen) :: clctx(1)
#ifndef SGI
INTEGER(KIND=JPIB), external :: loc_addr
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#endif

#include "openmp_obs.h"
      
9    FORMAT(1X,'ARRAY   ',A10,' addr=0x',z16.16,' ALLOCATED ',8I10)
10   FORMAT(1X,'POINTER ',A10,' addr=0x',z16.16,' ALLOCATED ',8I10)

IF (LHOOK) CALL DR_HOOK('CTXGETDB',0,ZHOOK_HANDLE)
kretcode = 0

!== First time stuff

if (first_time) then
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
  CALL cODB_getenv('ODB_MDB_PRINT', env)
  if (env /= ' ') then
    IU_MDB = 6
    if (env == '0') only_active_MDBs = 0
  endif
  CALL cODB_getenv('ODB_ARRAY_DUMP', env)
  if (env /= ' ') then
    read(env,*) iproc
    if (iproc == ODBMP_myproc .or. iproc == -1) LLdump = .TRUE.
    if (LLdump) then
      CALL cODB_getenv('ODB_ARRAY_MAX_DUMP_COUNT', env)
      if (env /= ' ') read(env,*) max_dump_count
      write(0,*) &
       & '***Warning in ctxgetdb(): Massive ODB_ARRAY_DUMPs will be produced from PE#',&
       & ODBMP_myproc,' : max_dump_count=',max_dump_count 
    endif
  endif
  first_time = .FALSE.
endif

if (LLP) write(IU,*) 'CTXGETDB: retrieval="'//trim(ctx(kctxid,it)%retrieval)//'" '// &
 & 'kset, ktslot, kpoolno, kobstype, kcodetype, ksensor=', &
 & kset, ktslot, kpoolno, kobstype, kcodetype, ksensor 
if (LLP) call flush(IU)

if (.not.allocated(ctx)) then
  CALL abortdb('CTXGETDB','Context processing not initialized',NMAXCTX_ALLOC)
endif


!== Define all possible SET-variables


if (inumvar < 0) then
  inumvar = jpnumvar
!-- Do only once, since from now on inumvar will always be >= 0
  CL_setvars(1) = '$kset'
  CL_setvars(2) = '$tslot'
  CL_setvars(3) = '$obstype'
  CL_setvars(4) = '$codetype'
  CL_setvars(5) = '$sensor'
  CL_setvars(6) = '$hdr_min'
  CL_setvars(7) = '$hdr_max'
  CL_setvars(8) = '$all'
endif


!== Check context id


if (kctxid < 1 .or. kctxid > NMAXCTX) then
  CALL abortdb('CTXGETDB', 'Context id out of range', kctxid)
endif


!== Get max no. of views for this context (retrieval)
!   and CALL addviewdb() if not yet activated


imaxview = ctx(kctxid,it)%numview
if (imaxview <= 0) goto 9999

if (.not.ctx(kctxid,it)%activated) then
!-- Add view(s)
  if (NACTIVEDB >= 1 .and. NACTIVEDB <= JPMAXSIMDB) then
    cldbname = COPENDB(NACTIVEDB)
  else
    cldbname = '<unknown>'
  endif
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
       & ctx(kctxid,it)%view(jref)%name, &
       & icols, LLbad) 
      if (LLbad) then
        CALL abortdb('GETDB', &
         & 'Mixture of ints/non-ints found before break-even '// &
         & ' column for view="'// &
         & trim(ctx(kctxid,it)%view(jref)%name)//'"', icols) 
      endif
      ctx(kctxid,it)%view(j)%ncols = icols
    endif
  enddo
  ctx(kctxid,it)%activated = .TRUE.
endif

ctx(kctxid,it)%view(1:imaxview)%processed = .FALSE.


!== The actual number of views will be judged according 
!   to the max. no. of views, length of LDexecv(:) and 
!   of its largest index position that contains .TRUE.


inumview = min(imaxview, kexecv)
do while ( inumview > 0 )
  if (LDexecv(inumview)) exit
  inumview = inumview - 1
enddo
if (inumview <= 0) goto 9999


!== Determine how many (if any) and which SET-parameters to pass into ODB_select()

!   In the following :    -1 denotes that try to pick ALL of a kind i.e. "$xyz becomes -1"
!                      MDIDB denotes "do NOT change the default of this $xyz parameterized variable"

!   MDIDB is defined in /cc/rd/ifs/module/yomdb.F90 and is typically == 2147483647

!   We seem to have used very often a "-1" to denote MDIDB in GETDB-call, though ;-(


inumvar = 0

if ((kset /= MDIDB .and. kset >= 1).or.(kset == -1)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 1 ! Index to CL_setvars, where '$kset' is situated
  zvalues(inumvar) = kset
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%kset = kset
  ENDWHERE
endif

if ((ktslot /= MDIDB .and. ktslot >= 1).or.(ktslot == -1)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 2 ! Index to CL_setvars, where '$tslot' is situated
  zvalues(inumvar) = ktslot
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%tslot = ktslot
  ENDWHERE
endif

if ((kobstype /= MDIDB .and. kobstype >= 1).or.(kobstype == -1)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 3 ! Index to CL_setvars, where '$obstype' is situated
  zvalues(inumvar) = kobstype
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%obstype = kobstype
  ENDWHERE
endif

if ((kcodetype /= MDIDB .and. kcodetype > 0).or.(kcodetype == -1)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 4 ! Index to CL_setvars, where '$codetype' is situated
  zvalues(inumvar) = kcodetype
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%codetype = kcodetype
  ENDWHERE
endif

if ((ksensor /= MDIDB .and. ksensor >= 0).or.(ksensor == -1)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 5 ! Index to CL_setvars, where '$sensor' is situated
  zvalues(inumvar) = ksensor
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%sensor = ksensor
  ENDWHERE
endif

if (khdr_min /= MDIDB .and. khdr_min > 0) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 6 ! Index to CL_setvars, where '$hdr_min' is situated
  zvalues(inumvar) = khdr_min
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%hdr_min = khdr_min
  ENDWHERE
endif

if (khdr_max /= MDIDB .and. khdr_max > 0) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 7 ! Index to CL_setvars, where '$hdr_max' is situated
  zvalues(inumvar) = khdr_max
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%hdr_max = khdr_max
  ENDWHERE
endif

if (kall /= MDIDB) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 8 ! Index to CL_setvars, where '$all' is situated
  zvalues(inumvar) = kall
  where (LDexecv(1:inumview))
    ctx(kctxid,it)%view(1:inumview)%all = kall
  ENDWHERE
endif


!== Perform SELECT ==


ctx(kctxid,it)%poolno = kpoolno
ireplicate_PE = ctx(kctxid,it)%replicate_PE

if (ireplicate_PE == MDIDB .or. &
   & (ireplicate_PE < 1 .and. ireplicate_PE /= -1)) then 
  ireplicate_PE = 0 ! i.e. no replication
endif

imaster = ctx(kctxid,it)%master
imaster = max(1,min(imaster,inumview))

LLempty = .FALSE.

do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    iret = ODB_select(khandle, &
     & ctx(kctxid,it)%view(j)%name, &
     & irows, icols, nra=ira, &
     & poolno=kpoolno, &
     & setvars=CL_setvars(idxvar(1:inumvar)), &
     & values=zvalues(1:inumvar), &
     & PEvar=ctx(kctxid,it)%PEvar, &
     & replicate_PE=ireplicate_PE) 
    CALL update_timestamp(JP_TSTAMP_SELECT)
    ctx(kctxid,it)%view(j)%nra   = ira   ! no. of rows allocated
    ctx(kctxid,it)%view(j)%nrows = irows ! no. of rows used (<= ira)
    ctx(kctxid,it)%view(j)%ncols = icols ! no. of columns

!-- Map variables immediately
    icolsv(1)=icols
    clctx(1)=ctx(kctxid,it)%view(j)%name
    CALL mapvardb(1,clctx,icolsv)

!--- Check if the master view did not contain any rows; triggers immediate return
    if (j == imaster .and. irows == 0 .and. ctx(kctxid,it)%PEvar == ' ') then
      LLempty = .TRUE.
      exit
    endif

!-- Store indices if inside multi-threaded parallel region (OPENMP)
    if (ctx(kctxid,it)%view(j)%putdb .and. &
       & ANY(ctx(kctxid,it)%view(j)%colput) .and. &
       & OML_IN_PARALLEL()) then 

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
         & ctx(kctxid,it)%view(j)%saveidx%mypoolids) 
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
         & ctx(kctxid,it)%view(j)%name, '*', &
         & ctx(kctxid,it)%view(j)%saveidx%nrows(jpool), &
         & ctx(kctxid,it)%view(j)%saveidx%ncols(jpool), &
         & 0, &
         & ctx(kctxid,it)%view(j)%saveidx%mypoolids(jpool)) 
        maxcols = max(maxcols, ctx(kctxid,it)%view(j)%saveidx%ncols(jpool))
        maxrows = maxrows + ctx(kctxid,it)%view(j)%saveidx%nrows(jpool)
      enddo

      maxrows = ODB_lda(maxrows)
      allocate(ctx(kctxid,it)%view(j)%saveidx%indices(maxrows,maxcols))
      ctx(kctxid,it)%view(j)%saveidx%indices(:,:)=UNDEFDB_actual

      allocate(ctx(kctxid,it)%view(j)%saveidx%nstart_pos(numpools))
      ctx(kctxid,it)%view(j)%saveidx%nstart_pos(1) = 1
      do jpool=2,numpools
        ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool) = &
         & ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool-1) + &
         & ctx(kctxid,it)%view(j)%saveidx%nrows(jpool-1) 
      enddo

      do jpool=1,numpools
        CALL ODB_getindices(khandle, &
         & ctx(kctxid,it)%view(j)%name, '*', &
         & ctx(kctxid,it)%view(j)%saveidx%nrows(jpool), &
         & ctx(kctxid,it)%view(j)%saveidx%ncols(jpool), &
         & ctx(kctxid,it)%view(j)%saveidx%nstart_pos(jpool), &
         & ctx(kctxid,it)%view(j)%saveidx%mypoolids(jpool), &
         & ctx(kctxid,it)%view(j)%saveidx%indices) 
      enddo
    endif ! if (... .and. OML_IN_PARALLEL()) then ...

  endif
enddo


!== Fill in the return code


j = imaster
if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
  kretcode = ctx(kctxid,it)%view(j)%nrows
!--  Leave the routine if the master (master view#) turns out to have no rows
  if (LLempty) then
    CALL kancel()
    goto 9999
  endif
endif


!== Allocate apppropriate arrays & do GET ==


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
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'ROBHDR    ',loc_addr(ROBHDR),SIZE(ROBHDR),SHAPE(ROBHDR)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() ROBHDR', ROBHDR, NROWS_ROBHDR, NCOLS_ROBHDR)
    case (JPCASE_MOBHDR)
      if (associated(MOBHDR)) then
        deallocate(MOBHDR)
        nullify(MOBHDR)
      endif
      allocate(MOBHDR(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MOBHDR    ',loc_addr(MOBHDR),SIZE(MOBHDR),SHAPE(MOBHDR)
      if (LLP) call flush(IU)
      #endif
      CALL iget('iget() MOBHDR', MOBHDR, NROWS_MOBHDR, NCOLS_MOBHDR)
    case (JPCASE_ROBODY)
      if (associated(ROBODY)) then
        deallocate(ROBODY)
        nullify(ROBODY)
      endif
      allocate(ROBODY(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'ROBODY    ',loc_addr(ROBODY),SIZE(ROBODY),SHAPE(ROBODY)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() ROBODY', ROBODY, NROWS_ROBODY, NCOLS_ROBODY)
    case (JPCASE_MOBODY)
      if (associated(MOBODY)) then
        deallocate(MOBODY)
        nullify(MOBODY)
      endif
      allocate(MOBODY(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MOBODY    ',loc_addr(MOBODY),SIZE(MOBODY),SHAPE(MOBODY)
      if (LLP) call flush(IU)
      #endif
      CALL iget('iget() MOBODY', MOBODY, NROWS_MOBODY, NCOLS_MOBODY)
    case (JPCASE_SATHDR)
      if (associated(SATHDR)) then
        deallocate(SATHDR)
        nullify(SATHDR)
      endif
      allocate(SATHDR(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'SATHDR    ',loc_addr(SATHDR),SIZE(SATHDR),SHAPE(SATHDR)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() SATHDR', SATHDR, NROWS_SATHDR, NCOLS_SATHDR)
    case (JPCASE_SATBODY)
      if (associated(SATBODY)) then
        deallocate(SATBODY)
        nullify(SATBODY)
      endif
      allocate(SATBODY(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'SATBODY   ',loc_addr(SATBODY),SIZE(SATBODY),SHAPE(SATBODY)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() SATBODY', SATBODY, NROWS_SATBODY, NCOLS_SATBODY)
    case (JPCASE_SATPRED)   ! ***NOTE: I'm a POINTER
      if (associated(SATPRED)) then
        if (ALLOCATED_SATPRED) deallocate(SATPRED)
        nullify(SATPRED)
      endif
      allocate(SATPRED(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'SATPRED   ',loc_addr(SATPRED),SIZE(SATPRED),SHAPE(SATPRED)
      if (LLP) call flush(IU)
      #endif
      ALLOCATED_SATPRED = .TRUE.
      CALL dget('dget() SATPRED', SATPRED, NROWS_SATPRED, NCOLS_SATPRED)
    case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
      if (associated(SATSLEV)) then
        if (ALLOCATED_SATSLEV) deallocate(SATSLEV)
        nullify(SATSLEV)
      endif
      allocate(SATSLEV(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'SATSLEV   ',loc_addr(SATSLEV),SIZE(SATSLEV),SHAPE(SATSLEV)
      if (LLP) call flush(IU)
      #endif
      ALLOCATED_SATSLEV = .TRUE.
      CALL dget('dget() SATSLEV', SATSLEV, NROWS_SATSLEV, NCOLS_SATSLEV)
    case (JPCASE_SATMLEV)
      if (associated(SATMLEV)) then
        deallocate(SATMLEV)
        nullify(SATMLEV)
      endif
      allocate(SATMLEV(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'SATMLEV   ',loc_addr(SATMLEV),SIZE(SATMLEV),SHAPE(SATMLEV)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() SATMLEV', SATMLEV, NROWS_SATMLEV, NCOLS_SATMLEV)
    case (JPCASE_ROBDDR)
      if (associated(ROBDDR)) then
        deallocate(ROBDDR)
        nullify(ROBDDR)
      endif
      allocate(ROBDDR(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'ROBDDR    ',loc_addr(ROBDDR),SIZE(ROBDDR),SHAPE(ROBDDR)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() ROBDDR', ROBDDR, NROWS_ROBDDR, NCOLS_ROBDDR)
    case (JPCASE_ROBSU)
      if (associated(ROBSU)) then
        deallocate(ROBSU)
        nullify(ROBSU)
      endif
      allocate(ROBSU(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'ROBSU     ',loc_addr(ROBSU),SIZE(ROBSU),SHAPE(ROBSU)
      if (LLP) call flush(IU)
      #endif
      CALL dget('dget() ROBSU', ROBSU, NROWS_ROBSU, NCOLS_ROBSU)
    case (JPCASE_MOBSU)
      if (associated(MOBSU)) then
        deallocate(MOBSU)
        nullify(MOBSU)
      endif
      allocate(MOBSU(irows,0:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MOBSU     ',loc_addr(MOBSU),SIZE(MOBSU),SHAPE(MOBSU)
      if (LLP) call flush(IU)
      #endif
      CALL iget('iget() MOBSU', MOBSU, NROWS_MOBSU, NCOLS_MOBSU)
    case default ! A "nutcase"
      CALL abortdb('CTXGETDB', 'Invalid case to execute', icase)
      goto 9999
    end select
    if (.not.ctx(kctxid,it)%view(j)%putdb) CALL kancel()
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif  ! if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) 
enddo


!== Handle shared indices (now for MOBHDR/MOBODY copying only)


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
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MOBHDR    ',loc_addr(MOBHDR),SIZE(MOBHDR),SHAPE(MOBHDR)
      if (LLP) call flush(IU)
      #endif
      CALL check_ints(ROBHDR, irows, icols, jref, 'in ROBHDR ==> MOBHDR')
      MOBHDR(1:irows, 1:icols) = ROBHDR(1:irows, 1:icols)
      NROWS_MOBHDR = irows
      NCOLS_MOBHDR = icols
      #ifndef SGI
      if (LLdump) CALL odb_iarray_dump(khandle, 'ROBHDR ==> MOBHDR', '#iget#'//ctx(kctxid,it)%view(jref)%name, &
       & ctx(kctxid,it)%view(jref)%colnames, ctx(kctxid,it)%view(jref)%colget, &
       & ctx(kctxid,it)%view(jref)%mdbnames, &
       & NCOLS_MOBHDR, IU_dump, &
       & MOBHDR, size(MOBHDR, dim=1), &
       & NROWS_MOBHDR, NCOLS_MOBHDR, 1) 
      #endif
    case (JPCASE_MOBODY)
      if (associated(MOBODY)) then
        deallocate(MOBODY)
        nullify(MOBODY)
      endif
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_ROBODY) cycle
      allocate(MOBODY(ira,1:icols+ighost))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MOBODY    ',loc_addr(MOBODY),SIZE(MOBODY),SHAPE(MOBODY)
      if (LLP) call flush(IU)
      #endif
      CALL check_ints(ROBODY, irows, icols, jref, 'in ROBODY ==> MOBODY')
      MOBODY(1:irows, 1:icols) = ROBODY(1:irows, 1:icols)
      NROWS_MOBODY = irows
      NCOLS_MOBODY = icols
      #ifndef SGI
      if (LLdump) CALL odb_iarray_dump(khandle, 'ROBODY ==> MOBODY', '#iget#'//ctx(kctxid,it)%view(jref)%name, &
       & ctx(kctxid,it)%view(jref)%colnames, ctx(kctxid,it)%view(jref)%colget, &
       & ctx(kctxid,it)%view(jref)%mdbnames, &
       & NCOLS_MOBODY, IU_dump, &
       & MOBODY, size(MOBODY, dim=1), &
       & NROWS_MOBODY, NCOLS_MOBODY, 1) 
      #endif
    case default ! A "nutcase"
      CALL abortdb('CTXGETDB', 'Invalid case for shared indices', icase)
      goto 9999
    end select
    ctx(kctxid,it)%view(j)%nra   = ira   ! no. of rows allocated
    ctx(kctxid,it)%view(j)%nrows = irows ! no. of rows used (<= ira)
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif ! if (jref /= j .and. jref >= 1 .and. jref <= inumview)
enddo


!== Handle shared arrays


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
      #ifndef SGI
      IF(LLP)WRITE(IU,10) 'SATPRED   ',loc_addr(SATPRED),SIZE(SATPRED),SHAPE(SATPRED)
      if (LLP) call flush(IU)
      #endif
      NROWS_SATPRED = NROWS_SATHDR
      NCOLS_SATPRED = NCOLS_SATHDR
    case (JPCASE_SATSLEV)   ! ***NOTE: I'm a POINTER
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_SATHDR) cycle
      if (ALLOCATED_SATSLEV) deallocate(SATSLEV)
      ALLOCATED_SATSLEV = .FALSE.
      SATSLEV => SATHDR
      #ifndef SGI
      IF(LLP)WRITE(IU,10) 'SATSLEV   ',loc_addr(SATSLEV),SIZE(SATSLEV),SHAPE(SATSLEV)
      if (LLP) call flush(IU)
      #endif
      NROWS_SATSLEV = NROWS_SATHDR
      NCOLS_SATSLEV = NCOLS_SATHDR
    case default ! A "nutcase"
      CALL abortdb('CTXGETDB', 'Invalid case for shared arrays', icase)
      goto 9999
    end select
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif ! if (jref /= j .and. jref >= 1 .and. jref <= inumview)
enddo


!== Map variables


do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    icols = ctx(kctxid,it)%view(j)%ncols
    icolsv(1)=icols
    clctx(1)=ctx(kctxid,it)%view(j)%name
    CALL mapvardb(1,clctx,icolsv)
    if (IU_MDB >= 0) then
      clinfo = trim(ctx(kctxid,it)%retrieval)//':'//trim(ctx(kctxid,it)%view(j)%name)
      call cmdb_print(IU_MDB, clinfo, 1, it, iret)
    endif
  endif
enddo

if (IU_MDB >= 0) then
  clinfo = trim(ctx(kctxid,it)%retrieval)
  call cmdb_print(IU_MDB, clinfo, only_active_MDBs, it, iret)
endif


!== Create ROBHDR/MOBHDR -> ROBODY/MOBODY links where applicable


do j=1,inumview
  if (ctx(kctxid,it)%view(j)%ncase /= JPCASE_MOBHDR) cycle ! Current view "j" isn't MOBHDR
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed) then

!-- The abs("jref") should refer to ctx(kctxid,it)%view(jref) where MOBODY resides
    jref = ctx(kctxid,it)%view(j)%mlnkh2b     ! jref should refer to MOBODY
 
    if (jref /= j .and. jref >= 1 .and. jref <= inumview .and. &
       & MLNK_HDR2BODY(2) /= UNDEFDB_actual) then 
!-- If "jref" greater than zero, then use LNKDB2() routine for creating MLNKH2B
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_MOBODY) cycle ! "jref" not a MOBODY
      if (.not.ctx(kctxid,it)%view(jref)%processed) cycle     ! MOBODY not processed -> skip this
      ipa = ctx(kctxid,it)%view(j)%nrows
      if (associated(MLNKH2B)) then
        deallocate(MLNKH2B)
        nullify(MLNKH2B)
      endif
      allocate(MLNKH2B(ipa+1))
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MLNKH2B[2]',loc_addr(MLNKH2B),SIZE(MLNKH2B),SHAPE(MLNKH2B)
      if (LLP) call flush(IU)
      #endif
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
       & MOBHDR, ira, irows, istart_col, icols+ighost, &
       & MLNK_HDR2BODY(2), MLNKH2B) 
    ELSEIF (jref /= -j .and. jref >= -inumview .and. jref <= -1 .and. &
       & MDBONM /= UNDEFDB_actual) then 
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
      #ifndef SGI
      IF(LLP)WRITE(IU,9) 'MLNKH2B[1]',loc_addr(MLNKH2B),SIZE(MLNKH2B),SHAPE(MLNKH2B)
      if (LLP) call flush(IU)
      #endif
      ich = ctx(kctxid,it)%view(jref)%nrows
      CALL lnkdb(MOBHDR(1:,MDBONM), ipa, MOBODY(1:,MDBONM), ich, MLNKH2B, iret)
    endif
    if (LLP .and. associated(MLNKH2B)) then
      11   FORMAT(1X,A,' addr=0x',z16.16,' size & shape= ',8I10)
      12   FORMAT((10i12))
      #ifndef SGI
      write(IU,11) 'Print of MLNKH2B available at',loc_addr(MLNKH2B),SIZE(MLNKH2B),SHAPE(MLNKH2B)
      call flush(IU)
      write(IU,12) (MLNKH2B(jloop),jloop=1,size(MLNKH2B))
      call flush(IU)
      #endif
    endif
  endif  !  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed)
enddo


!== Create SATHDR -> SATMLEV links where applicable


if (MDBONM /= UNDEFDB_actual) then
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
        #ifndef SGI
        IF(LLP)WRITE(IU,9) 'MLNKH2SAT ',loc_addr(MLNKH2SAT),SIZE(MLNKH2SAT),SHAPE(MLNKH2SAT)
        if (LLP) call flush(IU)
        #endif
        ich = ctx(kctxid,it)%view(jref)%nrows
        CALL rlnkdb(SATHDR(1:,MDBONM), ipa, SATMLEV(1:,MDBONM), ich, MLNKH2SAT, iret)
      endif
    endif  !  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed)
  enddo
endif


!== Common exit path


9999 continue

if (LLP) call flush(IU)
IF (LHOOK) CALL DR_HOOK('CTXGETDB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE dget(dump_name, array, NROWS_array, NCOLS_array)
implicit none
character(len=*), intent(in) :: dump_name
REAL(KIND=JPRB), intent(inout)     :: array(:,0:)
INTEGER(KIND=JPIM), intent(out)    :: NROWS_array, NCOLS_array
INTEGER(KIND=JPIM) :: jcol, flag(0), count_inf, count_tiny, count_nan
logical :: LLabort
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DGET',0,ZHOOK_HANDLE)
NROWS_array = ctx(kctxid,it)%view(j)%nrows
NCOLS_array = ctx(kctxid,it)%view(j)%ncols
iret = ODB_get(khandle, &
 & ctx(kctxid,it)%view(j)%name, &
 & array(:,0:NCOLS_array), &
 & NROWS_array, &
 & ncols=NCOLS_array, &
 & poolno=kpoolno, &
 & colget=ctx(kctxid,it)%view(j)%colget) 
ctx(kctxid,it)%view(j)%get_count = ctx(kctxid,it)%view(j)%get_count + 1
CALL update_timestamp(JP_TSTAMP_GET)

#ifndef SGI
if (LLdump) CALL odb_darray_dump(khandle, dump_name, '(dget)'//ctx(kctxid,it)%view(j)%name, &
 & ctx(kctxid,it)%view(j)%colnames, ctx(kctxid,it)%view(j)%colget, &
 & ctx(kctxid,it)%view(j)%mdbnames, &
 & NCOLS_array, IU_dump, &
 & array, size(array, dim=1), &
 & NROWS_array, NCOLS_array, lbound(array, dim=2)) 
#endif

if (NROWS_array > 0) then
  LLabort = .FALSE.
  do jcol=1,NCOLS_array
    if (ctx(kctxid,it)%view(j)%colget(jcol)) then
      CALL odb_flpcheck(array(1,jcol), NROWS_array, flag, size(flag), &
       & count_inf, count_tiny, count_nan) 
      if (count_inf > 0 .or. count_nan > 0 .or. count_tiny > 0) then
        write(0,*)'CTXGETDB: Invalid real*8-number(s) detected in retr='//&
         & trim(ctx(kctxid,it)%retrieval)//&
         & ', view='//trim(ctx(kctxid,it)%view(j)%name)//&
         & ': jcol#, kpoolno, it, count_inf, count_tiny, count_nan=', &
         & jcol,  kpoolno, it, count_inf, count_tiny, count_nan 
        write(0,*)'          DDL-variable name='//trim(ctx(kctxid,it)%view(j)%colnames(jcol))
        write(0,*)'          MDB-variable name='//trim(ctx(kctxid,it)%view(j)%mdbnames(jcol))
        LLabort = LLabort .or. (count_inf > 0 .or. count_nan > 0) ! don't fail for tiny (?)
      endif
    endif
  enddo
  if (LLabort) CALL abortdb('CTXGETDB:dget()', 'Invalid floating point number(s) detected', -1)
endif
IF (LHOOK) CALL DR_HOOK('DGET',1,ZHOOK_HANDLE)
END SUBROUTINE dget

SUBROUTINE iget(dump_name,array, NROWS_array, NCOLS_array)
implicit none
character(len=*), intent(in) :: dump_name
INTEGER(KIND=JPIM), intent(inout)  :: array(:,0:)
INTEGER(KIND=JPIM), intent(out)    :: NROWS_array, NCOLS_array
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IGET',0,ZHOOK_HANDLE)
NROWS_array = ctx(kctxid,it)%view(j)%nrows
NCOLS_array = ctx(kctxid,it)%view(j)%ncols
iret = ODB_get(khandle, &
 & ctx(kctxid,it)%view(j)%name, &
 & array(:,0:NCOLS_array), &
 & NROWS_array, &
 & ncols=NCOLS_array, &
 & poolno=kpoolno, &
 & colget=ctx(kctxid,it)%view(j)%colget) 
ctx(kctxid,it)%view(j)%get_count = ctx(kctxid,it)%view(j)%get_count + 1
CALL update_timestamp(JP_TSTAMP_GET)

#ifndef SGI
if (LLdump) CALL odb_iarray_dump(khandle, dump_name, '(iget)'//ctx(kctxid,it)%view(j)%name, &
 & ctx(kctxid,it)%view(j)%colnames, ctx(kctxid,it)%view(j)%colget, &
 & ctx(kctxid,it)%view(j)%mdbnames, &
 & NCOLS_array, IU_dump, &
 & array, size(array, dim=1), &
 & NROWS_array, NCOLS_array, lbound(array, dim=2)) 
IF (LHOOK) CALL DR_HOOK('IGET',1,ZHOOK_HANDLE)
#endif
END SUBROUTINE iget

SUBROUTINE check_colget()
implicit none
INTEGER(KIND=JPIM) :: incols
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CHECK_COLGET',0,ZHOOK_HANDLE)
if (.not.associated(ctx(kctxid,it)%view(j)%colget)) then
  incols = ctx(kctxid,it)%view(j)%ncols
  allocate(ctx(kctxid,it)%view(j)%colget(1:incols))
  ctx(kctxid,it)%view(j)%colget(:) = .TRUE.
endif
IF (LHOOK) CALL DR_HOOK('CHECK_COLGET',1,ZHOOK_HANDLE)
END SUBROUTINE check_colget

SUBROUTINE check_colput()
implicit none
INTEGER(KIND=JPIM) :: jj, kk, incols
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CHECK_COLPUT',0,ZHOOK_HANDLE)
if (.not.associated(ctx(kctxid,it)%view(j)%colput)) then
  incols = ctx(kctxid,it)%view(j)%ncols
  allocate(ctx(kctxid,it)%view(j)%colput(1:incols))

  ctx(kctxid,it)%view(j)%colput(:) = .FALSE.
  iret = ODB_get_update_info(khandle, ctx(kctxid,it)%view(j)%name, &
   & ctx(kctxid,it)%view(j)%colput) 
  kk = 0
  if (iret == incols) then
    do jj=1,incols
      if (ctx(kctxid,it)%view(j)%colput(jj)) kk = kk + 1 
    enddo
  endif

  if (kk > 0) then
    allocate(ctx(kctxid,it)%view(j)%update_col(kk))
    kk = 0
    do jj=1,incols
      if (ctx(kctxid,it)%view(j)%colput(jj)) then
        kk = kk + 1
        ctx(kctxid,it)%view(j)%update_col(kk) = ctx(kctxid,it)%view(j)%colnames(jj)
      endif
    enddo
  endif

  if (ALL(.NOT.ctx(kctxid,it)%view(j)%colput(:))) then
    ctx(kctxid,it)%view(j)%putdb = .FALSE.
  endif
endif
IF (LHOOK) CALL DR_HOOK('CHECK_COLPUT',1,ZHOOK_HANDLE)
END SUBROUTINE check_colput

SUBROUTINE update_timestamp(k)
implicit none
INTEGER(KIND=JPIM), intent(in) :: k
CALL date_and_time(ctx(kctxid,it)%view(j)%cdate(k),ctx(kctxid,it)%view(j)%ctime(k))
END SUBROUTINE update_timestamp

SUBROUTINE kancel()
implicit none
iret = ODB_cancel(khandle, &
 & ctx(kctxid,it)%view(j)%name, &
 & poolno=kpoolno) 
END SUBROUTINE kancel

SUBROUTINE kolnames()
implicit none
INTEGER(KIND=JPIM) :: iirows, iicols, jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('KOLNAMES',0,ZHOOK_HANDLE)
if (.not.associated(ctx(kctxid,it)%view(j)%colnames)) then
  iret = ODB_getsize(khandle, &
   & ctx(kctxid,it)%view(j)%name, &
   & iirows, iicols) 
  ctx(kctxid,it)%view(j)%ncols = iicols
  allocate(ctx(kctxid,it)%view(j)%colnames(iicols))
  iret = ODB_getnames(khandle, ctx(kctxid,it)%view(j)%name, 'name', &
   & ctx(kctxid,it)%view(j)%colnames(:)) 
  allocate(ctx(kctxid,it)%view(j)%mdbnames(iicols))
  do jj=1,iicols
    CALL cmdb_name(ctx(kctxid,it)%view(j)%colnames(jj),&
     & ctx(kctxid,it)%view(j)%mdbnames(jj), iret) 
    if (iret < 0) ctx(kctxid,it)%view(j)%mdbnames(jj) = 'MDBxxxxx'
  enddo
endif
CALL check_colget()
CALL check_colput()
IF (LHOOK) CALL DR_HOOK('KOLNAMES',1,ZHOOK_HANDLE)
END SUBROUTINE kolnames

SUBROUTINE check_ints(array, NROWS_array, NCOLS_array, jv, chstr)
implicit none
REAL(KIND=JPRB), intent(in) :: array(:,0:)
INTEGER(KIND=JPIM), intent(in) :: NROWS_array, NCOLS_array, jv
character(len=*), intent(in) :: chstr
INTEGER(KIND=JPIM) :: jcol, flag(0), count_low, count_high
INTEGER(KIND=JPIM), parameter :: test_unsigned_only = 0
logical :: LLabort
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CHECK_INTS',0,ZHOOK_HANDLE)
LLabort = .FALSE.
if (NROWS_array > 0) then
  do jcol=1,NCOLS_array
    CALL odb_intcheck(array(1,jcol), NROWS_array, &
     & test_unsigned_only, flag, size(flag), &
     & count_low, count_high) 
    if (count_low > 0 .or. count_high > 0) then
      write(0,*)'CTXGETDB: Invalid integer(s) detected in retr='//&
       & trim(ctx(kctxid,it)%retrieval)//&
       & ', view='//trim(ctx(kctxid,it)%view(jv)%name)//&
       & ', '//trim(chstr)// &
       & ': jcol#, kpoolno, it, count_low, count_high =', &
       & jcol,  kpoolno, it, count_low, count_high 
      write(0,*)'          DDL-variable name='//trim(ctx(kctxid,it)%view(jv)%colnames(jcol))
      write(0,*)'          MDB-variable name='//trim(ctx(kctxid,it)%view(jv)%mdbnames(jcol))
      LLabort = LLabort .or. (count_low > 0 .or. count_high > 0)
    endif
  enddo
endif
if (LLabort) CALL abortdb('CTXGETDB:check_ints()', 'Invalid integer(s) detected', -1)
IF (LHOOK) CALL DR_HOOK('CHECK_INTS',1,ZHOOK_HANDLE)
END SUBROUTINE check_ints

END SUBROUTINE ctxgetdb
