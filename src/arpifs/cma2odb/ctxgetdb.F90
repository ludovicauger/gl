#ifdef RS6K
@PROCESS NOEXTCHK
#endif
!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE ctxgetdb(khandle, kctxid, cdhook, &
 & LDexecv, kexecv, &
 & kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
 & khdr_min, khdr_max, kall, kpes, &
 & kretcode, &
 & kset_v, ktslot_v, kpoolno_v, kobstype_v, kcodetype_v, ksensor_v, &
 & ksonde_type, kang_min, kang_max)

!
!--- Please note: The use of "kpoolno_v" is not yet implemented
!                 When implemented, it should NOT be related to $kpoolno_v,
!                 but to temporary set/reset of the poolmask (SS/23-Jan-2007)
!

#ifdef NAG
use f90_unix_io, only: flush
#endif

<<<<<<< HEAD:src/odb/cma2odb/ctxgetdb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPIB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD     ,JPIB
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/ctxgetdb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE yomdb
USE context
USE yomvar, only : NUPTRA
USE yomlun, only : NULOUT, NULERR
USE odb_module

implicit none

#include "abortdb.intfb.h"
#include "mapvardb.intfb.h"
#include "addviewdb.intfb.h"

#include "rlnkdb2.h"
#include "rlnkdb.h"

character(len=*), intent(in)  :: cdhook ! trim()'med
INTEGER(KIND=JPIM), intent(in)  :: kexecv
logical  , intent(in)  :: LDexecv(kexecv)
INTEGER(KIND=JPIM), intent(in)  :: khandle, kctxid
INTEGER(KIND=JPIM), intent(in)  :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in)  :: khdr_min, khdr_max, kall, kpes
INTEGER(KIND=JPIM), intent(out) :: kretcode
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: kset_v(:), ktslot_v(:), kpoolno_v(:), kobstype_v(:), kcodetype_v(:), ksensor_v(:)
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: ksonde_type
REAL(KIND=JPRD), intent(in),OPTIONAL :: kang_min, kang_max

INTEGER(KIND=JPIM) :: j, jloop, jref, imaxview, ireplicate_PE, ich, imaster, ighost
INTEGER(KIND=JPIM) :: inumview, irows, icols,icase, ira, iret, ipa, istart_col
INTEGER(KIND=JPIM), parameter :: jpnumvar = 8 + JPMAX_IN_VECTOR + 1 ! JPMAX_IN_VECTOR --> see module/context.F90
INTEGER(KIND=JPIM) :: inumvar, ioff
character(len=maxvarlen), save :: CL_setvars(jpnumvar)
REAL(KIND=JPRD) :: zvalues(jpnumvar)
INTEGER(KIND=JPIM) :: idxvar(jpnumvar)
logical :: LLempty, LLcreate_mbodyjobs
character(len=32) ::  cldbname
INTEGER(KIND=JPIM) :: jpool, numpools, maxrows, maxcols, iproc
logical, save :: first_time = .TRUE.
logical, save :: LLP = .false.
INTEGER(KIND=JPIM), save :: IU = 6
INTEGER(KIND=JPIM), save :: IU_MDB = -1
INTEGER(KIND=JPIM), save :: only_active_MDBs = 1
INTEGER(KIND=JPIM), parameter :: IU_dump = 6
INTEGER(KIND=JPIM) :: ilen, JOBS, JBODY
logical, save :: LLdump = .FALSE.
character(len=10) ::  env
logical :: LLtranslator
character(len=256) ::  clinfo
character(len=512) :: clskipenv
INTEGER(KIND=JPIB) :: iskipidx, iskiplen
#ifndef SGI
INTEGER(KIND=JPIB), external :: loc_addr
#endif
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"
      
9    FORMAT(1X,'ARRAY   ',A10,' addr=0x',z16.16,' ALLOCATED ',8I10)
10   FORMAT(1X,'POINTER ',A10,' addr=0x',z16.16,' ALLOCATED ',8I10)

IF (LHOOK) CALL DR_HOOK(cdhook,0,ZHOOK_HANDLE)
kretcode = 0
LLcreate_mbodyjobs = .FALSE.

!== First time stuff

if (first_time) then ! outer
!$ CALL OML_SET_LOCK()
!$OMP FLUSH(first_time)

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

!== Define all possible SET-variables

  CL_setvars(1) = '$kset'
  CL_setvars(2) = '$tslot'
  CL_setvars(3) = '$obstype'
  CL_setvars(4) = '$codetype'
  CL_setvars(5) = '$sensor'
  CL_setvars(6) = '$hdr_min'
  CL_setvars(7) = '$hdr_max'
  CL_setvars(8) = '$all'
  CL_setvars(9) = '$kset_v'
  CL_setvars(10) = '$ktslot_v'
  CL_setvars(11) = '$kobstype_v'
  CL_setvars(12) = '$kcodetype_v'
  CL_setvars(13) = '$ksensor_v'
  CL_setvars(14) = '$sonde_type'
  CL_setvars(15) = '$kang_min'
  CL_setvars(16) = '$kang_max'

  first_time = .FALSE.
!$OMP FLUSH(first_time)
 endif

!$ CALL OML_UNSET_LOCK()
endif ! if (first_time) then ! outer

if (LLP) write(IU,*) 'CTXGETDB: retrieval="'//trim(ctx(kctxid,it)%retrieval)//'" '// &
 & 'kset, ktslot, kpoolno, kobstype, kcodetype, ksensor=', &
 & kset, ktslot, kpoolno, kobstype, kcodetype, ksensor 
if (LLP) call flush(IU)

if (.not.allocated(ctx)) then
  CALL abortdb('CTXGETDB','Context processing not initialized',NMAXCTX_ALLOC)
endif

!== Check context id

if (kctxid < 1 .or. kctxid > NMAXCTX) then
  CALL abortdb('CTXGETDB', 'Context id out of range', kctxid)
endif


!== Get max no. of views for this context (retrieval)
!   and CALL addviewdb() if not yet activated

clskipenv = ''
CALL cODB_getenv('ODB_CCMA_SKIP_VIEW', clskipenv)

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


    ! skip views from ODB_CCMA_SKIP_VIEW
    iskipidx = index (clskipenv, trim (ctx(kctxid,it)%view(j)%name))
    if (iskipidx > 0) then
      iskiplen = len (trim (ctx(kctxid,it)%view(j)%name))
      if ((clskipenv(iskipidx+iskiplen:iskipidx+iskiplen) == ' ') .or. &
          (clskipenv(iskipidx+iskiplen:iskipidx+iskiplen) == ',')) then
        ctx(kctxid,it)%view(j)%execute = .false.
        cycle
      endif
    endif

    if (ctx(kctxid,it)%view(j)%execute) then
      CALL addviewdb(cldbname, ctx(kctxid,it)%view(j)%name, &
           & ctx(kctxid,it)%view(j)%addview_abort, .FALSE., it, iret)
      ctx(kctxid,it)%view(j)%handle = iret
      CALL update_timestamp(JP_TSTAMP_ADDVIEW)
      if (iret < 0) then ! Due to fault tolerant ODB_addview()
        ! Note: We can get here only if ctx(kctxid,it)%view(j)%addview_abort is .FALSE.
        ctx(kctxid,it)%view(j)%execute = .FALSE. ! Don't bother executing this SQL
      else
        CALL kolnames()
      endif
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

ioff = 0

ioff = ioff + 1
CALL fodb_unregister_in_vector(ctx(kctxid,it)%addr(ioff))
if (present(kset_v)) then
  if (size(kset_v) > 0) then
    inumvar = inumvar + 1
    idxvar(inumvar) = 8 + ioff ! Index to CL_setvars, where '$kset_v' is situated
    CALL fodb_register_in_vector(kset_v, size(kset_v), 1, ctx(kctxid,it)%addr(ioff))
    zvalues(inumvar) = ctx(kctxid,it)%addr(ioff)
  endif
endif

ioff = ioff + 1
CALL fodb_unregister_in_vector(ctx(kctxid,it)%addr(ioff))
if (present(ktslot_v)) then
  if (size(ktslot_v) > 0) then
    inumvar = inumvar + 1
    idxvar(inumvar) = 8 + ioff ! Index to CL_setvars, where '$ktslot_v' is situated
    CALL fodb_register_in_vector(ktslot_v, size(ktslot_v), 1, ctx(kctxid,it)%addr(ioff))
    zvalues(inumvar) = ctx(kctxid,it)%addr(ioff)
  endif
endif

ioff = ioff + 1
CALL fodb_unregister_in_vector(ctx(kctxid,it)%addr(ioff))
if (present(kobstype_v)) then
  if (size(kobstype_v) > 0) then
    inumvar = inumvar + 1
    idxvar(inumvar) = 8 + ioff ! Index to CL_setvars, where '$kobstype_v' is situated
    CALL fodb_register_in_vector(kobstype_v, size(kobstype_v), 1, ctx(kctxid,it)%addr(ioff))
    zvalues(inumvar) = ctx(kctxid,it)%addr(ioff)
  endif
endif

ioff = ioff + 1
CALL fodb_unregister_in_vector(ctx(kctxid,it)%addr(ioff))
if (present(kcodetype_v)) then
  if (size(kcodetype_v) > 0) then
    inumvar = inumvar + 1
    idxvar(inumvar) = 8 + ioff ! Index to CL_setvars, where '$kcodetype_v' is situated
    CALL fodb_register_in_vector(kcodetype_v, size(kcodetype_v), 1, ctx(kctxid,it)%addr(ioff))
    zvalues(inumvar) = ctx(kctxid,it)%addr(ioff)
  endif
endif

ioff = ioff + 1
CALL fodb_unregister_in_vector(ctx(kctxid,it)%addr(ioff))
if (present(ksensor_v)) then
  if (size(ksensor_v) > 0) then
    inumvar = inumvar + 1
    idxvar(inumvar) = 8 + ioff ! Index to CL_setvars, where '$ksensor_v' is situated
    CALL fodb_register_in_vector(ksensor_v, size(ksensor_v), 1, ctx(kctxid,it)%addr(ioff))
    zvalues(inumvar) = ctx(kctxid,it)%addr(ioff)
  endif
endif

if (present(ksonde_type)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 8 + ioff + 1 ! Index to CL_setvars, where '$sonde_type' is situated
  zvalues(inumvar) = ksonde_type
endif

if (present(kang_min)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 8 + ioff + 2! Index to CL_setvars, where '$kang_min' is situated
  zvalues(inumvar) = kang_min
endif

if (present(kang_max)) then
  inumvar = inumvar + 1
  idxvar(inumvar) = 8 + ioff + 3 ! Index to CL_setvars, where '$kang_max' is situated
  zvalues(inumvar) = kang_max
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
     & replicate_PE=ireplicate_PE, &
     & npes_override=kpes) 
    CALL update_timestamp(JP_TSTAMP_SELECT)
    ctx(kctxid,it)%view(j)%nra   = ira   ! no. of rows allocated
    ctx(kctxid,it)%view(j)%nrows = irows ! no. of rows used (<= ira)
    ctx(kctxid,it)%view(j)%ncols = icols ! no. of columns

!-- Map variables immediately
    CALL mapvardb(kctxid,it,j)

!--- Check if the master view did not contain any rows; triggers immediate return
    if (j == imaster .and. irows == 0 .and. ctx(kctxid,it)%PEvar == ' ') then
      LLempty = .TRUE.
      exit
    endif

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

    case default ! Maybe a ROBAUX-case or some "nutcase" :-)
      if (icase >= JPCASE_ROBAUX(1) .and. icase <= JPCASE_ROBAUX(JPMAX_AUX_CASES)) then
        CALL dget_robaux
      else
        CALL abortdb('CTXGETDB', 'Invalid case to execute', icase)
        goto 9999
      endif

    end select
    if (.not.ctx(kctxid,it)%view(j)%putdb) CALL kancel()
    ctx(kctxid,it)%view(j)%processed = .TRUE.
  endif  ! if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) 
enddo

!== Map variables


do j=1,inumview
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%execute) then
    icols = ctx(kctxid,it)%view(j)%ncols
    CALL mapvardb(kctxid,it,j)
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


!== Create ROBHDR-to-ROBODY -links where applicable


do j=1,inumview
  if (ctx(kctxid,it)%view(j)%ncase /= JPCASE_ROBHDR) cycle ! Current view "j" isn't ROBHDR
  if (LDexecv(j) .and. ctx(kctxid,it)%view(j)%processed) then

!-- The abs("jref") should refer to ctx(kctxid,it)%view(jref) where ROBODY resides
    jref = ctx(kctxid,it)%view(j)%mlnkh2b     ! jref should refer to ROBODY
 
    if (jref /= j .and. jref >= 1 .and. jref <= inumview .and. &
       & MLNK_HDR2BODY(2) /= UNDEFDB_actual) then 

!
!-- More comments added (by SS/4-May-2006) since this is tricky
!
!**   When the value ctx(kctxid,it)%view(j)%mlnkh2b has been set to a POSITIVE
!   value in ctxinitdb.F90, it indicates which view-number (i.e. jref-index) is going to be
!   the "child" to be used to build the link-vector between "parent" (i.e. j-index) and "child".
!     This link-vector is called MLNKH2B and is built correctly only if the following conditions are met:
!
!     (1) parent view has got "body.len" in its SELECT-statement --> MLNK_HDR2BODY(2) /= UNDEFDB_actual
!     (2) all body (and its aligned tables') rows have to be included for each selected hdr-entry 
!         i.e. the WHERE-statement in child-view cannot choose only a subset of body-rows for
!         processing or otherwise link-length based on "body.len" would be incorrect, leading to
!         incorrect MLNKH2B.
!     It is user's responsibility to ensure that #2 is met and body.len is not forgotten from parent-view
!     If not, you must set ctx(kctxid,it)%view(j)%mlnkh2b to a NEGATIVE number (see more below).
!

!-- If "jref" greater than zero, then use LNKDB2() routine for creating MLNKH2B
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_ROBODY) cycle ! "jref" not a ROBODY
      if (.not.ctx(kctxid,it)%view(jref)%processed) cycle     ! ROBODY not processed -> skip this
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
        istart_col = 0   ! ROBHDR has been allocated from 0:icols+ighost
      else
        istart_col = 1   ! ROBHDR has been allocated from 1:icols+ighost
      endif
      ira   = ctx(kctxid,it)%view(j)%nra
      irows = ctx(kctxid,it)%view(j)%nrows
      CALL rlnkdb2(1, &
       & ROBHDR, ira, irows, istart_col, icols+ighost, &
       & MLNK_HDR2BODY(2), MLNKH2B)
      LLcreate_mbodyjobs = ctx(kctxid,it)%view(j)%create_mbodyjobs
!
!-- More comments added (by SS/4-May-2006) since this is tricky
!
!**   When the value ctx(kctxid,it)%view(j)%mlnkh2b has been set to a NEGATIVE
!   value in ctxinitdb.F90, its abs()-value indicates which view-number (i.e. abs(jref)-index) 
!   is going to be the "child" to be used to build the link-vector between "parent" (i.e. j-index) and "child".
!     This link-vector is called MLNKH2B and is built correctly only if the following conditions are met:
!
!     (1) both parent and child views have to have seqno@hdr (preferably) as a first entry
!         (anyway, it has to be the SAME entry on both views) --> MDBONM /= UNDEFDB_actual
!     (2) unlike the case with  POSITIVE ctx(kctxid,it)%view(j)%mlnkh2b earlier,
!         the WHERE-statement in child-view can indeed have restrictions/filters for selecting
!         only a subset of body (or its aligned tables') rows.
!
!     Here it is user's responsibility to ensure that seqno@hdr are present on both views
!     and at the same location from SELECT-token.
!
!     This method is more general than the POSITIVE one, but is more expensive in terms of
!     computational cost (both SQL-querying of body and creation MLNKH2B takes longer).
!     
!     Please note that it does not matter if you have body.len included in the parent-view;
!     it might only be confusing, if you have, though.
! 

    ELSEIF (jref /= -j .and. jref >= -inumview .and. jref <= -1 .and. &
       & MDBONM /= UNDEFDB_actual) then 
!-- If "jref" less than zero, then use LNKDB() routine
      jref = abs(jref)
      if (ctx(kctxid,it)%view(jref)%ncase /= JPCASE_ROBODY) cycle ! "jref" not a ROBODY
      if (.not.ctx(kctxid,it)%view(jref)%processed) cycle     ! ROBODY not processed -> skip this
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
      CALL rlnkdb(ROBHDR(1:,MDBONM), ipa, ROBODY(1:,MDBONM), ich, MLNKH2B, iret)
      LLcreate_mbodyjobs = ctx(kctxid,it)%view(j)%create_mbodyjobs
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


if (LLcreate_mbodyjobs) then
  ilen = size(MLNKH2B)
  ilen = MLNKH2B(ilen) - 1
  allocate(MBODYJOBS(ilen))
  DO JOBS=1,size(MLNKH2B)-1
    DO JBODY=MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      MBODYJOBS(JBODY) = JOBS
    ENDDO
  ENDDO
endif


!== Common exit path


9999 continue

if (LLP) call flush(IU)
IF (LHOOK) CALL DR_HOOK(cdhook,1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE dget(dump_name, array, NROWS_array, NCOLS_array)
implicit none
character(len=*), intent(in) :: dump_name
REAL(KIND=JPRD), intent(inout)     :: array(:,0:)
INTEGER(KIND=JPIM), intent(out)    :: NROWS_array, NCOLS_array
INTEGER(KIND=JPIM) :: jcol, flag(0), count_inf, count_tiny, count_nan
logical :: LLabort
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DGET>'//cdhook,0,ZHOOK_HANDLE)
NROWS_array = ctx(kctxid,it)%view(j)%nrows
NCOLS_array = ctx(kctxid,it)%view(j)%ncols
iret = ODB_get(khandle, &
 & ctx(kctxid,it)%view(j)%name, &
 & array(:,0:NCOLS_array), &
 & nrows=NROWS_array, &
 & ncols=NCOLS_array, &
 & poolno=kpoolno, &
 & colget=ctx(kctxid,it)%view(j)%colget) 
if (j == imaster) kretcode = NROWS_array ! ctxgetdb return code updated to accomodate 'SELECT DISTINCT' f.ex.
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
IF (LHOOK) CALL DR_HOOK('DGET>'//cdhook,1,ZHOOK_HANDLE)
END SUBROUTINE dget

SUBROUTINE check_colget()
implicit none
INTEGER(KIND=JPIM) :: incols
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CHECK_COLGET>'//cdhook,0,ZHOOK_HANDLE)
if (.not.associated(ctx(kctxid,it)%view(j)%colget)) then
  incols = ctx(kctxid,it)%view(j)%ncols
  allocate(ctx(kctxid,it)%view(j)%colget(1:incols))
  ctx(kctxid,it)%view(j)%colget(:) = .TRUE.
endif
IF (LHOOK) CALL DR_HOOK('CHECK_COLGET>'//cdhook,1,ZHOOK_HANDLE)
END SUBROUTINE check_colget

SUBROUTINE check_colput()
implicit none
INTEGER(KIND=JPIM) :: jj, kk, incols
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CHECK_COLPUT>'//cdhook,0,ZHOOK_HANDLE)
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
IF (LHOOK) CALL DR_HOOK('CHECK_COLPUT>'//cdhook,1,ZHOOK_HANDLE)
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
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('KOLNAMES>'//cdhook,0,ZHOOK_HANDLE)
if (.not.associated(ctx(kctxid,it)%view(j)%colnames)) then
  iret = ODB_getsize(khandle, &
   & ctx(kctxid,it)%view(j)%name, &
   & iirows, iicols) 
  ctx(kctxid,it)%view(j)%ncols = iicols
  allocate(ctx(kctxid,it)%view(j)%colnames(iicols))
  iret = ODB_getnames(khandle, ctx(kctxid,it)%view(j)%name, 'name', &
   & ctx(kctxid,it)%view(j)%colnames(:)) 
  allocate(ctx(kctxid,it)%view(j)%mdbnames(iicols))
  allocate(ctx(kctxid,it)%view(j)%mdbaddr(iicols))
  do jj=1,iicols
    CALL cmdb_name(ctx(kctxid,it)%view(j)%colnames(jj),&
     & ctx(kctxid,it)%view(j)%mdbnames(jj), iret) 
    if (iret < 0) then
      ctx(kctxid,it)%view(j)%mdbnames(jj) = 'MDBxxxxx'
      ctx(kctxid,it)%view(j)%mdbaddr(jj) = 0 ! Null-address => used to cause SIGSEGV ...
    else
      CALL cmdb_addr(ctx(kctxid,it)%view(j)%colnames(jj),&
       & ctx(kctxid,it)%view(j)%mdbaddr(jj), it, iret) ! Now ready for cmdb_vecset()
    endif
  enddo
endif
CALL check_colget()
CALL check_colput()
IF (LHOOK) CALL DR_HOOK('KOLNAMES>'//cdhook,1,ZHOOK_HANDLE)
END SUBROUTINE kolnames

SUBROUTINE dget_robaux
implicit none
CHARACTER(LEN=1), parameter :: CLnumba(JPMAX_AUX_CASES) = (/'1','2','3','4','5'/)
INTEGER(KIND=JPIM) :: iicase

8    FORMAT(1X,'ARRAY   ',A,I10,') addr=0x',z16.16,' ALLOCATED ',8I10)
iicase = icase - JPCASE_ROBAUX(1) + 1
if (associated(ROBAUX(iicase))) then
   deallocate(ROBAUX(iicase))
   nullify(ROBAUX(iicase))
endif
allocate(ROBAUX(iicase)(irows,0:icols+ighost))
#ifndef SGI
IF(LLP)WRITE(IU,8) 'ROBAUX',iicase, &
     & loc_addr(ROBAUX(iicase)), &
     & SIZE(ROBAUX(iicase)),SHAPE(ROBAUX(iicase))
if (LLP) call flush(IU)
#endif
CALL dget('dget() ROBAUX('//CLnumba(iicase)//')', &
     & ROBAUX(iicase), &
     & NROWS_ROBAUX(iicase), &
     & NCOLS_ROBAUX(iicase))
END SUBROUTINE dget_robaux

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE ctxgetdb
