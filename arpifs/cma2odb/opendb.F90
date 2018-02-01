SUBROUTINE opendb(cdname, cdstat, kinfo, kinfolen)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE yomdb
USE odbmp, only : ODBMP_myproc
USE odb, only : ODB_open, ODB_init
USE odbutil, only : ODB_getval
USE yomlun, only : NULOUT
USE odbshared, only : dummy_load
USE PARCMA, ONLY : JPMXUP
USE yomvar, only : NUPTRA
USE context, only : mctx_debug_proc
implicit none

#include "abortdb.intfb.h"
#include "setactivedb.intfb.h"
#include "initmdb.intfb.h"
#include "ctxinitdb.intfb.h"
#include "loaddb.intfb.h"

INTEGER(KIND=JPIM)    , intent(in)    :: kinfolen
INTEGER(KIND=JPIM)    , intent(inout) :: kinfo(kinfolen)
character(len=*), intent(in) :: cdname
character(len=*), intent(in) :: cdstat
character(len=len(cdname)) :: CLname
character(len=len(cdname)+len(cdstat)+9) clhook
INTEGER(KIND=JPIM) :: ilen_clhook
INTEGER(KIND=JPIM) :: j, jj, jjj, inpools, ihandle, irc, idebug, iopenload
INTEGER(KIND=JPIM), parameter :: jpdef_debug = 0 ! Default debugging : 0=OFF, 1=ON
INTEGER(KIND=JPIM), parameter :: jpdef_openload = 0 ! Default for load WHOLE database upon OPENDB
INTEGER(KIND=JPIM), external :: isopendb
INTEGER(KIND=JPIM) :: imxupd, imxenkf, imxenda, imxfcdiag
logical :: LLtranslator
logical, save :: first_time = .TRUE.
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "inumtdef.h"

IF (LHOOK) CLHOOK = 'OPENDB('//trim(cdname)//','//trim(cdstat)//')'
IF (LHOOK) ilen_clhook = len_trim(CLHOOK)
IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),0,ZHOOK_HANDLE)

if (.not.allocated(nactivedb)) then
  allocate(nactivedb(inumt))
  nactivedb(:) = 0
endif

if (.not.allocated(cactivedb)) then
  allocate(cactivedb(inumt))
  cactivedb(:) = ' '
endif

LLtranslator = (NUPTRA == -9999) ! Set to this number in odbtools.F90 to indicate a kind of translator

imxupd = JPMXUP

inpools = 0
if (kinfolen >= 1) then
  if (kinfo(1) > 0) inpools = kinfo(1)
endif

if (NUMSIMDB < JPMAXSIMDB) then
  j = isopendb(cdname)
  if (j > 0) then
    if (CSTATUSDB(j) /= cdstat) then
      CALL abortdb('OPENDB',&
       & 'Conflicting open status with already opened DB "'//&
       & trim(cdname)//'"', j) 
    endif
    inpools = NPOOLSDB(j)
  else
    CLname = cdname
    irc = ODB_init()
    ihandle = ODB_open(dbname=CLname, status=cdstat, npools=inpools)
!   call getmemstat(0,'In OPENDB after ODB_open() of '//trim(CLname))
    LOOP: do j=1,JPMAXSIMDB
      if (NHANDLEDB(j) <= 0) then
        NHANDLEDB(j) = ihandle
        COPENDB(j) = cdname
        CSTATUSDB(j) = cdstat
        NPOOLSDB(j) = inpools
        NUMSIMDB = NUMSIMDB + 1
        exit LOOP
      endif
    enddo LOOP
  endif
  CALL setactivedb(cdname, LDall=.TRUE.)
  if (kinfolen >= 1) kinfo(1) = inpools
  if (kinfolen >= 2) kinfo(2) = ODB_getval(ihandle, '$nmxupd')
else
  CALL abortdb('OPENDB',&
   & 'Max. no. of opened DBs exceeded for "'//&
   & trim(cdname)//'"',JPMAXSIMDB) 
endif

CALL util_igetenv('ODB_DEBUG', jpdef_debug, idebug)
L_debug = (idebug == -1 .or. idebug == ODBMP_myproc)

imxupd = ODB_getval(ihandle, '$nmxupd')
imxenkf = ODB_getval(ihandle, '$nmxenkf')
imxenda = ODB_getval(ihandle, '$nmxenda')
imxfcdiag = ODB_getval(ihandle, '$nmxfcdiag')
if (.not.ALLOCATED(o_)) then
  if (ODBMP_myproc==1) WRITE(0,*) it,': Allocating OpenMP-related o_(1:inumt)-structure with inumt =',inumt
  allocate(o_(inumt))
  o_(:)%cactiveretr = ' '
  o_(:)%lactiveretr = .FALSE.
  o_(:)%allocated_satpred = .FALSE.
  o_(:)%nrows_robhdr = 0
  o_(:)%ncols_robhdr = 0
  o_(:)%nrows_satpred = 0
  o_(:)%ncols_satpred = 0
  o_(:)%nrows_satbody = 0
  o_(:)%ncols_satbody = 0
  o_(:)%nrows_sathdr = 0
  o_(:)%ncols_sathdr = 0
  o_(:)%nrows_robody = 0
  o_(:)%ncols_robody = 0
  o_(:)%nrows_robsu = 0
  o_(:)%ncols_robsu = 0
  o_(:)%nrows_robddr = 0
  o_(:)%ncols_robddr = 0
  do jjj=1,JPMAX_AUX_CASES
    o_(:)%nrows_robaux(jjj) = 0
    o_(:)%ncols_robaux(jjj) = 0
  end do
  do jj=1,inumt
    nullify(o_(jj)%robhdr)
    nullify(o_(jj)%satpred)
    nullify(o_(jj)%satbody)
    nullify(o_(jj)%sathdr)
    nullify(o_(jj)%robody)
    nullify(o_(jj)%robsu)
    nullify(o_(jj)%robddr)
    nullify(o_(jj)%mlnkh2b)
    nullify(o_(jj)%mbodyjobs)
    do jjj=1,JPMAX_AUX_CASES
      nullify(o_(jj)%iml(jjj)%robaux)
    enddo
  enddo
endif
IF (L_debug) THEN
  WRITE(0,*)ODBMP_myproc,it,': size(o_),shape(o_)=',size(o_),shape(o_)
ENDIF

if (first_time) then
!$  CALL OML_INIT_LOCK()
  CALL util_igetenv('ODB_CTX_DEBUG', 0, mctx_debug_proc)
  if (imxupd < 1) imxupd = JPMXUP
  imxupd = MIN(imxupd,JPMXUP)
  CALL INITMDB(imxupd, imxenkf, imxenda, imxfcdiag)
  first_time = .FALSE.
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,*) ODBMP_myproc, &
   & ': OPENDB(db='//trim(cdname)//', open mode='//trim(cdstat), &
   & ', handle=',NHANDLEDB(NACTIVEDB),', activedb#=',NACTIVEDB,')' 
endif

IF (L_debug) THEN
  WRITE(0,*)'OPENDB("'//trim(cdname)//'") --> ',NACTIVEDB
ENDIF

CALL CTXINITDB(cdname, ' ', 0, imxupd, imxenkf, imxenda, imxfcdiag)

if (L_debug) CALL codb_print_vars(1, 'OPENDB("'//trim(cdname)//'")')

if (LLtranslator) then
  if (NULOUT /= 20) NULOUT = 0
endif

if (cdstat == 'OLD' .or. cdstat == 'READONLY' .or. cdstat == 'UNKNOWN') then
  CALL util_igetenv('ODB_OPENLOAD_'//trim(cdname), jpdef_openload, iopenload)
  if (iopenload == 1) CALL loaddb(-1)
endif

IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "inumtdef_undef.h"

END SUBROUTINE opendb
