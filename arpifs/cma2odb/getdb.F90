!OPTIONS NODEBUG
SUBROUTINE getdb(cdretr, kversion, kret, &
                 kinfo, kinfolen, &
                 kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
                 kset_v, ktslot_v, kpoolno_v, kobstype_v, kcodetype_v, ksensor_v, &
                 ksonde_type, kang_min, kang_max)

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE context, only : ctx
USE yomdb
USE odbshared, only : db_trace
USE YOMCOCTP, only : NSATEM, NALLSKY, NSSMI, NSCATT, NSATOB, NLIMB, NGTHRB, &
 & NSTRESAT, NLRAD, NRADAR,  NTEMP, NPILOT, NSYNOP, NDRIBU, NDWLPCD, &
 & NAIREP,   NSMOS, NTCWC,   NGBRAD, NGPSRO, NLIDAR, NRAINGG
USE yomct0 , only : LSCREEN, NCONF
USE odbutil, only : ODB_getval
USE odbmp, only : ODBMP_myproc
USE odbshared, ONLY : UNDEFDB_actual
USE context, only : mctx_debug_proc
USE odbsort  , ONLY : keysort

implicit none

#include "getactivedb.func.h"

#include "abortdb.intfb.h"
#include "ctxinitdb.intfb.h"
#include "ctxgetdb.intfb.h"
#include "unsetpoolmaskdb.intfb.h"
#include "setpoolmaskdb.intfb.h"

#include "rlnkdb.h"
#include "append_num.h"

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
INTEGER(KIND=JPIM)         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: kset_v(:), ktslot_v(:), kpoolno_v(:), kobstype_v(:), kcodetype_v(:), ksensor_v(:)
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: ksonde_type
REAL(KIND=JPRD), intent(in),OPTIONAL :: kang_min, kang_max

logical :: LLexecv(JPMAXSIMVIEWS)
logical :: LLobsort, LLobsdist, LLtarget_is_ECMA, LLskipthis, LLgetactive
logical :: LLobs_boxes, LLmkglobstab, LLsetup_tovscv
logical :: LLhop, LLhoptl, LLhopad, LLhretr, LLhopxx, LLSUFGER
logical :: LLRAD1C, LLSATEM, LLSATOB, LLRESAT, LLLRAD, LLSSMI, LLRADAR, LLGPSRO, LLSMOS, &
        &  LLGBRAD, LLTEMP, LLALLSKY, LLRAINGG
logical :: LLTCWV, LLCONV
logical :: LLaeolusL2Bp, LLSCATT
logical :: LLminim, LLtraj
character(len=80) ::  clinfo
character(len=len(cdretr)+20) clhook
INTEGER(KIND=JPIM) :: ilen_clhook
INTEGER(KIND=JPIM) :: iexecv, ihandle, itmp, lenretr, imxupd, imxenkf, imxenda, imxfcdiag
INTEGER(KIND=JPIM) :: infotrace(10), iobstype, icodetype, isensor
INTEGER(KIND=JPIM) :: rc, idctx, ihdr_min, ihdr_max, iall, ipes, ilink
INTEGER(KIND=JPIM) :: iset, itslot, ifailmsg
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"

ilen_clhook = len(clhook)
IF (LHOOK) CALL APPEND_NUM(CLHOOK, 'GETDB:'//trim(cdretr), kversion, &
                          &cdelim=',', kdoutlen=ilen_clhook)
IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),0,ZHOOK_HANDLE)

ihandle = getactivedb()

idctx = -1

lenretr = len(cdretr)

iset = kset
if (iset == MDIDB) iset = -1
itslot = ktslot
if (itslot == MDIDB) itslot = -1
iobstype = kobstype
if (iobstype == MDIDB) iobstype = -1
icodetype = kcodetype
if (icodetype == MDIDB) icodetype = -1
isensor = ksensor
if (isensor == MDIDB) isensor = -1

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
! on NEC platforms the length on stderr cannot exceed 132 characters
! therefore stdout is used (after all this is just for debugging)
! if this is not convenient to any other platforms a cpp macro could be used.
! write(0,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a)') &
  write(6,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a)') &
   & ODBMP_myproc, &
   & '> GETDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', tslot=',itslot,', poolno=',kpoolno, &
   & ', obstype=',iobstype,', codetype=',icodetype, &
   & ', sensor=',isensor,')'
  call flush(6)
endif

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  infotrace(3) = kset
  infotrace(4) = ktslot
  infotrace(5) = kpoolno
  infotrace(6) = iobstype
  infotrace(7) = icodetype
  infotrace(8) = isensor
  clinfo = 'GETDB('//trim(cdretr)//')'
  CALL codb_trace(ihandle,1,clinfo,infotrace,8)
endif

if (LACTIVERETR) then
  CALL abortdb('GETDB', &
   & 'Another retrieval "'//trim(CACTIVERETR)// &
   & '" already active while trying to process retrieval "'//&
   & trim(cdretr)//'"; kset in retcode',kset)
endif

!$ CALL OML_SET_LOCK

!-- Get context id for the current (database,retrieval,version)-triplet
ifailmsg = 0
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, ifailmsg, rc)

!-- Bail out from the first failure and try delayed initialization
if (rc < 0) then
  imxupd = ODB_getval(ihandle, '$nmxupd')
  imxenkf = ODB_getval(ihandle, '$nmxenkf')
  imxenda = ODB_getval(ihandle, '$nmxenda')
  imxfcdiag = ODB_getval(ihandle, '$nmxfcdiag')
  CALL ctxinitdb(COPENDB(NACTIVEDB), cdretr, kversion, imxupd, imxenkf, imxenda, imxfcdiag)
  ifailmsg = 1
  CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, ifailmsg, rc)
endif

if (rc < 0) then
  write(0,*)'*** Error in GETDB: Failed to obtain context id : rc =',rc
  write(0,*)'    Retr="'//trim(cdretr)//'", DB="'//trim(COPENDB(NACTIVEDB))//&
      '", kversion=',kversion
  CALL abortdb('GETDB', &
   & 'retrieval="'//trim(cdretr)//'",'// &
   & 'database="'//trim(COPENDB(NACTIVEDB))//'"', &
   & kversion)
endif

!$ CALL OML_UNSET_LOCK

!-- The following may still evolve ...
!   Active only if ODB_POOLMASKING set to 1 (by default 0)

CALL setpoolmaskdb(ihandle, idctx, &
 ! We want to use the poolmask-view, version#1, where the tslot is NOT present
 ! since this is cheaper to manage
 & 1, &
 & trim(cdretr), kversion, &
 & -1, iobstype, icodetype, isensor,  &! Note: -1 ==> any tslot
 & -1, -1, -1)  ! We don't care about (subtype, bufrtype, satinst) for now

kret = 0

iexecv = ctx(idctx,it)%numview
LLexecv(:) = .FALSE.
LLexecv(1:iexecv) = .TRUE. ! Reasonable defaults

LLminim = (NCONF == 131)
LLtraj  = (NCONF ==   1)

ihdr_min = 0
ihdr_max = 0

if (kinfolen >= 2 .and. lenretr >= 2) then
  if (cdretr(1:2) == 'A_') then ! Don't remember this ; something obsolete from the past ?
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

if (kinfolen >= 2 .and. lenretr >= 8) then
  if (cdretr(1:8) == 'MATCHUP_') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

if (kinfolen >= 2 .and. lenretr >= 11) then
  if (cdretr(1:11) == 'MATCHUPSINK') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

iall = MDIDB
if (kinfolen >= 2 .and. lenretr >= 6) then
  if (cdretr(1:6) == 'MWAVE_') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
    if(kinfolen > 2)then
      iall     = kinfo(3)
    endif
  endif
endif

if (kinfolen >= 2 .and. lenretr >= 6) then
  if (cdretr(1:6) == 'GBRAD_') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

if (kinfolen >= 2 .and. lenretr >= 7) then
  if (cdretr(1:7) == 'RAINGG_') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

LLtarget_is_ECMA = .FALSE.
LLobsort = .FALSE.
if (kinfolen >= 3 .and. lenretr >= 6) then
  if (cdretr(1:6) == 'OBSORT') then
    LLobsort = .TRUE.
    ihdr_min = kinfo(1)
    iall = kinfo(3)
    LLtarget_is_ECMA = (iall > 1)
  endif
endif

LLgetactive = .FALSE.
if (cdretr(1:9) == 'GETACTIVE') then
    iall = 0
    LLgetactive = .TRUE.
endif


LLobsdist = .FALSE.
if (kinfolen >=2 .and. lenretr >= 7) then
  if (cdretr(1:7) == 'OBSDIST') then
    LLobsdist = .TRUE.
  end if
end if

ipes = 0
if (LLobsort .and. kinfolen >= 4 .and. lenretr >= 6) then
  if (cdretr(1:6) == 'OBSORT') then
    ipes = kinfo(4)
  endif
endif

ilink = 0
if (LLobsdist .and. kinfolen >= 3 .and. lenretr >= 7) then
  if (cdretr(1:7) == 'OBSDIST') then
    ilink    = kinfo(1)
    ipes     = kinfo(2)
    ihdr_min = kinfo(3)
  endif
endif

LLSUFGER     = cdretr == 'SUFGER'
LLhop        = (lenretr == 3 .AND. cdretr == 'HOP')
LLhoptl      = (lenretr == 5 .AND. cdretr == 'HOPTL')
LLhopad      = (lenretr == 5 .AND. cdretr == 'HOPAD')
LLhopxx      = (LLhop .OR. LLhoptl .OR. LLhopad)

if (LLhopxx) then
  LLhretr        = .FALSE.
  LLobs_boxes    = .FALSE.
  LLmkglobstab   = .FALSE.
  LLsetup_tovscv = .FALSE.
else
  LLobs_boxes    = (lenretr ==  9 .AND. cdretr == 'OBS_BOXES')
  LLmkglobstab   = (lenretr == 10 .AND. cdretr == 'MKGLOBSTAB')
  LLsetup_tovscv = (lenretr == 12 .AND. cdretr == 'SETUP_TOVSCV')
  LLhretr        = (LSCREEN .AND. lenretr ==  5 .AND. cdretr == 'HRETR')
endif

LLSATOB = (iobstype == NSATOB)
LLSATEM = (iobstype == NSATEM)
LLALLSKY = (iobstype == NALLSKY)
LLSCATT = (iobstype == NSCATT)
if (LLSATEM) then
  LLRAD1C = (icodetype == NGTHRB)
  LLRESAT  = (icodetype == NSTRESAT)
  LLSSMI  = (icodetype == NSSMI)
  LLSMOS  = (icodetype == NSMOS)
  LLTCWV  = (icodetype == NTCWC)
else if (LLALLSKY) then
  LLRAD1C = .FALSE.
  LLRESAT  = .FALSE.
  LLSSMI  = (icodetype == NSSMI)
  LLSMOS  = .FALSE.
  LLTCWV  = .FALSE.
else
  LLRAD1C = .FALSE.
  LLRESAT  = .FALSE.
  LLSSMI  = .FALSE.
  LLSMOS  = .FALSE.
  LLTCWV  = .FALSE.
endif
LLaeolusL2Bp = (iobstype == NLIDAR .AND. icodetype == NDWLPCD )
LLTEMP = (iobstype == NTEMP )
LLLRAD = (iobstype == NLIMB .AND. icodetype == NLRAD)
LLGPSRO = (iobstype == NLIMB .AND. icodetype == NGPSRO)
LLRADAR = (iobstype == NRADAR)
LLGBRAD = (iobstype == NGBRAD)
LLCONV = (iobstype == NSYNOP .OR. iobstype == NDRIBU .OR. iobstype == NTEMP .OR.  &
                &   iobstype == NPILOT .OR. iobstype == NAIREP )
LLRAINGG = (iobstype == NRAINGG)

LLskipthis = .FALSE.

if (LLSUFGER) CALL preproc_SUFGER

if (LLhopxx) then
  CALL preproc_hopxx()
ELSEIF (LLhretr) then
  CALL preproc_hretr()
endif

!*AFwrite(0,*) 'getdb cdretr = ', cdretr, 'LLskipthis = ', LLskipthis, ' idctx = ', idctx
if (.not. LLskipthis) then

  CALL ctxgetdb(ihandle, idctx, 'CTX'//CLHOOK(1:ilen_clhook), &
   & LLexecv,  iexecv, &
   & kset, ktslot, kpoolno, iobstype, icodetype, isensor, &
   & ihdr_min, ihdr_max, iall, ipes, &
   & kret, &
   & kset_v=kset_v, ktslot_v=ktslot_v, kpoolno_v=kpoolno_v, &
   & kobstype_v=kobstype_v, kcodetype_v=kcodetype_v, ksensor_v=ksensor_v, &
   & ksonde_type=ksonde_type, kang_min=kang_min, kang_max=kang_max)

  if (kinfolen > 0) kinfo(:) = 0

  if (kret > 0) then
    CACTIVERETR = cdretr
    LACTIVERETR = .TRUE.
    IF (LLobsdist .and. ilink==1) then ! ilink = 1 for CCMA in minimization not for ECMA in 1st traj.
!-- Special cases: CCMA ==> CCMA or
!                  ECMA ==> ECMA (redistribute)
      CALL postproc_obsdist()
    elseif (LLhopxx) then
!-- HOP, HOPTL and HOPAD
      CALL postproc_hopxx()
    ELSEIF (LLhretr) then
!-- HRETR called from screening, only.
      CALL postproc_hretr()
    ELSEIF (LLobsort) then
!-- Special cases: ECMA ==> CCMA or
!                  ECMASCR ==> ECMA creation or
!                  ECMA ==> ECMA (update)
      CALL postproc_obsort()
      if ((cdretr /= 'OBSORT').or.(L_canari.and.(cdretr /= 'OBSORTCA'))) then
        itmp = index(cdretr,'_')
        if (itmp > 0) THEN
          CACTIVERETR = '@'//cdretr(itmp+1:)
          LACTIVERETR = .TRUE.
        endif
      endif
    ELSEIF (LLgetactive) then
      CALL postproc_getactive()
      itmp = index(cdretr,'_')
      if (itmp > 0) THEN
        CACTIVERETR = '@'//cdretr(itmp+1:)
        LACTIVERETR = .TRUE.
      endif
    ELSEIF (LLobs_boxes) then
!-- OBS_BOXES only
      CALL postproc_obs_boxes(kret)
    ELSEIF (LLmkglobstab) then
!-- MKGLOBSTAB only : Create MLNKH2B manually (a bit too much for ctxgetdb() !!)
      CALL postproc_mkglobstab(kret)
    ELSEIF (LLsetup_tovscv) then
!-- setup_tovscv only : Create MLNKH2B manually (a bit too much for ctxgetdb() !!)
      CALL postproc_setup_tovscv(kret)
    endif
  endif
endif

if (kret == 0) then
!-- In the following the return code == 0 from ctxgetdb() is not disregarded.
!   This block is executed also regardless of "LLskipthis" value.
!   This is to prevent message passing deadlocks to occur in certain cases,
!   where some other processors may eventually have data, which may subsequently be
!   processed in a global manner.

  if (LLobs_boxes) then
!-- OBS_BOXES only
    CALL postproc_obs_boxes(kret)
  endif

  CALL unsetpoolmaskdb(ihandle, idctx) !... since you may not be always calling PUTDB() ...
endif

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  infotrace(3) = kset
  infotrace(4) = ktslot
  infotrace(5) = kpoolno
  infotrace(6) = iobstype
  infotrace(7) = icodetype
  infotrace(8) = isensor
  infotrace(9) = iexecv
  infotrace(10) = idctx
  clinfo = 'GETDB('//trim(cdretr)//')'
  CALL codb_trace(ihandle,0,clinfo,infotrace,10)
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
! on NEC platforms the length on stderr cannot exceed 132 characters
! therefore stdout is used (after all this is just for debugging)
! if this is not convenient to any other platforms a cpp macro could be used.
!  write(0,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a,i8)') &
  write(6,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a,i8)') &
   & ODBMP_myproc, &
   & '< GETDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', tslot=',itslot,', poolno=',kpoolno, &
   & ', obstype=',iobstype,', codetype=',icodetype, &
   & ', sensor=',isensor,')::retcode=',kret
  call flush(6)
endif

IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),1,ZHOOK_HANDLE)

CONTAINS

!=================== Internal SUBROUTINEs ==========================

SUBROUTINE preproc_hopxx()
implicit none
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_HOPXX',0,ZHOOK_HANDLE)
LLexecv(3:) = .FALSE.
if (LLRAD1C) then
  LLexecv(3) = .TRUE.   ! for 'sat_atovs'
  LLexecv(12) = .TRUE.   ! for 'sathdr_cloud_sink'
  LLexecv(15) = .TRUE.   ! for 'satbody_atovs'
else if (LLSATOB) then
  LLexecv(4) = .TRUE.   ! for 'sat_satob'
else if (LLLRAD) then
  LLexecv(5) = .TRUE.   ! for 'sat_lrad'
else if (LLSSMI) then
  LLexecv(6) = .TRUE.   ! for 'sat_ssmi'
  LLexecv(11) = .TRUE.  ! for 'satbody_ssmi'
else if (LLRADAR) then
  LLexecv(7) = .TRUE.   ! for 'sathrd_radar'
  LLexecv(8) = .TRUE.   ! for 'satbody_radar'
else if (LLRESAT) then
  LLexecv(9) = .TRUE.   ! for 'ak_resat_averaging_kernel'
  LLexecv(10) = .TRUE.   ! for 'get_soe_resat'
else if (LLGBRAD) then
  LLexecv(13) = .TRUE.  ! for 'gbrad_rr'
  LLexecv(14) = .TRUE.  ! for 'gbrad_body_rr'
else if (LLGPSRO) then
  LLexecv(16) = .TRUE.  ! for 'satbody_gpsro'
  LLexecv(17) = .TRUE.  ! for 'sat_gpsro'
else if (LLaeolusL2Bp) then
  LLexecv(18) = .TRUE.  ! for 'sat_aeolus' when CCMA or 'sat_aeolusl2c' when ECMA
else if (LLCONV) then
  LLexecv(19) = .TRUE.  ! for 'conv_hdr'
else if (LLRAINGG) then
  LLexecv(20) = .TRUE.  ! for 'raingg_rr'
  LLexecv(21) = .TRUE.  ! for 'raingg_body_rr'
else if (LLSMOS) then
  LLexecv(22) = .TRUE.  ! for 'sat_smos'
endif
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_HOPXX',1,ZHOOK_HANDLE)
END SUBROUTINE preproc_hopxx

SUBROUTINE preproc_SUFGER()
implicit none
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_SUFGER',0,ZHOOK_HANDLE)
LLexecv(3:) = .FALSE.
if (LLSSMI) then
  LLexecv(3) = .TRUE.   ! for 'sufger_allsky'
  LLexecv(5) = .TRUE.   ! for 'sufger_allsky_body'
else if(LLRAD1C .OR. LLTCWV) THEN
  LLexecv(4) = .TRUE.   ! for 'sufger_sat'
endif
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_SUFGER',1,ZHOOK_HANDLE)
END SUBROUTINE preproc_SUFGER


SUBROUTINE preproc_hretr()
implicit none
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_HRETR',0,ZHOOK_HANDLE)
LLexecv(3:) = .FALSE.
if (LLRAD1C) then
  LLexecv(3) = .TRUE.   ! for 'sathdr_screen_atovs'
  LLexecv(9) = .TRUE.   ! for 'satbody_screen_atovs'
  LLexecv(10) = .TRUE.   ! for 'sathdr_screen_cloud_sink'
else if (LLSATOB) then
  LLexecv(4) = .TRUE.   ! for 'sathdr_screen_satob'
else if (LLRESAT) then
  LLexecv(5) = .TRUE.   ! for 'sathdr_screen_resat'
else if (LLLRAD) then
  LLexecv(6) = .TRUE.   ! for 'sathdr_screen_lrad'
else if (LLRADAR) then
  LLexecv(7) = .TRUE.   ! for 'sathrd_radar'
  LLexecv(8) = .TRUE.   ! for 'satbody_radar'
else if (LLGPSRO) then
  LLexecv(11) = .TRUE.   ! for 'sathdr_screen_gpsro'
else if (LLCONV) then
  LLexecv(12) = .TRUE.   ! for 'robhdr_screen_conv'
endif
IF (LHOOK) CALL DR_HOOK('GETDB:PREPROC_HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE preproc_hretr


SUBROUTINE postproc_hopxx()
implicit none
logical :: LLabort,LLabort_resat
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_HOPXX',0,ZHOOK_HANDLE)
if (LLRAD1C) then
  SATPRED => SATHDR
endif
LLabort = ( NROWS_ROBHDR /= NROWS_SATHDR .and. &
           (LLRAD1C .OR. LLGPSRO))
if (LLabort) CALL abortdb('GETDB(HOPXX)',&
 & 'ROBHDR & SATHDR lengths disagree', kversion)

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_HOPXX',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_hopxx

SUBROUTINE postproc_hretr()
use yomlun, only : NULERR
use yomlun, only : NULERR
implicit none

logical :: LLabort
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_HRETR',0,ZHOOK_HANDLE)
if (LLRAD1C) then
  SATPRED => SATHDR
endif
LLabort = ( ( NROWS_ROBHDR /= NROWS_SATHDR .or.         &
 &            NROWS_ROBODY /= NROWS_SATBODY     ) .and. &
           (LLRAD1C))
if (LLabort) WRITE(NULERR,*) NROWS_ROBHDR, NROWS_SATHDR, NROWS_ROBODY, NROWS_SATBODY
if (LLabort) CALL abortdb('GETDB(HRETR)','ROBHDR & SATHDR or ROBODY & SATBODY lengths disagree', kversion)
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_hretr


SUBROUTINE postproc_obsdist()
implicit none
REAL(KIND=JPRD)              :: ZHOOK_HANDLE
integer(kind=JPIM), allocatable :: hdr_linkoffset(:), index_seqnos(:,:)
integer(kind=JPIM)           :: i, distribid, nb_distribid
integer(kind=JPIM)           :: ikey, iret

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBSDIST',0,ZHOOK_HANDLE)

IF (cdretr == 'OBSDIST_INDEX') then
!*AF  write(0,*) 'In postproc_obsdist for OBSDIST_INDEX computation of hdr links'
! Note: SATHDR now contains the result of the query 'obsort_hdr2body'
  if (NROWS_SATHDR /= NROWS_ROBSU) then
    write(0,*)'Warning *** POSTPROC_OBSDIST NROWS_SATHDR /= NROWS_ROBSU', NROWS_SATHDR, NROWS_ROBSU
  else if (NROWS_SATHDR /= 0) then ! if null then empty for this set of pools
!*AF   write(0,*) 'NROWS_SATHDR = ', NROWS_SATHDR, 'NROWS_ROBSU = ', NROWS_ROBSU
!*AF   write(0,*) 'SATHDR(', i, 'MDB_DISTRIBID_AT_HDR = ', SATHDR(:, MDB_DISTRIBID_AT_HDR)
   nb_distribid = MAXVAL(SATHDR(1:NROWS_SATHDR, MDB_DISTRIBID_AT_HDR))
!*AF   write(0,*) 'There are ', nb_distribid, ' seqnos values in hdr table'
!*AF-15/12/09   allocate(hdr_linkoffset(nb_distribid))
!*AF-15/12/09   hdr_linkoffset(:) = 0
   call alloc_hdr2body(nb_distribid, 0)
   do i=1, nb_distribid
     MLNKH2B(i) = 0
   end do
! compute hdr.offset
   do i=1, NROWS_SATHDR
    distribid = SATHDR(i, MDB_DISTRIBID_AT_HDR)
    SATHDR(i, NCOLS_SATHDR+1) = MLNKH2B(distribid)
!*AF    write(0,*) ' distribid = ', distribid, 'SATHDR(',i,'NCOLS_SATHDR+1', NCOLS_SATHDR+1, ' = ',  MLNKH2B(distribid)
    MLNKH2B(distribid) = MLNKH2B(distribid) + 1
!*AF-15/12/09    SATHDR(i, NCOLS_SATHDR+1) = hdr_linkoffset(distribid)   ! NCOLS_SATHDR+1 i.e. we have one ghost column for SATHDR
!*AF-15/12/09     write(0,*) ' distribid = ', distribid, 'SATHDR(',i,'NCOLS_SATHDR+1', NCOLS_SATHDR+1, ' = ', hdr_linkoffset(distribid)
!*AF-15/12/09     hdr_linkoffset(distribid) = hdr_linkoffset(distribid) + 1
   end do
!*AF-15/12/09    deallocate(hdr_linkoffset)
   ikey = MDBONM + 1 ! because SATHDR starts from 0
   CALL keysort(iret, SATHDR, NROWS_SATHDR, key=ikey) ! sort SATHDR by seqno
   allocate(index_seqnos(NROWS_ROBSU,2))  ! first column is seqno and 2nd column is idx
   do i=1, NROWS_ROBSU
      index_seqnos(i, 1) = ROBSU(i, MDBONM)
   enddo
!  write(0,*) 'index_seqnos = ', MDBONM, NROWS_ROBSU
   index_seqnos(:, 2) = (/ (i, i=1, NROWS_ROBSU) /)
   ikey =  1
   CALL  keysort(iret, index_seqnos, NROWS_ROBSU, key=ikey)
   do i=1, NROWS_ROBSU
!*AF     write(0,*) i, 'ROBSU(index_seqnos(i,2), MLNK_INDEX2HDR(1)) = ', index_seqnos(i,2), &
!*AF     MLNK_INDEX2HDR(1), SATHDR(i, NCOLS_SATHDR+1), 'tslot = ', &
!*AF     ROBSU(index_seqnos(i,2), MDB_TSLOT_AT_INDEX),  'seqno = ',&
!*AF     ROBSU(index_seqnos(i,2), MDBONM), SATHDR(i, MDBONM)
     ROBSU(INT(index_seqnos(i,2)), MLNK_INDEX2HDR(1)) = SATHDR(i, NCOLS_SATHDR+1) ! set offset (changed due to redistribution)

!    ROBSU(JLOOP, MLNK_INDEX2HDR(2)) = <LEAVE UNCHANGED>
   end do
!*AF   write(0,*) 'END of GETDB:POSTPROC_OBSDIST'
   deallocate(index_seqnos)
!*AF-15/12/09   call dealloc_hdr2body()
if (associated(MLNKH2B)) then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif

! ROBSU will be sorted by timeslot and MLNK_INDEX2HDR in putatdb
  end if
!*AFwrite(0,*) 'End of GETDB:POSTPROC_OBSDIST if OBSDIST_INDEX'
END IF
!*AF Free SATHDR
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBSDIST',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_obsdist

SUBROUTINE postproc_obsort()
USE yomdb, ONLY : L_canari
implicit none
INTEGER(KIND=JPIM) :: jloop, ilen, jup
character(len=20) ::  cla
CHARACTER (LEN = 9) ::  maxobsort
logical LLsafe
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBSORT',0,ZHOOK_HANDLE)
if (.not.L_canari) then
  maxobsort = 'OBSORT_'
else
  maxobsort = 'OBSORTCA_'
endif

cla = ' '
if (lenretr >= 10) then
   if (cdretr(1:10) == 'OBSORT_SAT') then
      if (kobstype == NSATEM) then
         if (kcodetype == NSTRESAT) then
            cla = 'obsort_resat'
         else if (kcodetype == NSSMI) then
            cla = 'obsort_ssmi'
         endif
      else if (kobstype == NALLSKY) then
         cla = 'obsort_ssmi'
      else if (kobstype == NSATOB) then
         cla = 'obsort_satob'
      else if (kobstype == NSCATT) then
         cla = 'obsort_scatt'
      else if (kobstype == NLIMB) then
         cla = 'obsort_limb'
      else if (kobstype == NRADAR) then
         cla = 'obsort_radar'
      endif
   endif
endif

if (cdretr == trim(maxobsort)//'HDR') then

! Please note below that the <LEAVE UNCHANGED> applies ONLY when
! you know that ONELOOPERs are in concern OR when translating
! from ECMASCR to ECMA, where lengths and offsets to child-table remain the same.
!   Otherwise "ILEN" needs to be calculated, by use of calling rlnkdb
! and creating MLNKH2B. In those cases SATHDR contains the result of the
! query to 'obsort_hdr2body' or for satellite specific bodies (like new resat_averaging_kernel)
! the query 'obsort_hdr2resat_averaging_kernel' and so on (see also ctxinitdb.F90 & search for hdr2body_view)

  ! Note: SATHDR now contains the result of the query 'obsort_hdr2body'
  CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)

  DO JLOOP=1,NROWS_ROBSU
    ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
    ROBSU(JLOOP, MLNK_HDR2BODY(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2BODY(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2SAT(1)) = 0
!   ROBSU(JLOOP, MLNK_HDR2SAT(2)) = <LEAVE UNCHANGED>
  ENDDO

  imxupd = ODB_getval(ihandle, '$nmxupd')
  DO jup=1,imxupd
    DO JLOOP=1,NROWS_ROBSU
      ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
      ROBSU(jloop, MLNK_HDR2UPDATE(1,jup)) = 0
      ROBSU(jloop, MLNK_HDR2UPDATE(2,jup)) = ILEN
    ENDDO
  ENDDO

  CALL dealloc_hdr2body()

ELSEIF (cdretr == trim(maxobsort)//'INDEX') then
  DO JLOOP=1,NROWS_ROBSU
    ROBSU(JLOOP, MLNK_INDEX2HDR(1)) = 0
!   ROBSU(JLOOP, MLNK_INDEX2HDR(2)) = <LEAVE UNCHANGED>
  ENDDO

ELSEIF (cdretr == 'OBSORT_GBRAD') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_GBRAD2GBRAD_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'obsort_hdr2gbrad_body'
      ! Also: Safeguard against the possibility that obsort_hdr2gbrad_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_GBRAD2GBRAD_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_GBRAD2GBRAD_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif
ELSEIF (cdretr == 'OBSORT_RAINGG') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_RAINGG2RAINGG_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'obsort_hdr2raingg_body'
      ! Also: Safeguard against the possibility that obsort_hdr2raingg_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_RAINGG2RAINGG_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_RAINGG2RAINGG_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif
ELSEIF (cdretr == 'OBSORT_CONV') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_CONV2CONV_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_CONV2CONV_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_CONV2CONV_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'obsort_hdr2gbrad_body'
      ! Also: Safeguard against the possibility that obsort_hdr2gbrad_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_CONV2CONV_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_CONV2CONV_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_CONV2CONV_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_CONV2CONV_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif

ELSEIF (cdretr == 'OBSORT_RADIANCE') then

  LLsafe = (MLNK_RADIANCE2ALLSKY(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2ALLSKY(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2ALLSKY(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

  LLsafe = (MLNK_RADIANCE2CLOUD_SINK(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2CLOUD_SINK(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2CLOUD_SINK(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

!*AF  if (LLtarget_is_ECMA) then
  LLsafe = (MLNK_RADIANCE2COLLOC_IM_INFO(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2COLLOC_IM_INFO(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2COLLOC_IM_INFO(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
!*AF  endif

  ! Note: SATHDR now contains the result of the query 'obsort_hdr2gbrad_body'
  ! Also: Safeguard against the possibility that obsort_hdr2gbrad_body.sql will NEVER be executed
  LLsafe = associated(SATHDR)
  LLsafe = LLsafe .and. (MLNK_RADIANCE2RADIANCE_BODY(1) /= UNDEFDB_actual)
  LLsafe = LLsafe .and. (MLNK_RADIANCE2RADIANCE_BODY(2) /= UNDEFDB_actual)
  if (LLsafe) then
     CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
     DO JLOOP=1,NROWS_ROBSU
        ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
        ROBSU(JLOOP, MLNK_RADIANCE2RADIANCE_BODY(1)) = 0
        ROBSU(JLOOP, MLNK_RADIANCE2RADIANCE_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
     ENDDO
     CALL dealloc_hdr2body()
  endif

ELSEIF (cdretr == 'OBSORT_SAT') then
  LLsafe = (MLNK_SAT2RESAT(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2RESAT(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2RESAT(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
  LLsafe = (MLNK_SAT2LIMB(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2LIMB(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2LIMB(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
  LLsafe = (MLNK_SAT2RADAR(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2RADAR(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2RADAR(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

  if (LLtarget_is_ECMA) then
!-- The following are present for ECMA only
    LLsafe = (MLNK_SAT2SATOB(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SATOB(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SATOB(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SCATT(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SCATT(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SCATT(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SMOS(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SMOS(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SMOS(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SSMI(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SSMI(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SSMI(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2RADAR(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2RADAR(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2RADAR(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
  endif

ELSEIF (cdretr == 'OBSORT_ALLSKY') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_ALLSKY2ALLSKY_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'obsort_hdr2allsky_body'
      ! Also: Safeguard against the possibility that obsort_hdr2allsky_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_ALLSKY2ALLSKY_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_ALLSKY2ALLSKY_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif

ELSEIF (cdretr == 'OBSORT_SATHDR') then

  if (LLtarget_is_ECMA) then
!== ECMASCR --> ECMA
    if (cla == 'obsort_ssmi') then
      LLsafe = (MLNK_SSMI2SSMI_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'obsort_scatt') then
      LLsafe = (MLNK_SCATT2SCATT_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'obsort_satob') then
       continue ! No sub-tables
    else if (cla == 'obsort_limb') then
       continue ! No sub-tables
    else if (cla == 'obsort_radar') then
      LLsafe = (MLNK_RADAR2RADAR_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(1)) = 0
!          ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'obsort_resat') then
      LLsafe = (MLNK_RESAT2RESAT_AK(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(1)) = 0
!          ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
        ENDDO
      ENDIF
    endif
  else
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
    if (cla == 'obsort_resat') then
       ! Note: SATHDR now contains the result of the query 'obsort_hdr2resat_averaging_kernel'
       ! Also: Safeguard against the possibility that obsort_hdr2resat_averaging_kernel.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_RESAT2RESAT_AK(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_RESAT2RESAT_AK(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(1)) = 0
             ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(2)) = ILEN ! <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    else if (cla == 'obsort_scatt') then
       ! Note: SATHDR now contains the result of the query 'obsort_hdr2scatt_body'
       ! Also: Safeguard against the possibility that obsort_hdr2scatt_body.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_SCATT2SCATT_BODY(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_SCATT2SCATT_BODY(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
             ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    else if (cla == 'obsort_radar') then
       ! Note: SATHDR now contains the result of the query 'obsort_hdr2resat_averaging_kernel'
       ! Also: Safeguard against the possibility that obsort_hdr2resat_averaging_kernel.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_RADAR2RADAR_BODY(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_RADAR2RADAR_BODY(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(1)) = 0
             ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    endif
  endif

endif
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBSORT',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_obsort

SUBROUTINE postproc_getactive()
USE yomdb, ONLY : L_canari
implicit none
INTEGER(KIND=JPIM) :: jloop, ilen, jup
character(len=20) ::  cla
CHARACTER (LEN = 10) ::  maxobsort
logical LLsafe
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_GETACTIVE',0,ZHOOK_HANDLE)
maxobsort = 'GETACTIVE_'

cla = ' '
if (lenretr >= 10) then
   if (cdretr(1:13) == 'GETACTIVE_SAT') then
      if (kobstype == NSATEM) then
         if (kcodetype == NSTRESAT) then
            cla = 'getactive_resat'
         else if (kcodetype == NSSMI) then
            cla = 'getactive_ssmi'
         endif
      else if (kobstype == NALLSKY) then
         cla = 'getactive_ssmi'
      else if (kobstype == NSATOB) then
         cla = 'getactive_satob'
      else if (kobstype == NSCATT) then
         cla = 'getactive_scatt'
      else if (kobstype == NLIMB) then
         cla = 'getactive_limb'
      else if (kobstype == NRADAR) then
         cla = 'getactive_radar'
      endif
   endif
endif

if (cdretr == trim(maxobsort)//'HDR') then

! Please note below that the <LEAVE UNCHANGED> applies ONLY when
! you know that ONELOOPERs are in concern OR when translating
! from ECMASCR to ECMA, where lengths and offsets to child-table remain the same.
!   Otherwise "ILEN" needs to be calculated, by use of calling rlnkdb
! and creating MLNKH2B. In those cases SATHDR contains the result of the
! query to 'getactive_hdr2body' or for satellite specific bodies (like new resat_averaging_kernel)
! the query 'getactive_hdr2resat_averaging_kernel' and so on (see also ctxinitdb.F90 & search for hdr2body_view)

  ! Note: SATHDR now contains the result of the query 'getactive_hdr2body'
  CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)

  DO JLOOP=1,NROWS_ROBSU
    ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
    ROBSU(JLOOP, MLNK_HDR2BODY(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2BODY(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2SAT(1)) = 0
!   ROBSU(JLOOP, MLNK_HDR2SAT(2)) = <LEAVE UNCHANGED>
  ENDDO

  imxupd = ODB_getval(ihandle, '$nmxupd')
  DO jup=1,imxupd
    DO JLOOP=1,NROWS_ROBSU
      ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
      ROBSU(jloop, MLNK_HDR2UPDATE(1,jup)) = 0
      ROBSU(jloop, MLNK_HDR2UPDATE(2,jup)) = ILEN
    ENDDO
  ENDDO

  CALL dealloc_hdr2body()

ELSEIF (cdretr == trim(maxobsort)//'INDEX') then
  DO JLOOP=1,NROWS_ROBSU
    ROBSU(JLOOP, MLNK_INDEX2HDR(1)) = 0
!   ROBSU(JLOOP, MLNK_INDEX2HDR(2)) = <LEAVE UNCHANGED>
  ENDDO

ELSEIF (cdretr == 'GETACTIVE_GBRAD') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_GBRAD2GBRAD_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'getactive_hdr2gbrad_body'
      ! Also: Safeguard against the possibility that getactive_hdr2gbrad_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_GBRAD2GBRAD_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_GBRAD2GBRAD_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_GBRAD2GBRAD_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif
ELSEIF (cdretr == 'GETACTIVE_RAINGG') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_RAINGG2RAINGG_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'getactive_hdr2raingg_body'
      ! Also: Safeguard against the possibility that getactive_hdr2raingg_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_RAINGG2RAINGG_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_RAINGG2RAINGG_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_RAINGG2RAINGG_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif
ELSEIF (cdretr == 'GETACTIVE_CONV') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_CONV2CONV_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_CONV2CONV_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_CONV2CONV_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'getactive_hdr2gbrad_body'
      ! Also: Safeguard against the possibility that getactive_hdr2gbrad_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_CONV2CONV_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_CONV2CONV_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_CONV2CONV_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_CONV2CONV_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif

ELSEIF (cdretr == 'GETACTIVE_RADIANCE') then

  LLsafe = (MLNK_RADIANCE2ALLSKY(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2ALLSKY(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2ALLSKY(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

  LLsafe = (MLNK_RADIANCE2CLOUD_SINK(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2CLOUD_SINK(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2CLOUD_SINK(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

!*AF  if (LLtarget_is_ECMA) then
  LLsafe = (MLNK_RADIANCE2COLLOC_IM_INFO(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_RADIANCE2COLLOC_IM_INFO(1)) = 0
!     ROBSU(JLOOP, MLNK_RADIANCE2COLLOC_IM_INFO(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
!*AF  endif

  ! Note: SATHDR now contains the result of the query 'getactive_hdr2gbrad_body'
  ! Also: Safeguard against the possibility that getactive_hdr2gbrad_body.sql will NEVER be executed
  LLsafe = associated(SATHDR)
  LLsafe = LLsafe .and. (MLNK_RADIANCE2RADIANCE_BODY(1) /= UNDEFDB_actual)
  LLsafe = LLsafe .and. (MLNK_RADIANCE2RADIANCE_BODY(2) /= UNDEFDB_actual)
  if (LLsafe) then
     CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
     DO JLOOP=1,NROWS_ROBSU
        ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
        ROBSU(JLOOP, MLNK_RADIANCE2RADIANCE_BODY(1)) = 0
        ROBSU(JLOOP, MLNK_RADIANCE2RADIANCE_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
     ENDDO
     CALL dealloc_hdr2body()
  endif

ELSEIF (cdretr == 'GETACTIVE_SAT') then
  LLsafe = (MLNK_SAT2RESAT(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2RESAT(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2RESAT(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
  LLsafe = (MLNK_SAT2LIMB(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2LIMB(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2LIMB(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF
  LLsafe = (MLNK_SAT2RADAR(1) /= UNDEFDB_actual)
  IF (LLsafe) THEN
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2RADAR(1)) = 0
!     ROBSU(JLOOP, MLNK_SAT2RADAR(2)) = <LEAVE UNCHANGED>
    ENDDO
  ENDIF

  if (LLtarget_is_ECMA) then
!-- The following are present for ECMA only
    LLsafe = (MLNK_SAT2SATOB(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SATOB(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SATOB(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SCATT(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SCATT(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SCATT(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SMOS(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SMOS(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SMOS(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2SSMI(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2SSMI(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2SSMI(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
    LLsafe = (MLNK_SAT2RADAR(1) /= UNDEFDB_actual)
    IF (LLsafe) THEN
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SAT2RADAR(1)) = 0
!       ROBSU(JLOOP, MLNK_SAT2RADAR(2)) = <LEAVE UNCHANGED>
      ENDDO
    ENDIF
  endif

ELSEIF (cdretr == 'GETACTIVE_ALLSKY') then
  if (.not. LLtarget_is_ECMA) then
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
      LLsafe = (MLNK_ALLSKY2ALLSKY_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
      ! Note: SATHDR now contains the result of the query 'getactive_hdr2allsky_body'
      ! Also: Safeguard against the possibility that getactive_hdr2allsky_body.sql will NEVER be executed
      LLsafe = associated(SATHDR)
      LLsafe = LLsafe .and. (MLNK_ALLSKY2ALLSKY_BODY(1) /= UNDEFDB_actual)
      LLsafe = LLsafe .and. (MLNK_ALLSKY2ALLSKY_BODY(2) /= UNDEFDB_actual)
      if (LLsafe) then
         CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
         DO JLOOP=1,NROWS_ROBSU
            ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
            ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(1)) = 0
            ROBSU(JLOOP, MLNK_ALLSKY2ALLSKY_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
         ENDDO
         CALL dealloc_hdr2body()
      endif
  endif

ELSEIF (cdretr == 'GETACTIVE_SATHDR') then

  if (LLtarget_is_ECMA) then
!== ECMASCR --> ECMA
    if (cla == 'getactive_ssmi') then
      LLsafe = (MLNK_SSMI2SSMI_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'getactive_scatt') then
      LLsafe = (MLNK_SCATT2SCATT_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'getactive_satob') then
       continue ! No sub-tables
    else if (cla == 'getactive_limb') then
       continue ! No sub-tables
    else if (cla == 'getactive_radar') then
      LLsafe = (MLNK_RADAR2RADAR_BODY(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(1)) = 0
!          ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(2)) =  <LEAVE UNCHANGED>
        ENDDO
      ENDIF
    else if (cla == 'getactive_resat') then
      LLsafe = (MLNK_RESAT2RESAT_AK(1) /= UNDEFDB_actual)
      IF (LLsafe) THEN
        DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(1)) = 0
          ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
        ENDDO
      ENDIF
    endif
  else
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
    if (cla == 'getactive_resat') then
       ! Note: SATHDR now contains the result of the query 'getactive_hdr2resat_averaging_kernel'
       ! Also: Safeguard against the possibility that getactive_hdr2resat_averaging_kernel.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_RESAT2RESAT_AK(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_RESAT2RESAT_AK(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(1)) = 0
!             ROBSU(JLOOP, MLNK_RESAT2RESAT_AK(2)) =  <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    else if (cla == 'getactive_scatt') then
       ! Note: SATHDR now contains the result of the query 'getactive_hdr2scatt_body'
       ! Also: Safeguard against the possibility that getactive_hdr2scatt_body.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_SCATT2SCATT_BODY(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_SCATT2SCATT_BODY(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
             ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    else if (cla == 'getactive_radar') then
       ! Note: SATHDR now contains the result of the query 'getactive_hdr2resat_averaging_kernel'
       ! Also: Safeguard against the possibility that getactive_hdr2resat_averaging_kernel.sql will NEVER be executed
       LLsafe = associated(SATHDR)
       LLsafe = LLsafe .and. (MLNK_RADAR2RADAR_BODY(1) /= UNDEFDB_actual)
       LLsafe = LLsafe .and. (MLNK_RADAR2RADAR_BODY(2) /= UNDEFDB_actual)
       if (LLsafe) then
          CALL alloc_hdr2body(NROWS_ROBSU, NROWS_SATHDR)
          DO JLOOP=1,NROWS_ROBSU
             ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
             ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(1)) = 0
             ROBSU(JLOOP, MLNK_RADAR2RADAR_BODY(2)) = ILEN ! Note: Here we do NOT have <LEAVE UNCHANGED> !!
          ENDDO
          CALL dealloc_hdr2body()
       endif
    endif
  endif

endif
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_GETACTIVE',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_getactive


SUBROUTINE alloc_hdr2body(iparent, ichild)
implicit none
INTEGER(KIND=JPIM), intent(in) :: iparent, ichild
INTEGER(KIND=JPIM) :: iret
if (associated(MLNKH2B)) then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
allocate(MLNKH2B(iparent+1))
if (ichild > 0) then
  CALL rlnkdb(ROBSU(1:,MDBONM), iparent, SATHDR(1:,MDBONM), ichild, MLNKH2B, iret)
else
  MLNKH2B(:) = 0 ! SATHDR was empty
endif
END SUBROUTINE alloc_hdr2body


SUBROUTINE dealloc_hdr2body()
implicit none
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
if (associated(MLNKH2B)) then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
END SUBROUTINE dealloc_hdr2body


SUBROUTINE postproc_obs_boxes(krows)
USE odbmp, only : ODBMP_global, ODBMP_myproc, ODBMP_nproc
implicit none
INTEGER(KIND=JPIM), intent(in) :: krows
INTEGER(KIND=JPIM) :: IOBSTYP(ODBMP_nproc, ktslot, kobstype)
INTEGER(KIND=JPIM) :: imyproc, inproc, jroc, jloop, jts, jot, i, icount
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBS_BOXES',0,ZHOOK_HANDLE)
imyproc = ODBMP_myproc
inproc  = ODBMP_nproc

IOBSTYP(:,:,:) = 0

!write(6,'(i5,a,i10,a)') imyproc,': postproc_obs_boxes(krows=',krows,')'
!do jloop=1,krows
!  write(6,'(i5,a,i10,(3i12))') imyproc, ': ', jloop, ROBSU(jloop,0:)
!enddo
!call flush(6)

jroc = imyproc
icount = 0
do jloop=1,krows
  jts = ROBSU(jloop, MDB_TSLOT_AT_INDEX)
  jot = ROBSU(jloop, MDBOTP)
  if (jts < 1 .or. jts > ktslot .or. &
     & jot < 1 .or. jot > kobstype) then
    icount = icount + 1
  else
    IOBSTYP(jroc,jts,jot) = IOBSTYP(jroc,jts,jot) + 1
  endif
enddo

if (icount > 0) then
  write(0,*)'***Error in GETDB(POSTPROC_OBS_BOXES): Some timeslot/obstype out of range on PE#',jroc
  write(0,*)'                                       icount,krows,ktslot,kobstype=',&
                                                    icount,krows,ktslot,kobstype
  CALL abortdb('GETDB(POSTPROC_OBS_BOXES)','Some timeslot/obstype out of range',icount)
endif

CALL ODBMP_global('SUM', IOBSTYP)

if (kinfolen >= size(IOBSTYP)) then
  i = 0
  do jot=1,kobstype
    do jts=1,ktslot
      do jroc=1,inproc
        i = i + 1
        kinfo(i) = IOBSTYP(jroc,jts,jot)
      enddo
    enddo
  enddo
endif
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_OBS_BOXES',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_obs_boxes


SUBROUTINE postproc_mkglobstab(krows)
USE YOMCMHDR, ONLY : NCDTBP, NCDTOC
implicit none
INTEGER(KIND=JPIM), intent(in) :: krows
INTEGER(KIND=JPIM) :: j, iobstype, icodetype, iseqno_robsu, iseqno_satpred
INTEGER(KIND=JPIM) :: i_gpsro, icount_gpsro

REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_MKGLOBSTAB',0,ZHOOK_HANDLE)
if (associated(MLNKH2B)) then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
allocate(MLNKH2B(krows+1))  ! The length by definition : NROWS_ROBHDR plus 1
MLNKH2B(:) = UNDEFDB_actual
i_gpsro = 0
icount_gpsro = 0
do j=1,krows
  iobstype = ROBSU(j,MDBOTP)
  icodetype = ROBSU(j,MDB_CODETYPE_AT_HDR)
  if ((iobstype == NLIMB .and. icodetype == NGPSRO) .or. iobstype == NSATEM) then
    iseqno_robsu = ROBSU(j,MDBONM)
    i_gpsro = i_gpsro + 1
    MLNKH2B(j) = i_gpsro  ! The i'th entry to the SATPRED(i,:)
    iseqno_satpred = ROBDDR(i_gpsro,MDBONM)
    if (iseqno_robsu /= iseqno_satpred) icount_gpsro = icount_gpsro + 1 ! Trouble ... later ;-(
  endif
enddo
if (icount_gpsro > 0) then
  write(0,*)"***Error in GETDB(POSTPROC_MKGLOBSTAB): ROBSU & ROBDDR seqno's not aligned"
  write(0,*)"   Please check SQL's mkglobstab.sql & mkglobstab_gpsro.sql for correct seqno-alignment"
  CALL abortdb('GETDB(POSTPROC_MKGLOBSTAB)',"ROBSU & ROBDDR seqno's not aligned",icount_gpsro)
endif

IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_MKGLOBSTAB',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_mkglobstab
!------------------------------------------------------------------------------
SUBROUTINE postproc_setup_tovscv(krows)
USE YOMCMHDR, ONLY : NCDTBP, NCDTOC
implicit none
INTEGER(KIND=JPIM), intent(in) :: krows
INTEGER(KIND=JPIM) :: j, iobstype, icodetype, iseqno_robsu, iseqno_satpred
INTEGER(KIND=JPIM) :: i_rad, icount_rad

REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_SETUP_TOVSCV',0,ZHOOK_HANDLE)
if (associated(MLNKH2B)) then
  deallocate(MLNKH2B)
  nullify(MLNKH2B)
endif
allocate(MLNKH2B(krows+1))  ! The length by definition : NROWS_ROBHDR plus 1
MLNKH2B(:) = UNDEFDB_actual
i_rad = 0
icount_rad = 0
do j=1,krows
  iobstype = ROBSU(j,MDBOTP)
  icodetype = ROBSU(j,MDB_CODETYPE_AT_HDR)
  if (iobstype == NSATEM .and. icodetype == NGTHRB) THEN
    iseqno_robsu = ROBSU(j,MDBONM)
    i_rad = i_rad + 1
    MLNKH2B(j) = i_rad  ! The i'th entry to the SATPRED(i,:)
    iseqno_satpred = SATPRED(i_rad,MDBONM)
    if (iseqno_robsu /= iseqno_satpred) icount_rad = icount_rad + 1 ! Trouble ... later ;-(
  endif
enddo
if (icount_rad > 0) then
  write(0,*)"***Error in GETDB(POSTPROC_SETUP_TOVSCV): ROBSU & ROBDDR seqno's not aligned"
  write(0,*)"   Please check SQL's setup_tovscv.sql & setup_tovscv_rad.sql for correct seqno-alignment"
  CALL abortdb('GETDB(POSTPROC_SETUP_TOVSCV)',"ROBSU & ROBDDR seqno's not aligned",icount_rad)
endif
IF (LHOOK) CALL DR_HOOK('GETDB:POSTPROC_SETUP_TOVSCV',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_setup_tovscv

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE getdb
