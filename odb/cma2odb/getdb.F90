!OPTIONS NODEBUG
SUBROUTINE getdb(cdretr, kversion, kret, &
 & kinfo, kinfolen, pinfo, kpinfolen, &
 & kset, ktslot, kpoolno, kobstype, kcodetype, ksensor) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE context, only : ctx
USE yomdb
USE odbshared, only : db_trace
USE YOMCOCTP, only : NSATEM, NSSMI, NSCATT, NSATOB
USE YOMCOCTP, only : NGTHRB, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSTOVS, NSTMCD
USE yomct0 , only : LSCREEN, NCONF
USE yomdimo, only : NACTIM
USE yomobset, only : MTYPOB
USE odbutil, only : ODB_getval
USE odbmp, only : ODBMP_myproc
USE odbshared, ONLY : UNDEFDB_actual
USE context, only : mctx_debug_proc

implicit none
INTERFACE
#include "getactivedb.h"
#include "abortdb.h"
#include "ctxinitdb.h"
#include "ctxgetdb.h"
#include "lnkdb.h"
END INTERFACE

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen, kpinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
REAL(KIND=JPRB)         , intent(inout) :: pinfo(kpinfolen)
INTEGER(KIND=JPIM)         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor

logical :: LLexecv(JPMAXSIMVIEWS)
logical :: LLobsort, LLtarget_is_ECMA, LLskipthis
logical :: LLobs_boxes, LLmkglobstab, LLblack
logical :: LLhop, LLhoptl, LLhopad, LLhretr, LLhopxx
logical :: LLTOVCC, LLRAD1C, LLSATEM, LLSSMI, LLSATOB, LLREO3
logical :: LLminim, LLtraj
character(len=80) ::  clinfo
INTEGER(KIND=JPIM) :: iexecv, ihandle, itmp, lenretr, imxupd
INTEGER(KIND=JPIM) :: infotrace(10), iobstype, icodetype, isensor
INTEGER(KIND=JPIM) :: rc, idctx, ihdr_min, ihdr_max, iall
INTEGER(KIND=JPIM) :: iset, itslot
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!$OMP CRITICAL

IF (LHOOK) CALL DR_HOOK('GETDB',0,ZHOOK_HANDLE)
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

if (kset >= 1 .and. allocated(MTYPOB)) then
  if (kset <= size(MTYPOB)) then
!-- Change only if undefined (-1 or MDIDB)
    if (iobstype == -1) iobstype = mod(MTYPOB(kset),100)
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a)') &
   & ODBMP_myproc, &
   & '> GETDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', tslot=',itslot,', poolno=',kpoolno, &
   & ', obstype=',iobstype,', codetype=',icodetype, &
   & ', sensor=',isensor,')' 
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

!-- Get context id for the current (database,retrieval,version)-triplet
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)

!-- Bail out from the first failure and try delayed initialization
if (rc < 0) then
  imxupd = ODB_getval(ihandle, '$nmxupd')
  CALL ctxinitdb(COPENDB(NACTIVEDB), cdretr, kversion, imxupd)
  CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)
endif

if (rc < 0) then
  CALL abortdb('GETDB', &
   & 'retrieval="'//trim(cdretr)//'",'// &
   & 'database="'//trim(COPENDB(NACTIVEDB))//'"', &
   & kversion) 
endif

!-- The following may evolve ...
CALL setpoolmaskdb(ihandle, idctx, &
 ! We want to use the poolmask-view, version#1, where the tslot is NOT present
 & 1, &
 & trim(cdretr), kversion, &
 & -1, iobstype, icodetype, isensor,  &! Note: -1 ==> any tslot
 & -1, -1, -1)  ! We don't care about (subtype, bufrtype, satinst) now 

kret = 0

iexecv = ctx(idctx,it)%numview
LLexecv(:) = .FALSE.
LLexecv(1:iexecv) = .TRUE. ! Reasonable defaults

LLminim = (NCONF == 131)
LLtraj  = (NCONF ==   1)

ihdr_min = 0
ihdr_max = 0
if (kinfolen >= 2 .and. lenretr >= 2) then
  if (cdretr(1:2) == 'A_') then
    ihdr_min = kinfo(1)
    ihdr_max = kinfo(2)
  endif
endif

LLtarget_is_ECMA = .FALSE.
LLobsort = .FALSE.
iall = MDIDB
if (kinfolen >= 3 .and. lenretr >= 6) then
  if (cdretr(1:6) == 'OBSORT') then
    LLobsort = .TRUE.
    iall = kinfo(3)
    LLtarget_is_ECMA = (iall > 1)
  endif
endif

LLhop        = (lenretr == 3 .AND. cdretr == 'HOP')
LLhoptl      = (lenretr == 5 .AND. cdretr == 'HOPTL')
LLhopad      = (lenretr == 5 .AND. cdretr == 'HOPAD')
LLhopxx      = (LLhop .OR. LLhoptl .OR. LLhopad)

if (LLhopxx) then
  LLhretr      = .FALSE.
  LLobs_boxes  = .FALSE.
  LLmkglobstab = .FALSE.
  LLblack      = .FALSE.
else
  LLobs_boxes  = (lenretr ==  9 .AND. cdretr == 'OBS_BOXES')
  LLmkglobstab = (lenretr == 10 .AND. cdretr == 'MKGLOBSTAB')
  LLhretr      = (LSCREEN .AND. lenretr ==  5 .AND. cdretr == 'HRETR')
  LLblack      = (LSCREEN .AND. lenretr ==  5 .AND. cdretr == 'BLACK')
endif

LLSATOB = (iobstype == NSATOB)
LLSATEM = (iobstype == NSATEM)
if (LLSATEM) then
  LLRAD1C = (icodetype == NGTHRB)
  LLTOVCC = (icodetype == NGTHR1 .or. icodetype == NGTHR2)
  LLSSMI  = (icodetype == NSSMI)
  LLREO3  = (icodetype == NSTRO3)
else
  LLRAD1C = .FALSE.
  LLTOVCC = .FALSE.
  LLSSMI  = .FALSE.
  LLREO3  = .FALSE.
endif

LLskipthis = .FALSE.

if (LLhopxx) then
  CALL preproc_hopxx()
ELSEIF (LLhretr) then
  CALL preproc_hretr()
ELSEIF (LLmkglobstab) then
  if (kinfolen >= 1) LLexecv(2) = (kinfo(1) == 1)
ELSEIF (LLblack) then
  CALL preproc_black()
endif

if (.not. LLskipthis) then
  CALL ctxgetdb(ihandle, idctx, &
   & LLexecv,  iexecv, &
   & kset, ktslot, kpoolno, iobstype, icodetype, isensor, &
   & ihdr_min, ihdr_max, iall, &
   & kret) 

  if (kinfolen > 0) kinfo(:) = 0

  if (kret > 0) then
    CACTIVERETR = cdretr
    LACTIVERETR = .TRUE.
    if (LLhopxx) then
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
    ELSEIF (LLobs_boxes) then
!-- OBS_BOXES only
      CALL postproc_obs_boxes(kret)
    ELSEIF (LLmkglobstab) then
!-- MKGLOBSTAB only : Create MLNKH2SAT manually (a bit too much for ctxgetdb() !!)
      if (LLexecv(2)) CALL postproc_mkglobstab(kret)
    ELSEIF (LLblack) then
!-- BLACK only (a possible check for SATHDR & ROBHDR rows)
      CALL postproc_black()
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
  write(0,'(i4,a,i2,a,i5,a,i4,a,i2,a,i3,a,i2,a,i3,a,i3,a,i8)') &
   & ODBMP_myproc, &
   & '< GETDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', tslot=',itslot,', poolno=',kpoolno, &
   & ', obstype=',iobstype,', codetype=',icodetype, &
   & ', sensor=',isensor,')::retcode=',kret 
endif
IF (LHOOK) CALL DR_HOOK('GETDB',1,ZHOOK_HANDLE)

!$OMP END CRITICAL

CONTAINS

!=================== Internal SUBROUTINEs ==========================

SUBROUTINE preproc_hopxx()
implicit none
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREPROC_HOPXX',0,ZHOOK_HANDLE)
LLexecv(5:8) = .FALSE.
if (LLRAD1C) then
  LLexecv(5) = .TRUE.   ! for 'sat_atovs'
ELSEIF (LLTOVCC) then
  LLexecv(6) = .TRUE.   ! for 'sat_rtovs'
  LLexecv(7) = .TRUE.   ! for 'sat_rtovs_mlev'
ELSEIF (LLSATOB) then
  LLexecv(8) = .TRUE.   ! for 'sat_satob'
endif
IF (LHOOK) CALL DR_HOOK('PREPROC_HOPXX',1,ZHOOK_HANDLE)
END SUBROUTINE preproc_hopxx

SUBROUTINE preproc_hretr()
implicit none
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREPROC_HRETR',0,ZHOOK_HANDLE)
LLexecv(5:13) = .FALSE.
if (LLRAD1C) then
  LLexecv(5) = .TRUE.   ! for 'sathdr_screen_atovs'
ELSEIF (LLTOVCC) then
  LLexecv(6) = .TRUE.   ! for 'sathdr_screen_rtovs'
  LLexecv(7) = .TRUE.   ! for 'satbody_screen_rtovs'
  LLexecv(8) = .TRUE.   ! for 'satmlev_screen_rtovs'
ELSEIF (LLSSMI) then
  LLexecv(9) = .TRUE.   ! for 'sathdr_screen_ssmi'
  LLexecv(10) = .TRUE.  ! for 'satbody_screen_ssmi'
  LLexecv(11) = .TRUE.  ! for 'satmlev_screen_ssmi'
ELSEIF (LLSATOB) then
  LLexecv(12) = .TRUE.  ! for 'sathdr_screen_satob'
ELSEIF (LLREO3) then
  LLexecv(13) = .TRUE.  ! for 'sathdr_screen_reo3'
endif
IF (LHOOK) CALL DR_HOOK('PREPROC_HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE preproc_hretr

SUBROUTINE preproc_black()
implicit none
!if (kversion == 1) then  ! 'BLACK' version/case #1
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREPROC_BLACK',0,ZHOOK_HANDLE)
LLexecv(5:7) = .FALSE. ! Deactivate views 5..7, except for ...
if (LLRAD1C) then
  LLexecv(5) = .TRUE.  ! ... 'black_atovs...'
ELSEIF (LLTOVCC) then
  LLexecv(6) = .TRUE.  ! ... 'black_rtovs...'
ELSEIF (LLSATOB) then
  LLexecv(7) = .TRUE.  ! ... 'black_satob...'
endif
IF (LHOOK) CALL DR_HOOK('PREPROC_BLACK',1,ZHOOK_HANDLE)
!endif
END SUBROUTINE preproc_black


SUBROUTINE postproc_hopxx()
implicit none
logical :: LLabort
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('POSTPROC_HOPXX',0,ZHOOK_HANDLE)
if (LLRAD1C) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
ELSEIF (LLTOVCC) then
  SATSLEV => SATHDR
endif
LLabort = ( NROWS_ROBHDR /= NROWS_SATHDR .and. &
 & (LLRAD1C .or. LLTOVCC)) 
if (LLabort) CALL abortdb('GETDB(HOPXX)',&
 & 'ROBHDR & SATHDR lengths disagree', kversion) 
IF (LHOOK) CALL DR_HOOK('POSTPROC_HOPXX',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_hopxx

SUBROUTINE postproc_hretr()
implicit none
logical :: LLabort
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('POSTPROC_HRETR',0,ZHOOK_HANDLE)
if (LLRAD1C) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
ELSEIF (LLSSMI) then
  SATSLEV => SATHDR
ELSEIF (LLTOVCC) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
endif
LLabort = ( NROWS_ROBHDR /= NROWS_SATHDR .and. &
 & (LLRAD1C .or. LLSSMI .or. LLTOVCC)) 
if (LLabort) CALL abortdb('GETDB(HRETR)','ROBHDR & SATHDR lengths disagree', kversion)
IF (LHOOK) CALL DR_HOOK('POSTPROC_HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_hretr

SUBROUTINE postproc_black()
implicit none
logical :: LLabort
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('POSTPROC_BLACK',0,ZHOOK_HANDLE)
LLabort = (ANY(LLexecv(5:7)) .and. NROWS_ROBHDR /= NROWS_SATHDR)
if (LLabort) CALL abortdb('GETDB(BLACK)','ROBHDR & SATHDR lengths disagree', kversion)
IF (LHOOK) CALL DR_HOOK('POSTPROC_BLACK',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_black


SUBROUTINE postproc_obsort()
USE yomdb, ONLY : L_canari
implicit none
INTEGER(KIND=JPIM) :: jloop, ilen, ipa, ich, iret, jup
INTEGER(KIND=JPIM), allocatable :: iparent(:)
character(len=20) ::  cla
CHARACTER (LEN = 9) ::  maxobsort
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('POSTPROC_OBSORT',0,ZHOOK_HANDLE)
if (.not.L_canari) then
  maxobsort = 'OBSORT_'
else
  maxobsort = 'OBSORTCA_'
endif

cla = ' '
if (lenretr >= 10) then
  if (cdretr(1:10) == 'OBSORT_SAT') then
    if (kobstype == NSATEM) then
      if (kcodetype == NGTHRB) then
        cla = 'obsort_atovs'
      ELSEIF (kcodetype == NSTRO3) then
        cla = 'obsort_reo3'
      ELSEIF (kcodetype == NSSMI) then
        cla = 'obsort_ssmi'
      ELSEIF (kcodetype == NGTHR1 .or. &
         & kcodetype == NGTHR2) then 
        cla = 'obsort_rtovs'
      ELSEIF (kcodetype == NSTOVS .or. &
         & kcodetype == NSTMCD) then 
        cla = 'obsort_satem'
      endif
    ELSEIF (kobstype == NSATOB) then
      cla = 'obsort_satob'
    ELSEIF (kobstype == NSCATT) then
      cla = 'obsort_scatt'
    endif
  endif
endif

if (cdretr == trim(maxobsort)//'HDR') then
  ipa = NROWS_ROBSU
  ich = NROWS_MOBSU

  if (associated(MLNKH2B)) then
    deallocate(MLNKH2B)
    nullify(MLNKH2B)
  endif
  allocate(MLNKH2B(ipa+1))

  allocate(iparent(ipa))
  iparent(1:ipa) = ROBSU(1:ipa,MDBONM)
  CALL lnkdb(iparent, ipa, MOBSU(1:,MDBONM), ich, MLNKH2B, iret)
  deallocate(iparent)

  DO JLOOP=1,NROWS_ROBSU
    ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
    ROBSU(JLOOP, MLNK_HDR2BODY(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2BODY(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(1)) = 0
    ROBSU(JLOOP, MLNK_HDR2ERRSTAT(2)) = ILEN
    ROBSU(JLOOP, MLNK_HDR2SAT(1)) = 0
!    ROBSU(JLOOP, MLNK_HDR2SAT(2)) = <LEAVE UNCHANGED>
  ENDDO

  imxupd = ODB_getval(ihandle, '$nmxupd')
  DO jup=1,imxupd
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(jloop, MLNK_HDR2UPDATE(1,jup)) = 0
      ROBSU(jloop, MLNK_HDR2UPDATE(2,jup)) = ILEN
    ENDDO
  ENDDO

  if (associated(MOBSU)) then
    deallocate(MOBSU)
    nullify(MOBSU)
  endif
  if (associated(MLNKH2B)) then
    deallocate(MLNKH2B)
    nullify(MLNKH2B)
  endif

ELSEIF (cdretr == trim(maxobsort)//'INDEX') then
  DO JLOOP=1,NROWS_ROBSU
    ROBSU(JLOOP, MLNK_INDEX2HDR(1)) = 0
!    ROBSU(JLOOP, MLNK_INDEX2HDR(2)) = <LEAVE UNCHANGED>
  ENDDO

ELSEIF (cdretr == 'OBSORT_SAT') then
  DO JLOOP=1,NROWS_ROBSU
    ROBSU(JLOOP, MLNK_SAT2ATOVS(1)) = 0
!    ROBSU(JLOOP, MLNK_SAT2ATOVS(2)) = <LEAVE UNCHANGED>
    ROBSU(JLOOP, MLNK_SAT2RTOVS(1)) = 0
!    ROBSU(JLOOP, MLNK_SAT2RTOVS(2)) = <LEAVE UNCHANGED>
    ROBSU(JLOOP, MLNK_SAT2REO3(1)) = 0
!    ROBSU(JLOOP, MLNK_SAT2REO3(2)) = <LEAVE UNCHANGED>
  ENDDO

  if (LLtarget_is_ECMA) then
!-- The following are present for ECMA only
    DO JLOOP=1,NROWS_ROBSU
      ROBSU(JLOOP, MLNK_SAT2SATOB(1)) = 0
!      ROBSU(JLOOP, MLNK_SAT2SATOB(2)) = <LEAVE UNCHANGED>
      ROBSU(JLOOP, MLNK_SAT2SCATT(1)) = 0
!      ROBSU(JLOOP, MLNK_SAT2SCATT(2)) = <LEAVE UNCHANGED>
      ROBSU(JLOOP, MLNK_SAT2SSMI(1)) = 0
!      ROBSU(JLOOP, MLNK_SAT2SSMI(2)) = <LEAVE UNCHANGED>
    ENDDO
  endif

ELSEIF (cdretr == 'OBSORT_SATHDR') then

  if (LLtarget_is_ECMA) then
!== ECMASCR --> ECMA
    if (cla == 'obsort_atovs') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(2)) =  <LEAVE UNCHANGED>
      ENDDO
    ELSEIF (cla == 'obsort_rtovs') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_PRED(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_BODY(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_SLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_SLEV(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_MLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_MLEV(2)) =  <LEAVE UNCHANGED>
      ENDDO
    ELSEIF (cla == 'obsort_ssmi') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_SSMI2SSMI_SLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_SLEV(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_SSMI2SSMI_MLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_MLEV(2)) =  <LEAVE UNCHANGED>
      ENDDO
    ELSEIF (cla == 'obsort_scatt') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) =  <LEAVE UNCHANGED>
      ENDDO
    ELSEIF (cla == 'obsort_satob') then
      continue ! No sub-tables
    endif
  else
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
    if (cla == 'obsort_atovs') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(2)) =  <LEAVE UNCHANGED>
      ENDDO
    ELSEIF (cla == 'obsort_rtovs') then
      DO JLOOP=1,NROWS_ROBSU
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_PRED(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_SLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_SLEV(2)) =  <LEAVE UNCHANGED>
        ROBSU(JLOOP, MLNK_RTOVS2RTOVS_MLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_RTOVS2RTOVS_MLEV(2)) =  <LEAVE UNCHANGED>
      ENDDO
    endif
  endif

endif
IF (LHOOK) CALL DR_HOOK('POSTPROC_OBSORT',1,ZHOOK_HANDLE)

END SUBROUTINE postproc_obsort


SUBROUTINE postproc_obs_boxes(krows)
USE odbmp, only : ODBMP_global, ODBMP_myproc, ODBMP_nproc
implicit none
INTEGER(KIND=JPIM), intent(in) :: krows
INTEGER(KIND=JPIM) :: IOBSTYP(ODBMP_nproc, ktslot, kobstype)
INTEGER(KIND=JPIM) :: imyproc, inproc, jroc, jloop, jts, jot, i, icount
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('POSTPROC_OBS_BOXES',0,ZHOOK_HANDLE)
imyproc = ODBMP_myproc
inproc  = ODBMP_nproc

IOBSTYP(:,:,:) = 0

!write(6,'(i5,a,i10,a)') imyproc,': postproc_obs_boxes(krows=',krows,')'
!do jloop=1,krows
!  write(6,'(i5,a,i10,(3i12))') imyproc, ': ', jloop, MOBSU(jloop,0:)
!enddo
!call flush(6)

jroc = imyproc
icount = 0
do jloop=1,krows
  jts = MOBSU(jloop, MDB_TSLOT_AT_INDEX)
  jot = MOBSU(jloop, MDBOTP)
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
   & icount,krows,ktslot,kobstype 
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
IF (LHOOK) CALL DR_HOOK('POSTPROC_OBS_BOXES',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_obs_boxes


SUBROUTINE postproc_mkglobstab(krows)
USE YOMCMHDR, ONLY : NCDTBP, NCDTOC
implicit none
INTEGER(KIND=JPIM), intent(in) :: krows
INTEGER(KIND=JPIM) :: i, j, iobstype, icodetype, iseqno_robsu, iseqno_satpred, icount
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('POSTPROC_MKGLOBSTAB',0,ZHOOK_HANDLE)
if (associated(MLNKH2SAT)) then
  deallocate(MLNKH2SAT)
  nullify(MLNKH2SAT)
endif
allocate(MLNKH2SAT(krows+1))  ! The length by definition : NROWS_ROBHDR plus 1
MLNKH2SAT(:) = UNDEFDB_actual
i = 0
icount = 0
do j=1,krows
  iobstype = ROBSU(j,MDBOTP)
  icodetype = ROBSU(j,MDBOCH)
  icodetype = IBITS(icodetype, NCDTBP, NCDTOC)
  if (iobstype == NSATEM .and. icodetype == NGTHRB) THEN
    iseqno_robsu = ROBSU(j,MDBONM)
    i = i + 1
    MLNKH2SAT(j) = i  ! The i'th entry to the SATPRED(i,:)
    iseqno_satpred = SATPRED(i,MDBONM)
    if (iseqno_robsu /= iseqno_satpred) icount = icount + 1 ! Trouble ... later ;-(
  endif
enddo
!write(0,*)'postproc_mkglobstab: krows, i, NROWS_SATPRED=',krows, i, NROWS_SATPRED
if (icount > 0) then
  write(0,*)"***Error in GETDB(POSTPROC_MKGLOBSTAB): ROBSU & SATPRED seqno's not aligned"
  write(0,*)"   Please check SQL's mkglobstab.sql & mkglobstab_atovs.sql for correct seqno-alignment"
  CALL abortdb('GETDB(POSTPROC_MKGLOBSTAB)',"ROBSU & SATPRED seqno's not aligned",icount)
endif
IF (LHOOK) CALL DR_HOOK('POSTPROC_MKGLOBSTAB',1,ZHOOK_HANDLE)
END SUBROUTINE postproc_mkglobstab

END SUBROUTINE getdb
