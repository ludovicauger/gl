!OPTIONS NODEBUG
SUBROUTINE getdb(cdretr, kversion, kret, &
                  kinfo, kinfolen, pinfo, kpinfolen, &
                  kset, ktslot, kpoolno, kobstype, kcodetype)

#include "tsmbkind.h"

USE context, only : ctx
USE yomdb
USE odbshared, only : db_trace
USE YOMCOCTP, only : NSATEM, NSSMI, NSCATT, NSATOB
USE YOMCOCTP, only : NGTHRB, NGTHR1, NGTHR2, NSTRO3
USE yomct0 , only : LSCREEN, NCONF
USE yomdimo, only : NACTIM
USE yomobset, only : MTYPOB

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER_M      ,    intent(in) :: kversion
INTEGER_M      , intent(inout) :: kret
INTEGER_M         , intent(in) :: kinfolen, kpinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
REAL_B         , intent(inout) :: pinfo(kpinfolen)
INTEGER_M         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype

logical, save, allocatable :: LLdone_obatabs(:,:)
logical, save, allocatable :: LLdone_ecset(:,:)
logical, save, allocatable :: LLdone_tc(:,:)

logical :: LLexecv(JPMAXSIMVIEWS)
logical :: LLobsort, LLtarget_is_ECMA, LLskipthis
logical :: LLobs_boxes, LLobatabs, LLecset, LLtc, LLmkglobstab, LLblack
logical :: LLhop, LLhoptl, LLhopad, LLhretr, LLhopxx
logical :: LLTOVCC, LLRAD1C, LLSATEM, LLSSMI, LLSATOB, LLREO3
logical :: LLminim, LLtraj
INTEGER_M :: iexecv, ihandle, itmp, lenretr
INTEGER_M :: infotrace(10), iobstype, icodetype
INTEGER_M :: rc, idctx, ihdr_min, ihdr_max, iall
INTEGER_M,external :: getactivedb

#include "openmp_obs.h"

!$ CALL OML_SET_LOCK()

ihandle = getactivedb()

lenretr = len(cdretr)

iobstype = kobstype
icodetype = kcodetype
if (kset >= 1 .and. allocated(MTYPOB)) then
  if (kset <= size(MTYPOB)) then
!-- Change only if undefined (-1 or MDIDB)
    if (kobstype  == -1 .or. kobstype  == MDIDB) iobstype  = mod(MTYPOB(kset),100)
  endif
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
  CALL codb_trace(ihandle,1,'GETDB('//trim(cdretr)//')',&
                  infotrace, 7)
endif

if (CACTIVERETR /= ' ') then
  CALL abortdb('GETDB', &
        'Another retrieval "'//trim(CACTIVERETR)// &
        '" already active while trying to process "'//&
        trim(cdretr)//'"; kset in retcode',kset)
endif

!-- Get context id for the current (database,retrieval,version)-triplet
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)

!-- Bail out from the first failure and try delayed initialization
if (rc < 0) then
  CALL ctxinitdb(COPENDB(NACTIVEDB), cdretr, kversion)
  CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)
endif

if (rc < 0) then
  CALL abortdb('GETDB', &
               'Unable to obtain context id for "'//trim(cdretr)//'"',&
               kversion)
endif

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
    LLtarget_is_ECMA = (CACTIVEDB == 'ECMASCR')  ! creation d'une base ECMA -- LLtarget_is_ECMA = (iall > 1)
  endif
endif

LLhop        = (lenretr == 3 .AND. cdretr == 'HOP')
LLhoptl      = (lenretr == 5 .AND. cdretr == 'HOPTL')
LLhopad      = (lenretr == 5 .AND. cdretr == 'HOPAD')
LLhopxx      = (LLhop .OR. LLhoptl .OR. LLhopad)

if (LLhopxx) then
  LLhretr      = .FALSE.
  LLobs_boxes  = .FALSE.
  LLobatabs    = .FALSE.
  LLecset      = .FALSE.
  LLtc         = .FALSE.
  LLmkglobstab = .FALSE.
  LLblack      = .FALSE.
else
  LLobs_boxes  = (lenretr ==  9 .AND. cdretr == 'OBS_BOXES')
  LLobatabs    = (lenretr ==  7 .AND. cdretr == 'OBATABS')
  LLecset      = (lenretr ==  5 .AND. cdretr == 'ECSET')
  LLtc         = (lenretr ==  5 .AND. (cdretr == 'SETTC' .or. cdretr == 'COMTC'))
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
else if (LLhretr) then
  CALL preproc_hretr()
else if (LLobatabs) then
  CALL preproc_obatabs(LLskipthis)
else if (LLecset) then
  CALL preproc_ecset(LLskipthis)
else if (LLtc) then
  CALL preproc_tc(LLskipthis)
else if (LLmkglobstab) then
  if (kinfolen >= 1) LLexecv(2) = (kinfo(1) == 1)
else if (LLblack) then
  CALL preproc_black()
endif

if (.not. LLskipthis) then
  CALL ctxgetdb(ihandle, idctx, &
                LLexecv,  iexecv, &
                kset, ktslot, kpoolno, iobstype, icodetype, &
                ihdr_min, ihdr_max, iall, &
                kret)

  if (kinfolen > 0) kinfo(:) = 0

  if (kret > 0) then
    CACTIVERETR = cdretr
    if (LLhopxx) then
!-- HOP, HOPTL and HOPAD
      CALL postproc_hopxx()
    else if (LLhretr) then
!-- HRETR called from screening, only.
      CALL postproc_hretr()
    else if (LLobsort) then
!-- A very special case: ECMA ==> CCMA or ECMASCR ==> ECMA creation
      CALL postproc_obsort()
      if ((cdretr /= 'OBSORT').or.(L_canari.and.(cdretr /= 'OBSORTCA'))) then
        itmp = index(cdretr,'_')
        if (itmp > 0) CACTIVERETR = '@'//cdretr(itmp+1:)
      endif
    else if (LLobs_boxes) then
!-- OBS_BOXES only
      CALL postproc_obs_boxes(kret)
    else if (LLmkglobstab) then
!-- MKGLOBSTAB only : Create MLNKH2SAT manually (a bit too much for ctxgetdb() !!)
      if (LLexecv(2)) CALL postproc_mkglobstab(kret)
    else if (LLblack) then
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
    if (LLobs_boxes) then
!-- OBS_BOXES only
      CALL postproc_obs_boxes(kret)
    endif
  endif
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
  infotrace(8) = iexecv
  infotrace(9) = idctx
  CALL codb_trace(ihandle,0,'GETDB('//trim(cdretr)//')',&
                  infotrace, 9)
endif

!$ CALL OML_UNSET_LOCK()

CONTAINS

!=================== Internal SUBROUTINEs ==========================

SUBROUTINE preproc_hopxx()
implicit none
LLexecv(5:8) = .FALSE.
if (LLRAD1C) then
  LLexecv(5) = .TRUE.   ! for 'sat_atovs'
else if (LLTOVCC) then
  LLexecv(6) = .TRUE.   ! for 'sat_rtovs'
  LLexecv(7) = .TRUE.   ! for 'sat_rtovs_mlev'
else if (LLSATOB) then
  LLexecv(8) = .TRUE.   ! for 'sat_satob'
endif
END SUBROUTINE preproc_hopxx

SUBROUTINE preproc_hretr()
implicit none
LLexecv(5:12) = .FALSE.
if (LLRAD1C) then
  LLexecv(5) = .TRUE.   ! for 'sathdr_screen_atovs'
else if (LLTOVCC) then
  LLexecv(6) = .TRUE.   ! for 'sathdr_screen_rtovs'
  LLexecv(7) = .TRUE.   ! for 'satbody_screen_rtovs'
  LLexecv(8) = .TRUE.   ! for 'satmlev_screen_rtovs'
else if (LLSSMI) then
  LLexecv(9) = .TRUE.   ! for 'sathdr_screen_ssmi'
  LLexecv(10) = .TRUE.  ! for 'satbody_screen_ssmi'
  LLexecv(11) = .TRUE.  ! for 'satmlev_screen_ssmi'
else if (LLSATOB) then
  LLexecv(12) = .TRUE.  ! for 'sathdr_screen_satob'
endif
END SUBROUTINE preproc_hretr

SUBROUTINE preproc_black()
implicit none
!if (kversion == 1) then  ! 'BLACK' version/case #1
  LLexecv(5:7) = .FALSE. ! Deactivate views 5..7, except for ...
  if (LLRAD1C) then
    LLexecv(5) = .TRUE.  ! ... 'black_atovs...'
  else if (LLTOVCC) then
    LLexecv(6) = .TRUE.  ! ... 'black_rtovs...'
  else if (LLSATOB) then
    LLexecv(7) = .TRUE.  ! ... 'black_satob...'
  endif
!endif
END SUBROUTINE preproc_black


SUBROUTINE preproc_obatabs(ldskipthis)
implicit none
logical, intent(out) :: ldskipthis
logical LLeCMA, LLCCMA
LLeCMA = (CACTIVEDB == 'ECMA' .or. CACTIVEDB == 'ECMASCR')
LLCCMA = (CACTIVEDB == 'CCMA')
ldskipthis = (.not. LLeCMA .and. .not. LLCCMA)
if (.not.allocated(LLdone_obatabs) .and. & 
    (LLeCMA .or. LLCCMA)) then
  allocate(LLdone_obatabs(-1:JPMAXTSLDB,2))
  LLdone_obatabs(:,:) = .FALSE.
endif
itmp = 0
if ( ktslot == -1 .or. &
    (ktslot >= 1 .and. ktslot <= JPMAXTSLDB)) then
  if (LLeCMA) then
    itmp = 1
  else if (LLCCMA) then
    itmp = 2
  endif
  if (.NOT.LSCREEN .AND. itmp > 0) then
    ldskipthis = LLdone_obatabs(ktslot, itmp)
    LLdone_obatabs(ktslot, itmp) = .TRUE.
  endif
endif
END SUBROUTINE preproc_obatabs


SUBROUTINE preproc_ecset(ldskipthis)
implicit none
logical, intent(out) :: ldskipthis
logical LLeCMA, LLCCMA
LLeCMA = (CACTIVEDB == 'ECMA' .or. CACTIVEDB == 'ECMASCR')
LLCCMA = (CACTIVEDB == 'CCMA')
ldskipthis = (.not. LLeCMA .and. .not. LLCCMA)
if (.not.allocated(LLdone_ecset) .and. & 
    (LLeCMA .or. LLCCMA)) then
  allocate(LLdone_ecset(-1:JPMAXTSLDB,2))
  LLdone_ecset(:,:) = .FALSE.
endif
itmp = 0
if ( ktslot == -1 .or. &
    (ktslot >= 1 .and. ktslot <= JPMAXTSLDB)) then
  if (LLeCMA) then
    itmp = 1
  else if (LLCCMA) then
    itmp = 2
  endif
  if (.NOT.LSCREEN .AND. itmp > 0) then
!-- ldskipthis = LLdone_ecset(ktslot, itmp)  ! Commented out 1-Sep-2000/SS
    ldskipthis = .FALSE.   ! Never skip ECSET (may be wrong in case of few obs.)
    if (ktslot == -1 .and. NACTIM >= 1 .and. NACTIM <= JPMAXTSLDB) then
      LLdone_ecset(1:NACTIM, itmp) = .TRUE.
    endif
  endif
endif
END SUBROUTINE preproc_ecset


SUBROUTINE preproc_tc(ldskipthis)
USE yomcosjo, only : LTC, NTCOBS
implicit none
logical, intent(out) :: ldskipthis
logical LLeCMA, LLCCMA
LLeCMA = (CACTIVEDB == 'ECMA' .or. CACTIVEDB == 'ECMASCR')
LLCCMA = (CACTIVEDB == 'CCMA')
ldskipthis = (.not. LLeCMA .and. .not. LLCCMA)
if (.not.allocated(LLdone_tc) .and. & 
    (LLeCMA .or. LLCCMA)) then
  allocate(LLdone_tc(0:0,2))
  LLdone_tc(:,:) = .FALSE.
endif  
if (.not.LTC)                            ldskipthis = .TRUE.
if (cdretr == 'COMTC' .and. NTCOBS == 0) ldskipthis = .TRUE.
itmp = 0
if (LLeCMA) then
  itmp = 1
else if (LLCCMA) then
  itmp = 2
endif
if (cdretr == 'SETTC' .AND. itmp > 0) then
  ldskipthis = LLdone_tc(0, itmp)
  if (NACTIM >= 1 .and. NACTIM <= JPMAXTSLDB) then
!== Postpone SETTC after ECSET has been performed for all
!   NACTIM timeslots (one-by-one or all in one go)
!   This has to be done this since the ABNOB's are not necessarely yet updated
!   when the SETTC is called (for the first time) in SUOBS
    if (.not.allocated(LLdone_ecset) .and. & 
        (LLeCMA .or. LLCCMA)) then
      allocate(LLdone_ecset(-1:JPMAXTSLDB,2))
      LLdone_ecset(:,:) = .FALSE.
    endif
    if (.not. ALL(LLdone_ecset(1:NACTIM, itmp))) ldskipthis = .TRUE.
  endif
endif
if (itmp > 0 .and. .not. ldskipthis) then
  LLdone_tc(0, itmp) = .TRUE.
endif
END SUBROUTINE preproc_tc

SUBROUTINE postproc_hopxx()
implicit none
logical LLabort
if (LLRAD1C) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
else if (LLTOVCC) then
  SATSLEV => SATHDR
endif
LLabort = ( NROWS_ROBHDR /= NROWS_SATHDR .and. &
           (LLRAD1C .or. LLTOVCC))
if (LLabort) CALL abortdb('GETDB(HOP)',&
      'ROBHDR & SATHDR lengths disagree', kversion)
END SUBROUTINE postproc_hopxx

SUBROUTINE postproc_hretr()
implicit none
logical LLabort
if (LLRAD1C) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
else if (LLSSMI) then
  SATSLEV => SATHDR
else if (LLTOVCC) then
  SATSLEV => SATHDR
  SATPRED => SATHDR
endif
LLabort = ( NROWS_ROBHDR /= NROWS_SATHDR .and. &
           (LLRAD1C .or. LLSSMI .or. LLTOVCC))
if (LLabort) CALL abortdb('GETDB(HRETR)','ROBHDR & SATHDR lengths disagree', kversion)
END SUBROUTINE postproc_hretr

SUBROUTINE postproc_black()
implicit none
logical LLabort
LLabort = (ANY(LLexecv(5:7)) .and. NROWS_ROBHDR /= NROWS_SATHDR)
if (LLabort) CALL abortdb('GETDB(BLACK)','ROBHDR & SATHDR lengths disagree', kversion)
END SUBROUTINE postproc_black


SUBROUTINE postproc_obsort()
USE yomdb, ONLY : L_canari
implicit none
INTEGER_M jloop, ilen, ipa, ich, iret
INTEGER_M, allocatable :: iparent(:)
character(len=20) cla
character*9 maxobsort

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
         else if (kcodetype == NSTRO3) then
            cla = 'obsort_reo3'
         else if (kcodetype == NSSMI) then
            cla = 'obsort_ssmi'
         else if (kcodetype == NGTHR1 .or. &
                  kcodetype == NGTHR2) then
            cla = 'obsort_rtovs'
         endif
      else if (kobstype == NSATOB) then
         cla = 'obsort_satob'
      else if (kobstype == NSCATT) then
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
  CALL lnkdb(iparent, ipa, MOBSU(1,MDBONM), ich, MLNKH2B, iret)
  deallocate(iparent)

  DO JLOOP=1,NROWS_ROBSU
     ILEN = MLNKH2B(JLOOP+1) - MLNKH2B(JLOOP)
     ROBSU(JLOOP, MLNK_HDR2BODY(1)) = 0
     ROBSU(JLOOP, MLNK_HDR2BODY(2)) = ILEN
     ROBSU(JLOOP, MLNK_HDR2ERRSTAT(1)) = 0
     ROBSU(JLOOP, MLNK_HDR2ERRSTAT(2)) = ILEN
     ROBSU(JLOOP, MLNK_HDR2UPDATE(1)) = 0
     ROBSU(JLOOP, MLNK_HDR2UPDATE(2)) = ILEN
     ROBSU(JLOOP, MLNK_HDR2SAT(1)) = 0
!    ROBSU(JLOOP, MLNK_HDR2SAT(2)) = <LEAVE UNCHANGED>
  ENDDO

  if (associated(MOBSU)) then
    deallocate(MOBSU)
    nullify(MOBSU)
  endif
  if (associated(MLNKH2B)) then
    deallocate(MLNKH2B)
    nullify(MLNKH2B)
  endif

else if (cdretr == trim(maxobsort)//'INDEX') then
  DO JLOOP=1,NROWS_ROBSU
     ROBSU(JLOOP, MLNK_INDEX2HDR(1)) = 0
!    ROBSU(JLOOP, MLNK_INDEX2HDR(2)) = <LEAVE UNCHANGED>
  ENDDO

else if (cdretr == 'OBSORT_SAT') then
  DO JLOOP=1,NROWS_ROBSU
     ROBSU(JLOOP, MLNK_SAT2ATOVS(1)) = 0
!    ROBSU(JLOOP, MLNK_SAT2ATOVS(2)) = <LEAVE UNCHANGED>
     ROBSU(JLOOP, MLNK_SAT2RTOVS(1)) = 0
!    ROBSU(JLOOP, MLNK_SAT2RTOVS(2)) = <LEAVE UNCHANGED>
  ENDDO
     ROBSU(jloop, MLNK_SAT2REO3(1)) = 0
!    ROBSU(jloop, MLNK_SAT2REO3(2)) = <leave unchanged>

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

else if (cdretr == 'OBSORT_SATHDR') then

  if (LLtarget_is_ECMA) then
!== ECMASCR --> ECMA
    if (cla == 'obsort_atovs') then
       DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(2)) =  <LEAVE UNCHANGED>
       ENDDO
    else if (cla == 'obsort_rtovs') then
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
    else if (cla == 'obsort_ssmi') then
       DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_BODY(2)) =  <LEAVE UNCHANGED>
          ROBSU(JLOOP, MLNK_SSMI2SSMI_SLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_SLEV(2)) =  <LEAVE UNCHANGED>
          ROBSU(JLOOP, MLNK_SSMI2SSMI_MLEV(1)) = 0
!         ROBSU(JLOOP, MLNK_SSMI2SSMI_MLEV(2)) =  <LEAVE UNCHANGED>
       ENDDO
    else if (cla == 'obsort_scatt') then
       DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(1)) = 0
!         ROBSU(JLOOP, MLNK_SCATT2SCATT_BODY(2)) =  <LEAVE UNCHANGED>
       ENDDO
    else if (cla == 'obsort_satob') then
       continue ! No sub-tables
    endif
  else
!== ECMA --> CCMA (not all tables that are in ECMA are available in CCMA)
    if (cla == 'obsort_atovs') then
       DO JLOOP=1,NROWS_ROBSU
          ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(1)) = 0
!         ROBSU(JLOOP, MLNK_ATOVS2ATOVS_PRED(2)) =  <LEAVE UNCHANGED>
       ENDDO
    else if (cla == 'obsort_rtovs') then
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

END SUBROUTINE postproc_obsort


SUBROUTINE postproc_obs_boxes(krows)
USE odbmp, only : ODBMP_global, ODBMP_myproc, ODBMP_nproc
implicit none
INTEGER_M, intent(in) :: krows
INTEGER_M IOBSTYP(ODBMP_nproc, ktslot, kobstype)
INTEGER_M imyproc, inproc, jroc, jloop, jts, jot, i

imyproc = ODBMP_myproc
inproc  = ODBMP_nproc

IOBSTYP(:,:,:) = 0

jroc = imyproc
do jloop=1,krows
  jts = MOBSU(jloop, MDB_TSLOT_AT_INDEX)
  jot = MOBSU(jloop, MDBOTP)
  IOBSTYP(jroc,jts,jot) = IOBSTYP(jroc,jts,jot) + 1
enddo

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
END SUBROUTINE postproc_obs_boxes


SUBROUTINE postproc_mkglobstab(krows)
USE YOMCMHDR, ONLY : NCDTBP, NCDTOC
implicit none
INTEGER_M, intent(in) :: krows
INTEGER_M :: i, j, iobstype, icodetype
if (associated(MLNKH2SAT)) then
  deallocate(MLNKH2SAT)
  nullify(MLNKH2SAT)
endif
allocate(MLNKH2SAT(krows+1))  ! The length by definition : NROWS_ROBHDR plus 1
MLNKH2SAT(:) = UNDEFDB
i = 0
do j=1,krows
  iobstype = ROBSU(j,MDBOTP)
  icodetype = ROBSU(j,MDBOCH)
  icodetype = IBITS(icodetype, NCDTBP, NCDTOC)
  if (iobstype == NSATEM .and. icodetype == NGTHRB) THEN
    i = i + 1
    MLNKH2SAT(j) = i  ! The i'th entry to the SATPRED(i,:)
  endif
enddo
!write(0,*)'postproc_mkglobstab: krows, i, NROWS_SATPRED=',krows, i, NROWS_SATPRED
END SUBROUTINE postproc_mkglobstab

END SUBROUTINE getdb
