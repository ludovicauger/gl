SUBROUTINE initddrs(log_io, KPOOLNO, KANDAT, KANTIM, knmxupd, kpools, &
 & tsl, knumtsl, pddr, kddr, LDddr_init) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARCMA   , ONLY : JPMXOTP
USE YOMCMDDR
USE YOMDB
USE YOMCMHDR, ONLY : NCDTBP   ,NCDTOC
USE YOMCOCTP
USE YOMCMA
USE odbmp
USE YOMSTDIN , ONLY : TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS
USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD,TIME_SLOT_HHMMSS
use yomct0b, only : lecmwf

implicit none
INTERFACE
#include "abortdb.h"
#include "getdb.h"
#include "putdb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: log_io, KPOOLNO, KANDAT, KANTIM
INTEGER(KIND=JPIM), intent(in) :: knmxupd, kpools, knumtsl, kddr
INTEGER(KIND=JPIM), intent(in) :: tsl(0:knumtsl,2)
INTEGER(KIND=JPIM) :: iddr1(NLENCD1),iddr2(NLENCD2)
REAL(KIND=JPRB) ::    zddr1(NLENCD1),zddr2(NLENCD2)
REAL(KIND=JPRB), intent(inout) :: pddr(kddr)
logical, intent(in)   :: LDddr_init
INTEGER(KIND=JPIM) :: j, obs_type, max_obstype, code_type, t
INTEGER(KIND=JPIM) :: max_report_len, report_len
INTEGER(KIND=JPIM) :: SATEM_NONRAD, SATEM_RAD, SATEM_ARAD,SATEM_SSMI, SATEM_REO3
INTEGER(KIND=JPIM) :: Creation_Time, Creation_Date
INTEGER(KIND=JPIM) :: itime(8), ilev, cmalength, info(2), ireps, iversion
INTEGER(KIND=JPIM) :: nobs(JPMXOTP), iret
INTEGER(KIND=JPIM) :: IREPLEN, ICOBSQNO, ICCDSQNO, IOFF
INTEGER(KIND=JPIM) :: IHEADFL, IHEADOL, IHEADERL
INTEGER(KIND=JPIM) :: IBODYEFL, IBODYERL, IBODYETL, IBODYEL
INTEGER(KIND=JPIM) :: iintSTA, iintend, ichrsta, ichrend, jpr
REAL(KIND=JPRB)    :: ZREPORT(NMXCRL), ZINFO(0)
INTEGER(KIND=JPIM) :: IREPORT(NMXCRL)
LOGICAL   :: LLNEWDDRSTY
LOGICAL,save :: LLfirst_time = .true.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!write(log_io,*)'=== INITDDRS : KPOOLNO,NMXCRL,KDDR,NLENCD1,NLENCD2=',&
!                               KPOOLNO,NMXCRL,KDDR,NLENCD1,NLENCD2

IF (LHOOK) CALL DR_HOOK('INITDDRS',0,ZHOOK_HANDLE)
if (kddr /= NLENCD1 + NLENCD2) then
  CALL abortdb('INITDDRS','Invalid DDR-length',kddr)
endif

!== Fill in @ddrs (... we need more entries; for instance DDR#2 not covered yet ...)

!-----------------------------------------------------------------------
!** For each LOCALLY owned pool :
!   (1) Get obstype, codetype and no. of body entries
!   (2) Update PDDR and pass it to ROBDDR
!   (3) Create DDRS for the current pool

iret = 0
iversion = 0
CALL GETDB('UPDATE_DDRS', iversion, iret, &
 & info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, kpoolno, MDIDB, MDIDB, MDIDB) 

ireps = iret

LLNEWDDRSTY = .TRUE.
if (LLfirst_time) then
  IF(LLNEWDDRSTY) THEN
    write(log_io,'('' INITDDRS; NEW STYLE DDR CREATION IS ON '')')
  else
    write(log_io,'('' INITDDRS; OLD STYLE DDR CREATION IS ON '')')
  endif
  LLfirst_time = .false.
endif
if (LDddr_init) then
  IDDR1(:) = 0
  ZDDR1(:) = 0
  IDDR2(:) = 0
  ZDDR2(:) = 0
  PDDR (:) = 0
endif

!-----------------------------------------------------------------------
!**   Get date & time

CALL DATE_AND_TIME (values=ITIME)
Creation_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
Creation_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)

!if(.not.llnewddrsty) then
!  pddr(NCD1CT) = Creation_Time
!  pddr(NCD1CD) = Creation_Date
!endif

!-----------------------------------------------------------------------
!**   Timeslot etc. infos

!if(.not.llnewddrsty) then
!  pddr(NCD1SQ) = 1

!  PDDR(1) = NLENCD1
!  PDDR(1+NLENCD1) = NLENCD2
!  pddr(NCD1ND)   = 2 ! NO. OF DDRS
!  pddr(NCD1LD)   = max(NLENCD1, NLENCD2)

!  pddr(NCD1NPU)  = knmxupd

!  pddr(NCD1NF)   = kpools
!  pddr(NCD1TM)   = knumtsl

!  PDDR(NCD1TSL_NUMSLOTS) = knumtsl
!  PDDR(NCD1TSL_WORDS) = NTSL_STEPSIZE

!  PDDR(NCD1TSL_INIT_DATE) = TIME_INIT_YYYYMMDD
!  PDDR(NCD1TSL_INIT_TIME) = TIME_INIT_HHMMSS

!  do t=1,knumtsl
!    j = (t-1)*NTSL_STEPSIZE
!    PDDR(NCD1TSL_TIMESLOT_NO + j) = t
!    PDDR(NCD1TSL_END_DATE + j) = tsl(t,1)
!    PDDR(NCD1TSL_END_TIME + j) = tsl(t,2)
!  enddo
!endif

cmalength = 0
max_obstype = 0
max_report_len = 0
nobs(:) = 0
SATEM_NONRAD = 0
SATEM_RAD = 0
SATEM_ARAD = 0
SATEM_SSMI = 0
SATEM_REO3 = 0

!-----------------------------------------------------------------------
!**   Gather additional information for DDR (mainly #1)

do j=1,NROWS_MOBHDR
  obs_type = MOBHDR(j,MDBOTP)
  if ( obs_type < 1 .or. obs_type > JPMXOTP) then
    write(0,*)'INITDDRS: Invalid obs_type=',obs_type,' found in row#',j
    CALL abortdb('INITDDRS','Invalid obs_type',obs_type)
  endif

  max_obstype = max(max_obstype, obs_type)
  nobs(obs_type) = nobs(obs_type) + 1
! code_type  = MOBHDR(j,MDBOCH)
! code_type  = IBITS(code_type,NCDTBP,NCDTOC)
  code_type  = MOBHDR(j,MDB_CODETYPE_AT_HDR)

  if (obs_type == NSATEM) then
    if (code_type == NSTMCD .or. code_type == NSTOVS) then
      SATEM_NONRAD = SATEM_NONRAD + 1
    ELSEIF (code_type == NGTHR2.or. code_type == NGTHR1) then
      SATEM_RAD    = SATEM_RAD + 1
    ELSEIF (code_type == NGTHRB)                     then
      SATEM_ARAD   = SATEM_ARAD + 1
    ELSEIF (code_type == NSSMI )                     then
      SATEM_SSMI   = SATEM_SSMI + 1
    ELSEIF (code_type == NSTRO3 )                    then
      SATEM_REO3   = SATEM_REO3 + 1
    else
      write(0,*)'INITDDRS: Invalid SATEM code_type=',code_type,&
       & ' found in row#',j 
      CALL abortdb('INITDDRS','Invalid SATEM code_type',code_type)
    endif
  endif

  if (LECMWF) then
!-- old stuff; not needed in CMA-less environment
!    CALL ODB2ECMA_LEN(&
!        log_io, &
!        obs_type, code_type, &
!        ICOBSQNO, ICCDSQNO, &
!        IHEADFL, IHEADOL, IHEADERL, &
!        IBODYEFL, IBODYERL, IBODYETL, IBODYEL)
!
!    CALL GETHEAD(obs_type, code_type, ICOBSQNO, ICCDSQNO,&
!                 IREPORT, ZREPORT, IHEADFL, IHEADOL, IHEADERL)
    IHEADERL = 0
    IBODYEL = 0
  else
    CALL o2e_initlong(obs_type, code_type, IREPORT, IHEADERL, IBODYEL)
  endif

  ilev = MOBHDR(j,MLNK_HDR2BODY(2))

  report_len = IHEADERL + ilev * IBODYEL
  max_report_len = max(max_report_len, report_len)

  cmalength = cmalength + report_len
enddo


!-----------------------------------------------------------------------
!**   DDR CREATION

if(.not.llnewddrsty) then

!**   OLD STYLE

!**   date & time
  pddr(NCD1CT) = Creation_Time
  pddr(NCD1CD) = Creation_Date

!**   Timeslot etc. infos
  pddr(NCD1SQ) = 1

  PDDR(1) = NLENCD1
  PDDR(1+NLENCD1) = NLENCD2
  pddr(NCD1ND)   = 2 ! NO. OF DDRS
  pddr(NCD1LD)   = max(NLENCD1, NLENCD2)

  pddr(NCD1NPU)  = knmxupd

  pddr(NCD1NF)   = kpools
  pddr(NCD1TM)   = knumtsl

  PDDR(NCD1TSL_NUMSLOTS) = knumtsl
  PDDR(NCD1TSL_WORDS) = NTSL_STEPSIZE

  PDDR(NCD1TSL_INIT_DATE) = TIME_INIT_YYYYMMDD
  PDDR(NCD1TSL_INIT_TIME) = TIME_INIT_HHMMSS

  do t=1,knumtsl
    j = (t-1)*NTSL_STEPSIZE
    PDDR(NCD1TSL_TIMESLOT_NO + j) = t
    PDDR(NCD1TSL_END_DATE + j) = tsl(t,1)
    PDDR(NCD1TSL_END_TIME + j) = tsl(t,2)
  enddo

!**   Gathered infos
  pddr(NCD1DR)   = NROWS_MOBHDR
  pddr(NCD1MR)   = max_report_len
  pddr(NCD1RM)   = max_report_len
  pddr(NCD1MOT)  = max_obstype
  pddr(NCD1TO)   = ireps
  pddr(NCD1NSY)  = nobs(NSYNOP)
  pddr(NCD1NAI)  = nobs(NAIREP)
  pddr(NCD1NSA)  = nobs(NSATOB)
  pddr(NCD1NDB)  = nobs(NDRIBU)
  pddr(NCD1NTE)  = nobs(NTEMP)
  pddr(NCD1NPI)  = nobs(NPILOT)
  pddr(NCD1NSM)  = SATEM_NONRAD
  pddr(NCD1NT)   = SATEM_RAD
  pddr(NCD1NAT)  = SATEM_ARAD
  pddr(NCD1NSSM) = SATEM_SSMI
  pddr(NCD1NRO3) = SATEM_REO3
  pddr(NCD1NPA)  = nobs(NPAOB)
  pddr(NCD1SC)   = nobs(NSCATT)
  pddr(NCD1NRR)  = nobs(NRARAD)
  pddr(NCD1AL)   = cmalength
  pddr(NCD1OT)   = KANTIM
  pddr(NCD1OD)   = KANDAT

!**   NEW STYLE

else
  CALL ODBDDR1(log_io,MDIDB,&
   & Creation_Date,Creation_Time,KANDAT,KANTIM,&
   & knmxupd,kpools,knumtsl,1,max_obstype,&
   & TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,tsl,&
   & iddr1,zddr1,NLENCD1,&
   & NROWS_MOBHDR,max_report_len,max_report_len,ireps,&
   & nobs(NSYNOP),nobs(NAIREP),nobs(NSATOB),nobs(NDRIBU),&
   & nobs(NTEMP),nobs(NPILOT),SATEM_NONRAD,SATEM_RAD,SATEM_ARAD,&
   & nobs(NPAOB),nobs(NSCATT),nobs(NRARAD),SATEM_SSMI,SATEM_REO3,&
   & cmalength) 
  iIntSTA = 1
  iIntEnD = iddr1(NCD1IL)
  ichrsta = iddr1(NCD1IL)+iddr1(NCD1LFS)+1
  ichrend = NLENCD1
  zddr1(iintSTA:iintend) = iddr1(iintSTA:iintend)
  zddr1(ichrsta:ichrend) = iddr1(ichrsta:ichrend)

  CALL ODBDDR2(log_io,MDIDB,&
   & iddr2,zddr2,NLENCD2,&
   & 15,15,15) 
  iIntSTA = 1
  iIntEnD = iddr2(NCD2IL)
  ichrsta = iddr2(NCD2IL)+iddr2(NCD2LFS)+1
  ichrend = NLENCD2
  zddr2(iintSTA:iintend) = iddr2(iintSTA:iintend)
  zddr2(ichrsta:ichrend) = iddr2(ichrsta:ichrend)

  pddr (1:NLENCD1) = zddr1(1:NLENCD1)
  pddr (NLENCD1+1:NLENCD1+NLENCD2) = zddr2(1:NLENCD2)
endif

!do jpr = 1 , NLENCD1
!  write(log_io,'('' '',i4,1x,f15.2)') jpr,pddr(jpr)
!enddo
!do jpr = NLENCD1+1 , NLENCD1+NLENCD2
!  write(log_io,'('' '',2(i4,1x),1x,f15.2)') jpr,jpr-NLENCD1,pddr(jpr)
!enddo

iret = 0
iversion = 0
CALL PUTDB('UPDATE_DDRS', iversion, iret, &
 & info, 0, ZINFO, 0) 
IF (LHOOK) CALL DR_HOOK('INITDDRS',1,ZHOOK_HANDLE)

END SUBROUTINE initddrs
