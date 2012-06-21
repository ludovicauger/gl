SUBROUTINE update_ddr_odb(log_io, cdname_in, cdname_out, &
                          kandat, kantim)

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXOTP
USE YOMCT0B, ONLY : LECMWF
USE YOMCMDDR , ONLY :  NLENCD1  ,NLENCD2   ,NCD1CT   ,NCD1CD  ,NCD1OT,&
            &NCD1OD   ,NCD1DR   ,NCD1MR   ,NCD1RM   ,NCD1MOT  ,&
            &NCD1TO   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,&
            &NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,&
            &NCD1SC   ,NCD1NRR  ,NCD1NSSM ,NCD1NRO3 ,NCD1AL   ,&
            &NCD1NAT  ,NCD1OT   ,NCD1OD   ,NCD1NPU  ,NCD11DS  ,&
	    &NCD11DL  ,NCD11DV  ,NCD11DSA ,NCD11DLA ,NCD11DVS
USE YOMDB , ONLY   : MDBOTP, MDBOCH, MLNK_hdr2body, MDB_bulkdata_AT_ddrs
USE YOMDB , ONLY   : MOBHDR, ROBDDR
USE YOMDB , ONLY   : MDIDB, NPOOLSDB
USE YOMDB, ONLY : NROWS_MOBHDR
USE YOMCMHDR, ONLY : NCDTBP   ,NCDTOC
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
            &NSTRO3   ,NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,&
            &NPAOB    ,NSCATT   ,NRARAD
USE YOMCMA, ONLY : NMXCRL, NRESUPD, NO1DVSLV, NO1DVLV, NO1DVVA,&
	    &NO1DVSLVA, NO1DVLVA, NO1DVVAA

IMPLICIT NONE

INTEGER_M       , intent(in) :: log_io, kandat, kantim
character(len=*), intent(in) :: cdname_in, cdname_out

! === END OF INTERFACE BLOCK ===

INTEGER_M :: j, obs_type, max_obstype, code_type
INTEGER_M :: max_report_len, report_len
INTEGER_M :: SATEM_NONRAD, SATEM_RAD, SATEM_ARAD,SATEM_SSMI, SATEM_REO3
INTEGER_M :: Creation_Time, Creation_Date, numpools, ipoolno
INTEGER_M :: itime(8), ilev, cmalength, info(2), ireps
INTEGER_M :: nobs(JPMXOTP), lenddr, iret, jpool
INTEGER_M :: IREPLEN, ICOBSQNO, ICCDSQNO, IOFF
INTEGER_M :: IHEADFL, IHEADOL, IHEADERL
INTEGER_M :: IBODYEFL, IBODYERL, IBODYETL, IBODYEL
REAL_B    :: ZREPORT(NMXCRL), ZINFO
INTEGER_M :: IREPORT(NMXCRL)
INTEGER_M, allocatable :: mypools(:)

REAL_B :: zddr(NLENCD1+NLENCD2)

write(log_io,*)'=== UPDATE_DDR_ODB : NMXCRL=',NMXCRL

lenddr = size(zddr)

!-----------------------------------------------------------------------
!**   Get reasonable defaults from pool#1 at cdname_in database

CALL setactivedb(cdname_in)
ipoolno = 1
iret = 0
CALL GETDB('OBSORT_DDRS', 0, iret, info, 0, ZINFO, 0, &
            MDIDB, MDIDB, ipoolno, MDIDB, MDIDB)

if (iret /= lenddr) then
  CALL abortdb('UPDATE_DDR_ODB','Unable to fetch the OBSORT_DDRS',iret)
endif

zddr(1:lenddr) = ROBDDR(1:lenddr,MDB_bulkdata_AT_ddrs)
NRESUPD  = zddr(NCD1NPU)
NO1DVSLV = zddr(NCD11DS); NO1DVLV  = zddr(NCD11DL); NO1DVVA  = zddr(NCD11DV)
NO1DVSLVA = zddr(NCD11DSA); NO1DVLVA = zddr(NCD11DLA); NO1DVVAA = zddr(NCD11DVS)

iret = 0
CALL PUTDB('OBSORT_DDRS', 0, iret, info, 0, ZINFO, 0)

!-----------------------------------------------------------------------
!** For each LOCALLY owned pool :
!   (1) Get obstype, codetype and no. of body entries
!   (2) Update ZDDR and pass it to ROBDDR
!   (3) Create DDRS for the current pool

CALL setactivedb(cdname_out)

CALL mypoolsdb(mypools, 0, numpools)
allocate(mypools(numpools))
CALL mypoolsdb(mypools, size(mypools), numpools)

do jpool=1,numpools
  ipoolno = mypools(jpool)

  iret = 0
  CALL GETDB('UPDATE_DDRS', 0, iret, info, 0, ZINFO, 0, &
              MDIDB, MDIDB, ipoolno, MDIDB, MDIDB)

  ireps = iret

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
!**   Get date & time

!--   Thanks to a hint provided by Jean-Francois Estrade (Wed, 24 Sep 97 16:24)
  CALL DATE_AND_TIME (values=ITIME)
  Creation_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
  Creation_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)

  zddr(NCD1CT) = Creation_Time
  zddr(NCD1CD) = Creation_Date

!-----------------------------------------------------------------------
!**   Gather information for DDR

  do j=1,NROWS_MOBHDR
    obs_type = MOBHDR(j,MDBOTP)
    if ( obs_type < 1 .or. obs_type > JPMXOTP) then
      write(0,*)'UPDATE_DDR_ODB: Invalid obs_type=',obs_type,' found in row#',j
      CALL abortdb('UPDATE_DDR_ODB','Invalid obs_type',obs_type)
    endif

    max_obstype = max(max_obstype, obs_type)
    nobs(obs_type) = nobs(obs_type) + 1
    code_type  = MOBHDR(j,MDBOCH)
    code_type  = IBITS(code_type,NCDTBP,NCDTOC)

    if (obs_type == NSATEM) then
      if (code_type == NSTMCD .or. code_type == NSTOVS) then
        SATEM_NONRAD = SATEM_NONRAD + 1
      else if (code_type == NGTHR2.or. code_type == NGTHR1) then
        SATEM_RAD    = SATEM_RAD + 1
      else if (code_type == NGTHRB)                     then
        SATEM_ARAD   = SATEM_ARAD + 1
      else if (code_type == NSSMI )                     then
        SATEM_SSMI   = SATEM_SSMI + 1
      else if (code_type == NSTRO3 )                    then
        SATEM_REO3   = SATEM_REO3 + 1
      else
        write(0,*)'UPDATE_DDR_ODB: Invalid SATEM code_type=',code_type,&
                  ' found in row#',j
        CALL abortdb('UPDATE_DDR_ODB','Invalid SATEM code_type',code_type)
      endif
    endif

    if (LECMWF) then
      CALL ODB2ECMA_LEN(&
          log_io, &
          obs_type, code_type, &
          ICOBSQNO, ICCDSQNO, &
          IHEADFL, IHEADOL, IHEADERL, &
          IBODYEFL, IBODYERL, IBODYETL, IBODYEL)

      CALL GETHEAD(obs_type, code_type, ICOBSQNO, ICCDSQNO,&
                   IREPORT, ZREPORT, IHEADFL, IHEADOL, IHEADERL)
    else
      CALL o2e_initlong(obs_type, code_type, IREPORT, IHEADERL, IBODYEL)
    endif
    ilev = MOBHDR(j,MLNK_hdr2body(2))

    report_len = IHEADERL + ilev * IBODYEL
    max_report_len = max(max_report_len, report_len)

    cmalength = cmalength + report_len
  enddo

  zddr(NCD1DR)   = NROWS_MOBHDR
  zddr(NCD1MR)   = max_report_len
  zddr(NCD1RM)   = max_report_len
!---  zddr(NCD1TM)   = NUM_TIME_SLOTS
  zddr(NCD1MOT)  = max_obstype
  zddr(NCD1TO)   = ireps
  zddr(NCD1NSY)  = nobs(NSYNOP)
  zddr(NCD1NAI)  = nobs(NAIREP)
  zddr(NCD1NSA)  = nobs(NSATOB)
  zddr(NCD1NDB)  = nobs(NDRIBU)
  zddr(NCD1NTE)  = nobs(NTEMP)
  zddr(NCD1NPI)  = nobs(NPILOT)
  zddr(NCD1NSM)  = SATEM_NONRAD
  zddr(NCD1NT)   = SATEM_RAD
  zddr(NCD1NAT)  = SATEM_ARAD
  zddr(NCD1NSSM) = SATEM_SSMI
  zddr(NCD1NRO3) = SATEM_REO3
  zddr(NCD1NPA)  = nobs(NPAOB)
  zddr(NCD1SC)   = nobs(NSCATT)
  zddr(NCD1NRR)  = nobs(NRARAD)
  zddr(NCD1AL)   = cmalength
  zddr(NCD1OT)   = kantim
  zddr(NCD1OD)   = kandat

!-- Deactivate space reserved by OBSORT_COUNT
  iret = 0
  CALL PUTDB('UPDATE_DDRS', 0, iret, info, 0, ZINFO, 0)

!-- Handle the remaining tables (DDRS & DESC)

  CALL shuffle_rest(ipoolno, kandat, kantim, lenddr, ireps, zddr)

enddo ! jpool=1,numpools

deallocate(mypools)

END SUBROUTINE update_ddr_odb
