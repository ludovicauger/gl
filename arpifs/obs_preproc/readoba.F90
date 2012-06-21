SUBROUTINE READOBA

!*    ROUTINE TO READ AND EXTRACT OBSERVATIONS FROM OBS. (CMA) ARRAY
!     FILE

!          PER UNDEN         ECMWF          11/4 1989
!          DRASKO VASILJEVIC                06/03/1990

!**   METHOD
!     ------

!      THE OBS. (CMA) ARRAY FILE IS READ.

!**   INTERFACE
!     ---------

!     CALL READOBA()

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!        D. VASILJEVIC 23/05/91 : INTRODUCTION OF PROPER TIME SLOTS
!        D. VASILJEVIC 19/02/92 : INTRODUCTION OF OBS. FILE NAMES
!        H. JARVINEN   95/09/20 : NEW CMA- FILE FORMAT
!        M. HAMRUD     16/09/95 : NEW CMA FORMAT
!        M.HAMRUD      15/10/96 : 4-D VAR
!        S. Saarinen   14/11/97 : Support for the new CMA I/O-library
!        S. Saarinen    4/11/98 : Explicit CMA flp validity check added
!        D.Dent        00-09-01 : convert from MPE to MPL
!        C. Payan      13/04/07 : LMKCMARPL becomes a 2D array

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LALLOPR  ,LSCREEN  ,LCANARI
USE YOMCT0B, ONLY : LECMWF
USE YOMOBA   , ONLY : ROBDD1   ,ROBDD2   ,MOBDD1   ,&
 & MOBDD2   ,COBDD1   ,COBDD2  
USE YOMCMDDR
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDB
USE YOMCMA   , ONLY : LECFIO   ,NRESUPD
USE MPL_MODULE
USE YOMMP    , ONLY : MYPROC
USE YOMOBS   , ONLY : LMKCMARPL, LRPLSWAPOUT

IMPLICIT NONE

REAL(KIND=JPRB) :: ZDDRS (NLENCD1+NLENCD2)
INTEGER(KIND=JPIM) :: INFO(2)
LOGICAL :: LLP
INTEGER(KIND=JPIM) :: IRET,ILENDDRS
INTEGER(KIND=JPIM) :: IPT
INTEGER(KIND=JPIM) :: IU
INTEGER(KIND=JPIM) :: J
INTEGER(KIND=JPIM) :: ICHUNKS, JCHUNK
character(len=20) ::  CL_dbname, CL_dbmode
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
REAL(KIND=JPRB) :: ZINFO(0)
character(len=1) ::  CL_print_ddrs
INTEGER(KIND=JPIM) :: imxupd, inantim, inandat
INTEGER(KIND=JPIM) :: itslots, ileft_margin, iright_margin
INTEGER(KIND=JPIM) :: i_date, i_time, ioffset, iref0 , iref
character(len=20) ::  clenv
LOGICAL   :: LLSAVE, LLSWAPOUT
INTEGER(KIND=JPIM) :: inproca, inprocb, idummy, ienv
logical :: LLdummy
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
#include "opendb.h"
#include "shuffle_odb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "convddr.intfb.h"

#include "openmp_obs.h"
!     ------------------------------------------------------------------
!*       1.       INITIAL DEFINITIONS
!                 -------------------

IF (LHOOK) CALL DR_HOOK('READOBA',0,ZHOOK_HANDLE)

!--ODB
CALL getenv('ODB_CMA', CL_dbname)
if (CL_dbname /= ' ') then
  CALL getenv('ODB_CMA_MODE', CL_dbmode)
  if (CL_dbmode == ' ') CL_dbmode = 'OLD' ! Could be 'READONLY', too; for testing etc. purposes

  if (ANY(LMKCMARPL) .and. LRPLSWAPOUT .and. &
     & (CL_dbmode == 'READONLY' .or. CL_dbmode == 'readonly')) then  
    LRPLSWAPOUT = .false.
  endif

  CALL GSTATS(1791,0)
  CALL OPENDB(trim(CL_dbname), trim(CL_dbmode), INFO, size(INFO))
  CALL GSTATS(1791,1)
  if (MYPROC == 1) THEN
    WRITE(NULERR,*) 'READOBA: Opened ODB-database="'//trim(CL_dbname)//&
     & ' with mode="'//trim(CL_dbmode)//'" : npools & $NMXUPD are ',INFO(1:2),&
     & ' LECFIO=',LECFIO  
  endif

  if ((LSCREEN .OR. LCANARI) .and. CL_dbname == 'ECMA') then ! To reduce I/O ...
    CALL getenv('ODB_MERGEODB_DIRECT', clenv)
    ienv = 0
    if (clenv /= ' ') read(clenv,*) ienv

    if (ienv == 1) then ! perform incore MERGEODB and keep database open
      LLSAVE    = .TRUE.
      LLSWAPOUT = .FALSE. ! to avoid I/O-burst

    !-- Reserved no. of updates from MXUP_TRAJ or rely on $NMXUPD in database layout
      CALL getenv('MXUP_TRAJ', clenv)
      NRESUPD = info(2) ! from OPENDB; the best we can offer as an initial value
      imxupd = -1
      if (clenv /= ' ') then
        read(clenv,*) imxupd
        NRESUPD = imxupd
      endif
  
      !-- Share some settings from CCMA (small change to ifstraj-script required)
      CALL getenv('ODB_CCMA_TSLOTS', clenv)
      itslots = 1
      if (clenv /= ' ') read(clenv,*) itslots
      
      CALL getenv('ODB_CCMA_LEFT_MARGIN', clenv)
      ileft_margin = 0
      if (clenv /= ' ') read(clenv,*) ileft_margin
  
      CALL getenv('ODB_CCMA_RIGHT_MARGIN', clenv)
      iright_margin = 0
      if (clenv /= ' ') read(clenv,*) iright_margin
  
      !-- Analysis date & time (note: NANTIM & NANDAT not available at this stage yet !!)
      if (LECMWF) then
        CALL getenv('BASETIME', clenv) ! Format: YYYYMMDDHH --> dat=YYYYMMDD, tim=HH * 10000
        if (clenv /= ' ') then
          read(clenv,'(i8,i2)') inandat, inantim
          inantim = inantim * 10000
        else
          WRITE(NULERR,*) 'READOBA: Warning : BASETIME environment variable not defined !'
          inandat = -1
          inantim = -1
        endif
      else  ! meteo-france lecture directe sur la base
        iret=0
        CALL GSTATS(1791,0)
        CALL GETDB('DDRS',0,iret,info,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
        CALL GSTATS(1791,1)
        inandat=int(ROBDDR(NCD1OD,MDB_BULKDATA_AT_DDRS))
        inantim=int(ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS))
        if (ileft_margin == 0) then
          CALL ref_time(inandat,inantim,iref0)
          itslots=int(ROBDDR(NCD1TSL_NUMSLOTS,MDB_BULKDATA_AT_DDRS))
          i_date=int(ROBDDR(NCD1TSL_INIT_DATE,MDB_BULKDATA_AT_DDRS))
          i_time=int(ROBDDR(NCD1TSL_INIT_TIME,MDB_BULKDATA_AT_DDRS))
          CALL ref_time(i_date,i_time,iref)
          ileft_margin = iref - iref0
          ioffset=int(ROBDDR(NCD1TSL_WORDS,MDB_BULKDATA_AT_DDRS))
          i_date=int(ROBDDR(NCD1TSL_END_DATE+ioffset*(itslots-1),MDB_BULKDATA_AT_DDRS))
          i_time=int(ROBDDR(NCD1TSL_END_TIME+ioffset*(itslots-1),MDB_BULKDATA_AT_DDRS))
          CALL ref_time(i_date,i_time,iref)
          iright_margin = iref - iref0
        endif
        CALL GSTATS(1791,0)
        CALL PUTDB('DDRS',0,iret,info,0,ZINFO,0)
        CALL GSTATS(1791,1)
      endif

      !-- dummies --
      inproca = NPROC
      inprocb = 1
      LLdummy = .FALSE.
      idummy = 0

      !-- Run incore MERGEODB on already opened ECMA-database
      !   (compare with ../var/writeoba.F90 for CCMA direct creation procedure)
      CALL SHUFFLE_ODB(NULOUT, 'ECMA', 'ECMA', &
       & LLSAVE, LLSWAPOUT, &
       & inandat, inantim, imxupd, &
       & ileft_margin, iright_margin, &
       & itslots, &
       & inproca, inprocb, &
       & idummy, LLdummy, LLdummy)  
    endif ! if (ienv == 1) then ...
  endif  
else
  CALL ABOR1('READOBA: Undefined ODB_CMA')
endif

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ILENDDRS = NLENCD1+NLENCD2

!*          1.1   READ DDRS

!--ODB
IRET = 0
CALL GSTATS(1791,0)
CALL GETDB('DDRS', 0, IRET, INFO, 0, ZINFO, 0, &
 & -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1791,1)
IF((IRET >= ILENDDRS .and. mod(IRET,ILENDDRS) /= 0) .or. &
   & IRET <  ILENDDRS) THEN  
  WRITE(NULERR,*) 'READOBA: ',' IRET=',IRET ,' ILENDDRS=',ILENDDRS
  CALL ABORTDB('READOBA','PROBLEM READING DDRS FROM ODB',IRET)
ENDIF
ZDDRS(1:ILENDDRS) = ROBDDR(1:ILENDDRS,MDB_BULKDATA_AT_DDRS)
ICHUNKS=IRET/ILENDDRS
DO JCHUNK=2,ICHUNKS
  IPT = ILENDDRS * (JCHUNK - 1)
  ZDDRS(NCD1DR)   = ZDDRS(NCD1DR)   + ROBDDR(IPT + NCD1DR, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1MR)   = MAX(ZDDRS(NCD1MR), ROBDDR(IPT + NCD1MR, MDB_BULKDATA_AT_DDRS))
  ZDDRS(NCD1RM)   = MAX(ZDDRS(NCD1RM), ROBDDR(IPT + NCD1RM, MDB_BULKDATA_AT_DDRS))
  ZDDRS(NCD1MOT)  = MAX(ZDDRS(NCD1MOT), ROBDDR(IPT + NCD1MOT, MDB_BULKDATA_AT_DDRS))
  ZDDRS(NCD1TO)   = ZDDRS(NCD1TO)   + ROBDDR(IPT + NCD1TO, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NSY)  = ZDDRS(NCD1NSY)  + ROBDDR(IPT + NCD1NSY, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NAI)  = ZDDRS(NCD1NAI)  + ROBDDR(IPT + NCD1NAI, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NSA)  = ZDDRS(NCD1NSA)  + ROBDDR(IPT + NCD1NSA, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NDB)  = ZDDRS(NCD1NDB)  + ROBDDR(IPT + NCD1NDB, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NTE)  = ZDDRS(NCD1NTE)  + ROBDDR(IPT + NCD1NTE, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NPI)  = ZDDRS(NCD1NPI)  + ROBDDR(IPT + NCD1NPI, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NSM)  = ZDDRS(NCD1NSM)  + ROBDDR(IPT + NCD1NSM, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NT)   = ZDDRS(NCD1NT)   + ROBDDR(IPT + NCD1NT, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NPA)  = ZDDRS(NCD1NPA)  + ROBDDR(IPT + NCD1NPA, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1SC)   = ZDDRS(NCD1SC)   + ROBDDR(IPT + NCD1SC, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NLM)  = ZDDRS(NCD1NLM)  + ROBDDR(IPT + NCD1NLM, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NSSM) = ZDDRS(NCD1NSSM) + ROBDDR(IPT + NCD1NSSM, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NAT)  = ZDDRS(NCD1NAT)  + ROBDDR(IPT + NCD1NAT, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1NRO3) = ZDDRS(NCD1NRO3) + ROBDDR(IPT + NCD1NRO3, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1AL)   = ZDDRS(NCD1AL)   + ROBDDR(IPT + NCD1AL, MDB_BULKDATA_AT_DDRS)
!   ZDDRS() = ZDDRS() + ROBDDR(IPT + , MDB_BULKDATA_AT_DDRS)
ENDDO
IRET = 0
CALL GSTATS(1791,0)
CALL PUTDB('DDRS', 0, IRET, INFO, 0, ZINFO, 0)
CALL GSTATS(1791,1)
IF(IRET /= ICHUNKS * ILENDDRS) THEN
  WRITE(NULERR,*) 'READOBA: IRET=',IRET ,' ILENDDRS=',ILENDDRS,' ICHUNKS=',ICHUNKS
  CALL ABORTDB('READOBA','PROBLEM WITH PUTDB',IRET)
ENDIF

IF(.NOT.ALLOCATED(MOBDD1)) THEN
  ALLOCATE(MOBDD1(NLEND1I))
  IF(LLP)WRITE(IU,9) 'MOBDD1   ',SIZE(MOBDD1   ),SHAPE(MOBDD1   )
  ALLOCATE(MOBDD2(NLEND2I))
  IF(LLP)WRITE(IU,9) 'MOBDD2   ',SIZE(MOBDD2   ),SHAPE(MOBDD2   )
  ALLOCATE(ROBDD1(NLEND1R))
  IF(LLP)WRITE(IU,9) 'ROBDD1   ',SIZE(ROBDD1   ),SHAPE(ROBDD1   )
  ALLOCATE(ROBDD2(NLEND2R))
  IF(LLP)WRITE(IU,9) 'ROBDD2   ',SIZE(ROBDD2   ),SHAPE(ROBDD2   )
ENDIF

CALL getenv('ODB_PRINT_DDRS', CL_print_ddrs)
if (CL_print_ddrs == '1') then
  write(nulout,*) '*** READOBA: print of ddrs on pe#',myproc,' ***'
  write(nulout,*) 'start of ddr#1:'
  do j=1,NLENCD1
    write(nulout,'(1x,i4,2x,g25.15)') j,zddrs(j)
  enddo
  write(nulout,*) 'start of ddr#2:'
  do j=NLENCD1+1,NLENCD1+NLENCD2
    write(nulout,'(1x,i4,2x,g25.15)') j-NLENCD1,zddrs(j)
  enddo
  write(nulout,*) '*** READOBA: end of print of ddrs on pe#',myproc,' ***'
endif

CALL CONVDDR(1,ZDDRS,&
 & MOBDD1(1),ROBDD1(1),COBDD1,&
 & MOBDD2(1),ROBDD2(1),COBDD2)  
!  WRITE(NULOUT,*) 'READOBA: ALLOCATING ZERO LENGTH ROBSAR FOR ODB'

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READOBA',1,ZHOOK_HANDLE)
END SUBROUTINE READOBA
