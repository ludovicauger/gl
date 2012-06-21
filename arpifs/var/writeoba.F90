SUBROUTINE WRITEOBA

!**** SUBROUTINE WRITEOBA - WRITE-OUT OF OBS. 

!        D. VASILJEVIC   ECMWF     20/01/1992

!     PURPOSE
!     -------

!        WRITE-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL WRITEOBA

!        WRITEOBA IS CALLED FROM SUBROUTINE CVA1 ETC.

!     METHOD
!     ------

!     EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!        M. HAMRUD       16/09/95 : NEW CMA FORMAT
!        H. JARVINEN     20/09/95 : NEW CMA-FILE FORMAT
!        S. Saarinen     14/11/97 : Support for the new CMA I/O-library
!        S. Saarinen      4/11/98 : Explicit CMA flp validity check added
!        D.Dent          00-09-01 : MPE to MPL conversion
!        S. Saarinen     02/02/2001 : CCMA can now be created if LSCREEN

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMOBA   , ONLY : ROBDD1   ,ROBDD2   ,MOBDD1   ,&
 & MOBDD2   ,COBDD1   ,COBDD2  
USE YOMCMDDR
USE YOMCT0   , ONLY : NPROC    ,LSCREEN
USE YOMDB
USE YOMANA   , ONLY : NANDAT, NANTIM
USE YOMCMA   , ONLY : NRESUPD
USE YOMMP    , ONLY : MYPROC

IMPLICIT NONE

REAL(KIND=JPRB) :: ZDDRS (NLENCD1+NLENCD2)
INTEGER(KIND=JPIM) :: INFO(0)
INTEGER(KIND=JPIM) :: ILENDDRS
INTEGER(KIND=JPIM) :: IRET
INTEGER(KIND=JPIM) :: ICHUNKS,IPT
INTEGER(KIND=JPIM) :: JCHUNK,J
INTEGER(KIND=JPIM) :: imxupd
INTEGER(KIND=JPIM) ::   ienv
INTEGER(KIND=JPIM) :: itslots, ileft_margin, iright_margin, ignore_tsl
character(len=20) ::  clenv
CHARACTER(LEN=64) ::  CLNAME
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
LOGICAL   :: LLSAVE, LLSWAPOUT
REAL(KIND=JPRB) :: ZINFO(0)
character(len=1) ::  CL_print_ddrs
INTEGER(KIND=JPIM) :: inproca, inprocb, iWTMETHOD
logical :: LLWTINDEP, LLWTREMAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
#include "closedb.h"
#include "swapoutdb.h"
#include "shuffle_odb.h"
#include "storedb.h"
END INTERFACE

#include "convddr.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------

!*       1.       INITIAL DEFINITIONS

IF (LHOOK) CALL DR_HOOK('WRITEOBA',0,ZHOOK_HANDLE)

ILENDDRS = NLENCD1+NLENCD2

CALL CONVDDR(-1,ZDDRS,&
 & MOBDD1(1),ROBDD1(1),COBDD1,&
 & MOBDD2(1),ROBDD2(1),COBDD2)  

CALL getenv('ODB_PRINT_DDRS', CL_print_ddrs)
if (CL_print_ddrs == '1') then
  write(nulout,*) '*** WRITEOBA: print of ddrs on pe#',myproc,' ***'
  write(nulout,*) 'start of ddr#1:'
  do j=1,NLENCD1
    write(nulout,'(1x,i4,2x,g25.15)') j,zddrs(j)
  enddo
  write(nulout,*) 'start of ddr#2:'
  do j=NLENCD1+1,NLENCD1+NLENCD2
    write(nulout,'(1x,i4,2x,g25.15)') j-NLENCD1,zddrs(j)
  enddo
  write(nulout,*) '*** WRITEOBA: end of print of ddrs on pe#',myproc,' ***'
endif

!*          1.1   WRITE DDRS

!--ODB
IRET = 0
CALL GSTATS(1792,0)
CALL GETDB('DDRS', 1, IRET, INFO, 0, ZINFO, 0, &
 & -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1792,1)
IF((IRET >= ILENDDRS .and. mod(IRET,ILENDDRS) /= 0) .or. &
   & IRET <  ILENDDRS) THEN  
  WRITE(NULERR,*) 'WRITEOBA: IRET=',IRET ,' ILENDDRS=',ILENDDRS
  CALL ABORTDB('WRITEOBA','PROBLEM READING DDRS FROM ODB',IRET)
ENDIF

ICHUNKS=IRET/ILENDDRS
DO JCHUNK=1,ICHUNKS
  IPT = ILENDDRS * (JCHUNK - 1)
  ROBDDR(IPT + NCD1NUP, MDB_BULKDATA_AT_DDRS) = ZDDRS(NCD1NUP)
  ROBDDR(IPT + NCD1CON, MDB_BULKDATA_AT_DDRS) = ZDDRS(NCD1CON)
  ROBDDR(IPT + NCD1NST, MDB_BULKDATA_AT_DDRS) = ZDDRS(NCD1NST)
  ROBDDR(IPT + NCD1OD, MDB_BULKDATA_AT_DDRS)  = ZDDRS(NCD1OD)
  ROBDDR(IPT + NCD1OT, MDB_BULKDATA_AT_DDRS)  = ZDDRS(NCD1OT)
  ROBDDR(IPT + NCD1EN1:IPT + NCD1EN16, MDB_BULKDATA_AT_DDRS) = ZDDRS(NCD1EN1:NCD1EN16)
!   ROBDDR(IPT + , MDB_BULKDATA_AT_DDRS) = ZDDRS()
ENDDO

IRET = 0
CALL GSTATS(1792,0)
CALL PUTDB('DDRS', 1, IRET, INFO, 0, ZINFO, 0)
CALL GSTATS(1792,1)
IF(IRET /= ICHUNKS * ILENDDRS) THEN
  WRITE(NULERR,*) 'WRITEOBA: IRET=',IRET ,' ILENDDRS=',ILENDDRS,' ICHUNKS=',ICHUNKS
  CALL ABORTDB('WRITEOBA','PROBLEM WRITING DDRS TO ODB',IRET)
ENDIF

!*          2.0   CLOSE OBS. FILE

!--ODB
LLSAVE = .TRUE.

!== fce-calc : do NOT update into the file <-- this is obsolete...
! if (LAVCGL .and. .NOT. (LANOBS)) LLSAVE = .FALSE.

if (LSCREEN) then
!-- Create CCMA directly while in Screening & ECMA is still 
!   (partially perhaps) in memory

  CALL getenv('ODB_CCMA_CREATE_DIRECT', clenv)
  ienv = 0
  if (clenv /= ' ') read(clenv,*) ienv

  if (ienv == 1) then
!--   Do create CCMA

    CALL getenv('ODB_CCMA_TSLOTS', clenv)
    itslots = 1
    if (clenv /= ' ') read(clenv,*) itslots
    
    CALL getenv('ODB_CCMA_IGNORE_TSLOTS', clenv)
    ignore_tsl = 0
    if (clenv /= ' ') read(clenv,*) ignore_tsl
    if (ignore_tsl /= 0) itslots = -abs(itslots)
    
    CALL getenv('ODB_CCMA_LEFT_MARGIN', clenv)
    ileft_margin = 0
    if (clenv /= ' ') read(clenv,*) ileft_margin
    
    CALL getenv('ODB_CCMA_RIGHT_MARGIN', clenv)
    iright_margin = 0
    if (clenv /= ' ') read(clenv,*) iright_margin

    CALL getenv('ODB_CCMA_WTMETHOD', clenv)
    iwtmethod = 107
    if (clenv /= ' ') read(clenv,*) iwtmethod
    
    CALL getenv('ODB_CCMA_OBS_RANDOMIZE', clenv)
    LLWTREMAP = (clenv == '1')

    CALL getenv('NPROCA', clenv)
    inproca = NPROC
    if (clenv /= ' ') read(clenv,*) inproca

    CALL getenv('NPROCB', clenv)
    inprocb = 1
    if (clenv /= ' ') read(clenv,*) inprocb
    
    CALL GSTATS(1792,0)
    CALL STOREDB(-1) ! Save ECMA (whatever was still in memory; all pools)
    CALL GSTATS(1792,1)

    LLSAVE    = .TRUE.
    LLSWAPOUT = .TRUE.
    imxupd = NRESUPD
    LLWTINDEP = (mod(iwtmethod,100) == 7) ! "7" stands for NSATEM number (hist.reasons)
    CALL SHUFFLE_ODB(NULOUT, 'ECMA', 'CCMA', &
     & LLSAVE, LLSWAPOUT, &
     & NANDAT, NANTIM, imxupd, &
     & ileft_margin, iright_margin, &
     & itslots, &
     & inproca, inprocb, &
     & iWTMETHOD, LLWTINDEP, LLWTREMAP)  
  endif
endif! if (LSCREEN) then ...

!-- Always SAVE DB (unless database opened as READONLY ;-) by S.Saarinen 12/03/2003
CLNAME='*'

CALL GSTATS(1792,0)
CALL SWAPOUTDB(CLNAME,-1,.TRUE.)
CALL CLOSEDB(LLSAVE)  
CALL GSTATS(1792,1)
WRITE(NULOUT,'('' *** WRITEOBA; DB IS CLOSED '')')
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITEOBA',1,ZHOOK_HANDLE)
END SUBROUTINE WRITEOBA

