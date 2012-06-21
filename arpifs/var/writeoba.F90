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


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMOBA   , ONLY : ROBDD1   ,ROBDD2   ,MOBDD1   ,&
            &MOBDD2   ,COBDD1   ,COBDD2
USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2
USE YOMCT0   , ONLY : NPROC    ,LSCREEN
USE YOMDB
USE YOMVAR   , ONLY : LAVCGL
USE YOMANA   , ONLY : NANDAT, NANTIM

IMPLICIT NONE


REAL_B :: ZDDRS (NLENCD1+NLENCD2)
INTEGER_M :: IOLDSTAT, INUMBINS
INTEGER_M :: INFO(34+2*NPROC)
INTEGER_M :: IERR,ILENDDRS,ILENROBS,IPKMETHOD,ILENPKCMA,IOFF
INTEGER_M :: ITAG,ILREC,IRET,IRETLOCK,IWHAT,IMAXLEN
INTEGER_M :: IMAXPKCMA,ICHUNKS,INEXT,IPT,ILEN,IEND,ILENBUF,ILENWRITE,II
INTEGER_M :: JROC,JCHUNK,J
INTEGER_M :: ioldebug, idummy, mpe_myrank
INTEGER_M :: inf, itiny, inan, iflag, ienv
INTEGER_M :: itslots, ileft_margin, iright_margin
character(len=20) clenv
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
LOGICAL   :: LLSAVE, LLSWAPOUT, LLall_obs
REAL_B :: ZINFO

#include "openmp_obs.h"

!     ------------------------------------------------------------------


!*       1.       INITIAL DEFINITIONS


ILENDDRS = NLENCD1+NLENCD2

CALL CONVDDR(-1,ZDDRS,&
 &MOBDD1(1),ROBDD1(1),COBDD1,&
 &MOBDD2(1),ROBDD2(1),COBDD2)

!*          1.1   WRITE DDRS

!--ODB
IRET = 0
CALL GETDB('DDRS', 1, IRET, INFO, 0,ZINFO,0, &
 -1, -1, -1, -1, -1)
IF(IRET /= ILENDDRS) THEN
  WRITE(NULERR,*) ' IRET=',IRET ,' ILENDDRS=',ILENDDRS
  CALL ABORTDB('WRITEOBA','PROBLEM READING DDRS FROM ODB',IRET)
ENDIF

ROBDDR(1:ILENDDRS,MDB_BULKDATA_AT_DDRS) = ZDDRS(1:ILENDDRS)

IRET = 0
CALL PUTDB('DDRS', 1, IRET, INFO, 0,ZINFO,0)
IF(IRET /= ILENDDRS) THEN
  WRITE(NULERR,*) ' IRET=',IRET ,' ILENDDRS=',ILENDDRS
  CALL ABORTDB('WRITEOBA','PROBLEM WRITING DDRS TO ODB',IRET)
ENDIF

!*          2.0   CLOSE OBS. FILE

!--ODB
LLSAVE = .TRUE.
!== fce-calc : do NOT update into the file
if (LAVCGL) LLSAVE = .FALSE.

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
    
    CALL getenv('ODB_CCMA_LEFT_MARGIN', clenv)
    ileft_margin = 0
    if (clenv /= ' ') read(clenv,*) ileft_margin
    
    CALL getenv('ODB_CCMA_RIGHT_MARGIN', clenv)
    iright_margin = 0
    if (clenv /= ' ') read(clenv,*) iright_margin

    CALL STOREDB(-1) ! Save ECMA (whatever was still in memory; all pools)

    LLall_obs = .FALSE.
    LLSAVE    = .TRUE.
    LLSWAPOUT = .TRUE.
    CALL SHUFFLE_ODB(NULOUT, LLall_obs, LLSAVE, LLSWAPOUT, &
     NANDAT, NANTIM, &
     ileft_margin, iright_margin, &
     itslots, &
     NPROC, 1)
  endif
endif! if (LSCREEN) then ...

CALL CLOSEDB(LLSAVE)  
WRITE(NULOUT,'('' *** WRITEOBA; DB IS CLOSED '')')
CALL FLUSH(NULOUT)


!     ------------------------------------------------------------------
RETURN
END SUBROUTINE WRITEOBA

