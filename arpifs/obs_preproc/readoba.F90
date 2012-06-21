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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LALLOPR
USE YOMOBA   , ONLY : ROBDD1   ,ROBDD2   ,MOBDD1   ,&
            &MOBDD2   ,COBDD1   ,COBDD2
USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2  ,NCD1AL   ,NCD1NF,&
            &NLEND1I  ,NLEND2I  ,NLEND1R  ,NLEND2R
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDB
USE YOMCMA   , ONLY : LECFIO
USE MPL_MODULE


IMPLICIT NONE

REAL_B :: ZDDRS (NLENCD1+NLENCD2)
INTEGER_M :: INFO(34+2*NPROC)
LOGICAL LLP
INTEGER_M :: IRET,IRET2,ILENDDRS,IMAXLEN,ITAG
INTEGER_M :: IPT,IEND
INTEGER_M :: IU
INTEGER_M :: J, II
character(len=20) chenv
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
REAL_B :: ZINFO

#include "openmp_obs.h"
!     ------------------------------------------------------------------
!*       1.       INITIAL DEFINITIONS
!                 -------------------

!--ODB
CALL getenv('ODB_CMA', chenv)
if (chenv /= ' ') then
  CALL OPENDB(trim(chenv), 'OLD', INFO, 0)
else
  CALL ABOR1('READOBA: Undefined ODB_CMA')
endif


LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ILENDDRS = NLENCD1+NLENCD2



!*          1.1   READ DDRS

!--ODB
IRET = 0
CALL GETDB('DDRS', 0, IRET, INFO, 0,ZINFO,0, &
 & -1, -1, -1, -1, -1)
IF(IRET /= ILENDDRS) THEN
  LECFIO=.FALSE.
  WRITE(NULERR,*) 'READOBA: ',' IRET=',IRET ,' ILENDDRS=',ILENDDRS
!    CALL ABORTDB('READOBA','PROBLEM READING DDRS FROM ODB',IRET)
ENDIF
IF (LECFIO) ZDDRS(1:ILENDDRS) = ROBDDR(1:ILENDDRS,MDB_BULKDATA_AT_DDRS)
CALL PUTDB('DDRS', 0, ILENDDRS, INFO, 0,ZINFO,0)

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

IF (LECFIO) CALL CONVDDR(1,ZDDRS,&
                        &MOBDD1(1),ROBDD1(1),COBDD1,&
                        &MOBDD2(1),ROBDD2(1),COBDD2)



9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    -------------------------------------------------------------------
RETURN
END SUBROUTINE READOBA
