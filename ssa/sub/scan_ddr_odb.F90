SUBROUTINE scan_ddr_odb

#include "tsmbkind.h"

USE YOMIODSSA, ONLY : NIOCMA
USE COMOBS   , ONLY : NUMOBS   ,NLENDDR  ,NLENCMA  ,NMAXREPLEN,&
            &MOBSFILE_DATE,MOBSFILE_TIME
USE YOMSSA   , ONLY : C_CMAFILE_IN,NANTIM   ,NANDAT
use yomiod, only : nout, nstderr
use yomcmddr
use yomdb
USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2

IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTEGER_M :: iret, ILENDDRS, info
REAL_B :: ZDDRS(NLENCD1+NLENCD2)
REAL_B :: ZINFO
INTEGER_M :: ICHUNKS,JCHUNK,IPT

#include "openmp_obs.h"

write(NOUT,*)'Begin SCAN_DDR_ODB.'

ILENDDRS = size(ZDDRS)

CALL GETDB('DDRS', 0, IRET, INFO, 0, ZINFO, 0, &
            -1, -1, -1, -1, -1, -1)

IF((IRET >= ILENDDRS .and. mod(IRET,ILENDDRS) /= 0) .or. &
    IRET <  ILENDDRS) THEN
  CALL ABORTDB('SCAN_DDR_ODB','PROBLEM READING DDRS FROM ODB',IRET)
ENDIF

!-- see in /cc/rd/ifs/obs_preproc/readoba.F90 for how it was originally done properly!!

ZDDRS(1:ILENDDRS) = ROBDDR(1:ILENDDRS,MDB_BULKDATA_AT_DDRS)

ICHUNKS=IRET/ILENDDRS
DO JCHUNK=2,ICHUNKS
  IPT = ILENDDRS * (JCHUNK - 1)
  ZDDRS(NCD1TO)   = ZDDRS(NCD1TO)   + ROBDDR(IPT + NCD1TO, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1AL)   = ZDDRS(NCD1AL)   + ROBDDR(IPT + NCD1AL, MDB_BULKDATA_AT_DDRS)
  ZDDRS(NCD1RM)   = MAX(ZDDRS(NCD1RM), ROBDDR(IPT + NCD1RM, MDB_BULKDATA_AT_DDRS))
!   ZDDRS() = ZDDRS() + ROBDDR(IPT + , MDB_BULKDATA_AT_DDRS)
ENDDO

CALL PUTDB('DDRS', 0, ILENDDRS, INFO, 0, ZINFO, 0)

nlenddr = size(ZDDRS)
numobs  = ZDDRS(NCD1TO)
nlencma = ZDDRS(NCD1AL)
nmaxreplen = ZDDRS(NCD1RM)

write(NOUT,*)'Number of CMA-reports: ',numobs
write(NOUT,*)'     Total DDR-length: ',nlenddr
write(NOUT,*)'     Total CMA-length: ',nlencma
write(NOUT,*)'Maximum report length: ',nmaxreplen

mobsfile_date = NANDAT    ! When assim. period > 6h, then not equal to ZDDRS(NCD1OD) !
mobsfile_time = NANTIM    ! When assim. period > 6h, then not equal to ZDDRS(NCD1OT) !

write(NOUT,*)'SCAN_DDR_ODB: Obsfile date=',mobsfile_date,'; Time=',mobsfile_time

if ( mobsfile_date /= NANDAT .or. mobsfile_time /= NANTIM ) then
  write(NOUT,*) 'SCAN_DDR_ODB: Obsfile and analysis date differ:'
  write(NOUT,*) '              NANDAT=',NANDAT,' NANTIM=',NANTIM
endif

END SUBROUTINE scan_ddr_odb
