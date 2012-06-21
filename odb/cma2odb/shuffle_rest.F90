SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, kddr, krep, pddr)

#include "tsmbkind.h"

USE yomdb, only : ROBDDR, ROBHDR, MOBHDR,  L_canari
USE yomdb, only : MDB_andate_AT_desc, MDB_antime_AT_desc, &
                  MLNK_desc2ddrs, MLNK_desc2index, &
                  MDB_ddrno_AT_ddrs, MDB_wordno_AT_ddrs, &
                  MDB_bulkdata_AT_ddrs, MDB_tslot_AT_index
USE YOMCMDDR, ONLY : NLENCD1, NLENCD2, NCD1TSL_NUMSLOTS, NCD1TO

IMPLICIT NONE

INTEGER_M, intent(in) :: kpoolno, kandat, kantim, kddr, krep
REAL_B   , intent(in) :: pddr(kddr)

INTEGER_M :: info(2), J, IOFF

!-- DDRS
INFO(1) = kddr
INFO(2) = kpoolno
CALL GETATDB('@DDRS', -1, info, 2)

IOFF = 0
DO J=1,NLENCD1
  ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 1
  ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J
ENDDO

IOFF = NLENCD1
DO J=1,NLENCD2
  ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 2
  ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J
ENDDO

ROBDDR(1:kddr,MDB_bulkdata_AT_ddrs) = pddr(1:kddr)
if (L_canari) ROBDDR(NCD1TSL_NUMSLOTS ,MDB_bulkdata_AT_ddrs) = 1

CALL PUTATDB('@DDRS', -1, info, 2)

!-- Desc --
INFO(1) = 1
INFO(2) = KPOOLNO
CALL GETATDB('@DESC', -1, INFO, 2)
ROBHDR(1,MDB_andate_AT_desc) = KANDAT
ROBHDR(1,MDB_antime_AT_desc) = KANTIM
ROBHDR(1,MLNK_desc2ddrs(2))  = KDDR
ROBHDR(1,MLNK_desc2index(2)) = KREP
CALL PUTATDB('@DESC', -1, INFO, 2)

END SUBROUTINE shuffle_rest
