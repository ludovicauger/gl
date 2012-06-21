MODULE odbgetput

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE odbshared ! The shared (mainly internal) stuff
USE odbmp ! The message passing module
USE odbutil ! Misc utilities 
USE odb, only : ODB_gethandle
USE str, only : toupper, sadjustl, sadjustr
USE odbsort, only : keysort

IMPLICIT NONE
SAVE
PRIVATE

#ifndef USE_CTRIM
#define ctrim(x) x
#define CTRIM(x) x
#endif

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

INTERFACE ODB_put
MODULE PROCEDURE &
  & ODB_dput, ODB_iput
END INTERFACE

INTERFACE ODB_get
MODULE PROCEDURE &
  & ODB_dget, ODB_iget
END INTERFACE

INTERFACE ODB_ctrlw_sort
MODULE PROCEDURE &
  & ODB_ictrlw_sort, &
  & ODB_dctrlw_sort
END INTERFACE

public :: ODB_get
public :: ODB_put
public :: ODB_ctrlw_sort

CONTAINS

#undef INT_VERSION
#undef REAL_VERSION

#define INT_VERSION 4
#include "fodb.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "fodb.h"
#undef REAL_VERSION

END MODULE odbgetput
