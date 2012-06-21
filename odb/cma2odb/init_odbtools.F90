SUBROUTINE init_odbtools()

#include "tsmbkind.h"

USE yomvar, only : NUPTRA
USE YOMCT0B, ONLY : LECMWF

implicit none

character(len=256) :: env

!-- Set NUPTRA to a large negative number to indicate that a translator
!   is in concern.
!   This number is then used in ctxinitdb() as a trigger

NUPTRA = -9999

!-- Set LECMWF-flag, since we don't have access to NAMELISTs here

LECMWF=.true.
call codb_getenv('TO_ODB_ECMWF',env)
if (env /= ' ') LECMWF = (trim(env) == '1')

END SUBROUTINE init_odbtools
