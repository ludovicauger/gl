MODULE yomobsmap

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

character(len=4), parameter :: magic_omap = 'OMAP'

INTEGER_M, parameter :: hdrlen = 10
INTEGER_M :: header(hdrlen)

logical bypass_vproc_checking

END MODULE yomobsmap
