SUBROUTINE update_obsdb(log_io, dbname_in, dbname_out, LDtransform, &
                        KANDAT, KANTIM, knmxupd, kpools, knumtsl)
#include "tsmbkind.h"
implicit none
character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER_M, intent(in) :: log_io, KANDAT, KANTIM, knmxupd, kpools, knumtsl
END SUBROUTINE update_obsdb
