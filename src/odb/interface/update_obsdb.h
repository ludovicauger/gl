INTERFACE
SUBROUTINE update_obsdb(log_io, dbname_in, dbname_out, LDtransform, &
                        force_writable, force_swapout, &
                        KANDAT, KANTIM, knmxupd, knumtsl, LDfeedback, LIFS)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER(KIND=JPIM), intent(in) :: log_io, KANDAT, KANTIM, knmxupd, knumtsl
logical, intent(in)  :: force_writable, force_swapout, LDfeedback, LIFS
END SUBROUTINE update_obsdb
END INTERFACE
