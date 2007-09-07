SUBROUTINE update_obsdb(log_io, dbname_in, dbname_out, LDtransform, &
                        KANDAT, KANTIM, knmxupd, kpools, knumtsl, LDfeedback)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER(KIND=JPIM), intent(in) :: log_io, KANDAT, KANTIM, knmxupd, kpools, knumtsl
logical, intent(in)  :: LDfeedback
END SUBROUTINE update_obsdb
