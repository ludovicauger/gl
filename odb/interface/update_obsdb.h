INTERFACE
SUBROUTINE update_obsdb(ydodb, ydgeometry, log_io, dbname_in, dbname_out, LDtransform, &
                        force_writable, force_swapout, &
                        KANDAT, KANTIM, knmxupd, knumtsl, LDfeedback, LIFS)
USE PARKIND1  ,ONLY : JPIM
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE DBASE_MOD, ONLY : DBASE

implicit none
CLASS(DBASE), INTENT(INOUT) :: ydodb
TYPE(GEOMETRY), INTENT(IN) :: ydgeometry
character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER(KIND=JPIM), intent(in) :: log_io, KANDAT, KANTIM, knmxupd, knumtsl
logical, intent(in)  :: force_writable, force_swapout, LDfeedback, LIFS
END SUBROUTINE update_obsdb
END INTERFACE
