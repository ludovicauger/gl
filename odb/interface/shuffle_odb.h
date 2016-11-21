INTERFACE
SUBROUTINE SHUFFLE_ODB(ydodb, ydgeometry, log_io, dbase_in, dbase_out, &
                       force_writable, force_swapout, &
                       kandat, kantim, knmxupd, &
                       ktbmar, ktfmar, &
                       num_time_slots, &
                       kprocA, kprocB, &
                       KWTMETHOD, LdWTINDEP, LdWTREMAP, LIFS, kobs_averaged, &
                       force_all)
USE PARKIND1  ,ONLY : JPIM
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE DBASE_MOD, ONLY : DBASE

implicit none

CLASS(DBASE), INTENT(INOUT) :: ydodb
TYPE(GEOMETRY), INTENT(IN)  :: ydgeometry
INTEGER(KIND=JPIM), intent(in) :: log_io, kprocA, kprocB
INTEGER(KIND=JPIM), intent(inout) :: kandat, kantim, num_time_slots
INTEGER(KIND=JPIM), intent(in) :: ktbmar, ktfmar, knmxupd
INTEGER(KIND=JPIM), intent(in) :: KWTMETHOD
logical  , intent(in) :: force_writable, force_swapout, LdWTINDEP, LdWTREMAP, LIFS
logical  , intent(in), optional :: force_all
character(len=*), intent(in) :: dbase_in, dbase_out
INTEGER(KIND=JPIM), optional, intent(in) :: kobs_averaged
END SUBROUTINE SHUFFLE_ODB
END INTERFACE
