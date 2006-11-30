SUBROUTINE matchupdb(num_time_slots, &
 & LDfintraj_ECMA, LD_internal_odb2ecma, &
 & knmxupd) 
USE PARKIND1  ,ONLY : JPIM 
implicit none
INTEGER(KIND=JPIM), intent(in) :: num_time_slots, knmxupd
logical,   intent(in) :: LDfintraj_ECMA, LD_internal_odb2ecma
END SUBROUTINE matchupdb
