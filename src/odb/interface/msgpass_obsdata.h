SUBROUTINE msgpass_obsdata(khandle, cdmode, kpoolno, cdtables, kret, &
                          & LDopenmp, Pdatavolume, Kconsider)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in)  :: khandle ! database handle
character(len=*), intent(in) :: cdmode  ! "r" or "read"  --> load database into incore
                                        ! "w" or "write" --> store database into diskmedia
                                        ! "a" or "append" --> same as "w"
                                        ! ; all case insensitive e.q. "R" == "r"
INTEGER(KIND=JPIM), intent(in)  :: kpoolno ! -1 means all pools; particular pool = 1 .. npools
character(len=*), intent(in) :: cdtables ! tables in concern; '*' -> ALL; ' ' -> check environment
INTEGER(KIND=JPIM), intent(out) :: kret    ! return code
logical, intent(in), optional :: LDopenmp
REAL(KIND=JPRB), intent(out), optional :: Pdatavolume
INTEGER(KIND=JPIM), intent(out), optional :: Kconsider
END SUBROUTINE msgpass_obsdata
