SUBROUTINE ctxgetdb(khandle, kctxid, &
                    LDexecv, kexecv, &
                    kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
                    khdr_min, khdr_max, kall, kpes, &
                    kretcode)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in)  :: kexecv
logical  , intent(in)  :: LDexecv(kexecv)
INTEGER(KIND=JPIM), intent(in)  :: khandle, kctxid
INTEGER(KIND=JPIM), intent(in)  :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in)  :: khdr_min, khdr_max, kall, kpes
INTEGER(KIND=JPIM), intent(out) :: kretcode
END SUBROUTINE ctxgetdb
