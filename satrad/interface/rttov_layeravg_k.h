Interface
SUBROUTINE RTTOV_LAYERAVG_K(PX1,PX1_K,PX2,PX2_K,KN1,KN2, &
    &   PZ,PZ_K,kstart,kend,errorstatus)
    Use parkind1, Only : jpim     ,jprb
    Use YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
    Use rttov_const, Only :     &
        & errorstatus_fatal
IMPLICIT NONE
INTEGER(Kind=jpim), INTENT(in) :: KN1,KN2
REAL(Kind=jprb), INTENT(in)    :: PX1(KN1),PX2(KN2)
REAL(Kind=jprb), INTENT(inout) :: PX1_K(KN2),PX2_K(KN2)
REAL(Kind=jprb), INTENT(inout) :: PZ(KN2,KN1),PZ_K(KN2,KN1)
INTEGER(Kind=jpim), INTENT(out) :: kstart(KN1),kend(KN1)
INTEGER(Kind=jpim), INTENT(inout) :: errorstatus
End Subroutine
End Interface
