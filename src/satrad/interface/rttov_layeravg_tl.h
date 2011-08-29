Interface
SUBROUTINE RTTOV_LAYERAVG_TL( &
    &   PX1,PX1_TL,PX2,PX2_TL,KN1,KN2, & ! in
    &   PZ,PZ_TL,kstart,kend, &          ! out
    &   errorstatus &                    ! inout
    &   )
Use parkind1, Only : jpim     ,jprb
Use YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_const, Only :     &
 & errorstatus_fatal
IMPLICIT NONE
INTEGER(Kind=jpim), INTENT(in) :: KN1,KN2
REAL(Kind=jprb), INTENT(in)    :: PX1(KN1),PX1_TL(KN1)
REAL(Kind=jprb), INTENT(in)    :: PX2(KN2),PX2_TL(KN2)
REAL(Kind=jprb), INTENT(out) :: PZ(KN2,KN1),PZ_TL(KN2,KN1)
INTEGER(Kind=jpim), INTENT(out) :: kstart(KN1),kend(KN1)
INTEGER(Kind=jpim), INTENT(inout) :: errorstatus
End Subroutine
End Interface
