Interface
SUBROUTINE RTTOV_LAYERAVG_AD( &
    &   PX1,    &        ! in
    &   PX1_AD, &        ! inout
    &   PX2,    &        ! in
    &   PX2_AD, &        ! inout
    &   KN1,KN2, &       ! in
    &   PZ,PZ_AD, &      ! inout
    &   kstart,kend, &   ! out
    &   errorstatus &    ! inout
    &   )
Use parkind1, Only : jpim     ,jprb
Use YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_const, Only :     &
      & errorstatus_fatal
IMPLICIT NONE
INTEGER(Kind=jpim), INTENT(in) :: KN1,KN2
REAL(Kind=jprb), INTENT(in)    :: PX1(KN1),PX2(KN2)
REAL(Kind=jprb), INTENT(inout) :: PX1_AD(KN2),PX2_AD(KN2)
REAL(Kind=jprb), INTENT(inout) :: PZ(KN2,KN1),PZ_AD(KN2,KN1)
INTEGER(Kind=jpim), INTENT(out) :: kstart(KN1),kend(KN1)
INTEGER(Kind=jpim), INTENT(inout) :: errorstatus
End Subroutine
End Interface
