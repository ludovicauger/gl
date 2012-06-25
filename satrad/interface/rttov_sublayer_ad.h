Interface
   SUBROUTINE RTTOV_SUBLAYER_AD( &
        &   z1, &          ! in
        &   z1_ad, &       ! inout
        &   z2, &          ! in
        &   z2_ad, &       ! inout
        &   x1, &          ! in
        &   x1_ad, &       ! inout
        &   x2, &          ! in
        &   x2_ad, &       ! inout
        &   w1, &          ! out
        &   w1_ad, &       ! inout
        &   w2, &          ! out
        &   w2_ad, &       ! inout
        &   errorstatus &  ! inout
        &   )
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2
      REAL(Kind=jprb), INTENT(inout) :: z1_ad,z2_ad
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_ad,x2_ad
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_ad,w2_ad
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
