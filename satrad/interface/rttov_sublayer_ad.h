Interface
   SUBROUTINE RTTOV_SUBLAYER_AD(z1,z1_ad,z2,z2_ad,z3,z3_ad,x1,x1_ad,x2,x2_ad, &
                       w1,w1_ad,w2,w2_ad,errorstatus)
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z3
      REAL(Kind=jprb), INTENT(inout) :: z1_ad,z2_ad,z3_ad
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_ad,x2_ad
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_ad,w2_ad
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
