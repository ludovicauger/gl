Interface
   SUBROUTINE RTTOV_SUBLAYER_K(z1,z1_k,z2,z2_k,z3,z3_k,x1,x1_k,x2,x2_k, &
                       w1,w1_k,w2,w2_k,errorstatus)
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z3
      REAL(Kind=jprb), INTENT(inout) :: z1_k,z2_k,z3_k
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_k,x2_k
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_k,w2_k
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
