Interface
   SUBROUTINE RTTOV_SUBLAYER(z1,z2,z3,x1,x2, &
                       w1,w2,errorstatus)
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z3,x1,x2
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
