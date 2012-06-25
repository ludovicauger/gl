Interface
   SUBROUTINE RTTOV_SUBLAYER_K( &
        &   z1, &          ! in
        &   z1_k, &        ! inout
        &   z2, &          ! in
        &   z2_k, &        ! inout
        &   x1, &          ! in
        &   x1_k, &        ! inout
        &   x2, &          ! in
        &   x2_k, &        ! inout
        &   w1, &          ! out
        &   w1_k, &        ! inout
        &   w2, &          ! out
        &   w2_k, &        ! inout
        &   errorstatus &  ! inout
        &   )
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2
      REAL(Kind=jprb), INTENT(inout) :: z1_k,z2_k
      REAL(Kind=jprb), INTENT(in)    :: x1,x2
      REAL(Kind=jprb), INTENT(inout) :: x1_k,x2_k
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(inout)   :: w1_k,w2_k
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
