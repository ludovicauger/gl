Interface
   SUBROUTINE RTTOV_SUBLAYER_TL( &
        &   z1,z1_tl,z2,z2_tl,x1,x1_tl,x2,x2_tl, &  ! in
        &   w1,w1_tl,w2,w2_tl, &                             ! out
        &   errorstatus &                                    ! inout
        &   )
      Use parkind1, Only : jpim     ,jprb
      Use rttov_const, Only :   &
        & errorstatus_fatal  
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(Kind=jprb), INTENT(in)    :: z1,z2,z1_tl,z2_tl
      REAL(Kind=jprb), INTENT(in)    :: x1,x1_tl,x2,x2_tl
      REAL(Kind=jprb), INTENT(out)   :: w1,w2
      REAL(Kind=jprb), INTENT(out)   :: w1_tl,w2_tl
      Integer(Kind=jpim), Intent(inout) :: errorstatus       ! return code
End Subroutine
End Interface
