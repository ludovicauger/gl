      subroutine euclid (n,x,y,ps)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      use control_vectors
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: n
      REAL(KIND=JPRB) :: ps
      type (control_vector) :: x
      type (control_vector) :: y
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('EUCLID',0,ZHOOK_HANDLE)
      ps = dot_product(x,y)
      IF (LHOOK) CALL DR_HOOK('EUCLID',1,ZHOOK_HANDLE)
      endsubroutine euclid
