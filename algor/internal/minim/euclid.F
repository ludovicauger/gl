      subroutine euclid (n,x,y,ps)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      use control_vectors
      integer n
      real ps
      type (control_vector) :: x,y
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('EUCLID',0,ZHOOK_HANDLE)
      ps = dot_product(x,y)
      IF (LHOOK) CALL DR_HOOK('EUCLID',1,ZHOOK_HANDLE)
      end
