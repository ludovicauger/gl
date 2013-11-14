      subroutine euclid_1dv (n,x,y,ps)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

      integer n
      REAL(KIND=8) :: x(n),y(n)
      REAL(KIND=8) :: ps
!
      integer i
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',0,ZHOOK_HANDLE)
      ps=0.0_8
      do 10 i=1,n
   10 ps=ps+REAL(x(i),KIND=8)*REAL(y(i),KIND=8)
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',1,ZHOOK_HANDLE)
      endsubroutine euclid_1dv
