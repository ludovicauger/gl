      subroutine euclid_1dv (n,x,y,ps)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      
      implicit none
    
      integer n
      real    x(n),y(n)
      double precision ps
c
      integer i
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',0,ZHOOK_HANDLE)
      ps=0.d0
      do 10 i=1,n
   10 ps=ps+dble(x(i))*dble(y(i))
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',1,ZHOOK_HANDLE)
      end
