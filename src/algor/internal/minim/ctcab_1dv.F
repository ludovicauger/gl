      subroutine ctcab_1dv (n,u,v)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none
    
      integer n
      real    u(n),v(n)
c
      integer i
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('CTCAB_1DV',0,ZHOOK_HANDLE)
      do 1 i=1,n
          v(i)=u(i)
 1    continue
      IF (LHOOK) CALL DR_HOOK('CTCAB_1DV',1,ZHOOK_HANDLE)
      end
c
c-----------------------------------------------------------------------
c
