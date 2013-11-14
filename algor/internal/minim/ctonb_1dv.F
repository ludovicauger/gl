      subroutine ctonb_1dv (n,u,v)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

      integer n
      REAL(KIND=8) :: u(n),v(n)
!
      integer i
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('CTONB_1DV',0,ZHOOK_HANDLE)
      do 1 i=1,n
          v(i)=u(i)
 1    continue
      IF (LHOOK) CALL DR_HOOK('CTONB_1DV',1,ZHOOK_HANDLE)
      endsubroutine ctonb_1dv
!
!-----------------------------------------------------------------------
!
