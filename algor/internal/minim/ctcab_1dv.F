      subroutine ctcab_1dv (n,u,v)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

      INTEGER(KIND=JPIM) :: n
      REAL(KIND=JPRB) :: u(n)
      REAL(KIND=JPRB) :: v(n)
!
      INTEGER(KIND=JPIM) :: i
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('CTCAB_1DV',0,ZHOOK_HANDLE)
      do 1 i=1,n
          v(i)=u(i)
 1    continue
      IF (LHOOK) CALL DR_HOOK('CTCAB_1DV',1,ZHOOK_HANDLE)
      endsubroutine ctcab_1dv
!
!-----------------------------------------------------------------------
!
