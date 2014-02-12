      subroutine euclid_1dv (n,x,y,ps)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

      INTEGER(KIND=JPIM) :: n
      REAL(KIND=JPRB) :: x(n)
      REAL(KIND=JPRB) :: y(n)
      REAL(KIND=JPRB) :: ps
!
      INTEGER(KIND=JPIM) :: i
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',0,ZHOOK_HANDLE)
      ps=0.0_JPRB
      do 10 i=1,n
   10 ps=ps+REAL(x(i),KIND=JPRB)*REAL(y(i),KIND=JPRB)
      IF (LHOOK) CALL DR_HOOK('EUCLID_1DV',1,ZHOOK_HANDLE)
      endsubroutine euclid_1dv
