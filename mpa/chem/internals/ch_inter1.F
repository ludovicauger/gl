!     ######spl
      SUBROUTINE ch_inter1(ng,xg,yg, n,x,y)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE

C input:
      INTEGER n, ng
      REAL xg(ng)
      REAL x(n), y(n)

C output:
      REAL yg(ng)

C local:
      REAL slope
      INTEGER jsave, i, j
C_______________________________________________________________________

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('CH_INTER1',0,ZHOOK_HANDLE)
      jsave = 1
      DO 20, i = 1, ng
         yg(i) = 0.
         j = jsave
   10    CONTINUE
            IF ((x(j) .GT. xg(i)) .OR. (xg(i) .GE. x(j+1))) THEN
               j = j+1
               IF (j .LE. n-1) GOTO 10
C        ---- end of loop 10 ----
            ELSE
               slope = (y(j+1)-y(j)) / (x(j+1)-x(j))
               yg(i) = y(j) + slope * (xg(i) - x(j))
               jsave = j
             ENDIF
   20 CONTINUE
C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('CH_INTER1',1,ZHOOK_HANDLE)
      RETURN
      END
