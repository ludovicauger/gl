!     ######spl
      FUNCTION fchap(zeta)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE

C input:
      REAL zeta

C function value:
      REAL fchap

C internal:
      REAL rm
      INTEGER j
      REAL y(21)
C_______________________________________________________________________

      DATA y /
     1     3.800,4.055,4.348,4.687,5.083,5.551,6.113,
     2     6.799,7.650,8.732,10.144,12.051,14.730,18.686,
     3     24.905,35.466,55.211,96.753,197.,485.,1476./
C_______________________________________________________________________

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('FCHAP',0,ZHOOK_HANDLE)
      j = MIN( MAX(INT(zeta)+1,75),95 )
      rm = FLOAT(j)

      fchap = y(j-75) + (y(j-74) - y(j-75))*(zeta - (rm-1.))
C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('FCHAP',1,ZHOOK_HANDLE)
      RETURN
      END
