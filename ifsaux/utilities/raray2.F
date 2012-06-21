      SUBROUTINE RARAY2(HPNAME,PA,KDIMX,KX,KY)
C
C**** *RARAY2* - PRINT NAME AND VALUE OF DOUBLY-SUBSCRIPTED ARRAY *PA*
C
C        M.HAMRUD 30/01/85.
C
C     *OLYMPUS* *RARAY2* MODIFIED FOR *DOCTOR*
C
C**   INTERFACE.
C     ----------
C
C        *CALL* *RARAY2(HPNAME,PA,KDIMX,KX,KY)*
C           *HPNAME* - NAME OF ARRAY
C           *PA* - DOUBLY SUBSCRIPTED ARRAY TO BE PRINTED
C           *KDIMX* - FIRST DIMENSION OF *PA*
C           *KX* - NUMBER OF ROWS TO BE PRINTED
C           *KY* - NOMBER OF COLUMNS TO BE PRINTED
C
      DIMENSION PA(KDIMX,KY)
C
#include "comdoc.h"
C
C     -----------------------------------------------------------------
C
C*       1.    OUTPUT ARRAY NAME AND VALUE.
C              ----------------------------
C
  100 CONTINUE
C
      WRITE(NOUT,9901) HPNAME
 9901 FORMAT(1H ,A8//)
      DO 110 JY=1,KY
      WRITE(NOUT,9902) (PA(JX,JY),JX=1,KX)
  110 CONTINUE
 9902 FORMAT(1H //(1H ,6E20.12))
C
      RETURN
      END
