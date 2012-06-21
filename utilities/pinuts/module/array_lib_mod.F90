MODULE ARRAY_LIB
  !
  ! Version 2005.1118 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  IMPLICIT NONE

  INTERFACE REDIM
     MODULE PROCEDURE D2U, U2D
  END INTERFACE

CONTAINS

  FUNCTION D2U(TAB2) RESULT (TAB1)
    REAL(KIND=JPRB),DIMENSION(:,:)                           :: TAB2
    REAL(KIND=JPRB),DIMENSION(SIZE(TAB2))                    :: TAB1

    INTEGER(KIND=JPIM)                             :: X,Y,I,J

    X=SIZE(TAB2,dim=1_JPIM)
    Y=SIZE(TAB2,dim=2_JPIM)
    DO J=1_JPIM,Y
       DO I=1_JPIM,X
          TAB1(I+(J-1_JPIM)*X)=TAB2(I,J)
       END DO
    END DO
  END FUNCTION D2U

  FUNCTION U2D(TAB1,X) RESULT (TAB2)
    REAL(KIND=JPRB),DIMENSION(:)                             :: TAB1
    INTEGER(KIND=JPIM), INTENT(IN)                           :: X
    REAL(KIND=JPRB),DIMENSION(1_JPIM:X,1_JPIM:(SIZE(TAB1)/X)):: TAB2

    INTEGER(KIND=JPIM)                             :: I,IX,IY

    DO I=1_JPIM,SIZE(TAB1)
       IX=MOD(I,X)
       IF (IX==0) IX=X
       IY=((I-IX)/X)+1_JPIM
       TAB2(IX,IY)=TAB1(I)
    END DO
  END FUNCTION U2D

  FUNCTION MIX_ODEV(TO,TE) RESULT(T)
    REAL(KIND=JPRB),DIMENSION(:),INTENT(IN)                  :: TO,TE
    REAL(KIND=JPRB),DIMENSION(SIZE(TO)+SIZE(TE))             :: T

    INTEGER(KIND=JPIM)                             :: I

    DO I=1_JPIM,(SIZE(TO)+SIZE(TE))/2_JPIM
       T((2_JPIM*I)-1_JPIM)=TE(I)
       T(2_JPIM*I)=TO(I)
    END DO
  END FUNCTION MIX_ODEV

  SUBROUTINE SPLIT_ODEV(T,TO,TE)
    REAL(KIND=JPRB),DIMENSION(:),INTENT(IN)                  :: T
    REAL(KIND=JPRB),DIMENSION(SIZE(T)/2_JPIM),INTENT(OUT)    :: TO,TE

    INTEGER(KIND=JPIM)                             :: I

    DO I=1_JPIM,SIZE(T)/2_JPIM
       TO(I)=T(2_JPIM*I)
       TE(I)=T((2_JPIM*I)-1_JPIM)
    END DO
  END SUBROUTINE SPLIT_ODEV

END MODULE ARRAY_LIB
