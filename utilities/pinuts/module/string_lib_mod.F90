MODULE STRING_CONVERT
!
! Version 2006.1912 by JD GRIL
!
#include "mykind.h"
!
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : LENNF, LENST, LNSTR, OFCAS, CINTR, CSTAR, CNINE, CZERO, CSLAH
  USE NEW_TYPES, ONLY : STRING, RANGE_SS
  IMPLICIT NONE

  INTERFACE I2STR
     MODULE PROCEDURE I2STRS, I2STRP
  END INTERFACE
  INTERFACE ASSIGNMENT(=)
     MODULE PROCEDURE I2C,I2S,S2C,C2S
  END INTERFACE

CONTAINS 

  SUBROUTINE C2S(S,C)
    CHARACTER(LEN=*), INTENT(IN)                             :: C
    TYPE(STRING), INTENT(OUT)                                :: S

    S%C = TRIM(C)
  END SUBROUTINE C2S

  SUBROUTINE S2C(C,S)
    CHARACTER(LEN=*), INTENT(OUT)                            :: C
    TYPE(STRING), INTENT(IN)                                 :: S

    C = TRIM(S%C)
  END SUBROUTINE S2C

  SUBROUTINE I2S(S,I)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: I
    TYPE(STRING), INTENT(OUT)                                :: S

    CHARACTER(LEN=LNSTR)                           :: C

    C = I
    S = C
  END SUBROUTINE I2S

  RECURSIVE SUBROUTINE I2C(C,I)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: I
    CHARACTER (LEN=*), INTENT(OUT)                           :: C

    CHARACTER                                      :: CT

    CT = CHAR(OFCAS+MOD(I,10_JPIM))
    IF (I<10_JPIM) THEN
       C = TRIM(CT)
    ELSE
       C = I/10_JPIM 
       C = TRIM(C) // CT
    END IF
  END SUBROUTINE I2C

  RECURSIVE FUNCTION I2STRS(I) RESULT (S)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: I
    CHARACTER(LEN=LENST)                                     :: S

    CHARACTER                                      :: C

    C = CHAR(OFCAS+MOD(I,10_JPIM))
    IF (I<10_JPIM) THEN
       S = TRIM(C)
    ELSE
       S = TRIM(I2STR(I/10_JPIM)) // C
    END IF
  END FUNCTION I2STRS

  FUNCTION I2STRP(I, L, P) RESULT (S)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: I, L
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)                 :: P
    CHARACTER(LEN=L)                                         :: S

    CHARACTER(LEN=LENST)                           :: ST
    INTEGER(KIND=JPIM)                             :: DP, FP

    ST = I2STR(I)
    IF (PRESENT(P)) THEN 
       DP=MIN(P,LEN_TRIM(ST))
       FP=MIN(DP+L-1_JPIM,LEN_TRIM(ST)) 
    ELSE
       FP=LEN_TRIM(ST)
       DP=MAX(1_JPIM,FP-L+1_JPIM)
    END IF
    S(1_JPIM:FP-DP+1_JPIM)=ST(DP:FP)
  END FUNCTION I2STRP

  FUNCTION ILEN(I) RESULT (L)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: I
    INTEGER(KIND=JPIM)                                       :: L

    L = INT(LOG10(REAL(I,KIND=JPRB)))+1_JPIM
  END FUNCTION ILEN

  FUNCTION SLEN(S) RESULT (L)
    TYPE(STRING), INTENT(IN)                                 :: S
    INTEGER(KIND=JPIM)                                       :: L

    L = LEN(TRIM(S%C))
  END FUNCTION SLEN

  FUNCTION SUBSTR_RANGE(S,SB) RESULT(R)
    CHARACTER(LEN=*), INTENT(IN)                             :: S, SB
    TYPE(RANGE_SS)                                           :: R

    R%IS=INDEX(S,SB)
    R%L=LEN(SB)
    R%IE=R%IS+R%L-1_JPIM
    IF (R%IS == 0_JPIM) R%IE=0_JPIM


  END FUNCTION SUBSTR_RANGE

  FUNCTION SUBNCHAR_RANGE(S,C) RESULT(R)
    CHARACTER(LEN=*), INTENT(IN)                             :: S
    CHARACTER(LEN=1_JPIM), INTENT(IN)                        :: C
    TYPE(RANGE_SS)                                           :: R

    R%IS=INDEX(S,C)
    R%IE=INDEX(S,C,.TRUE.)
    IF (R%IS == 0_JPIM) THEN
       R%L=0_JPIM
    ELSE
       IF (VERIFY(S(R%IS:R%IE),C) == 0_JPIM) THEN ! caracteres consecutifs seulement
         R%L=R%IE-R%IS+1_JPIM 
       ELSE
         R%IS=0_JPIM
         R%IE=0_JPIM
         R%L=0_JPIM
       END IF
    END IF
  END FUNCTION SUBNCHAR_RANGE

  FUNCTION STR_REPCHAR(S,OC,NC) RESULT(R)
    CHARACTER(LEN=*), INTENT(IN)                             :: S
    CHARACTER(LEN=1_JPIM), INTENT(IN), OPTIONAL              :: OC, NC
    CHARACTER(LEN=LEN(S))                                    :: R

    INTEGER(KIND=JPIM)                             :: I, SA

    SA = LEN(S)
    R=S
    LP : DO I=1_JPIM,SA
       IF(R(I:I) /= OC) CYCLE LP
       R(I:I)=NC
    END DO LP
  END FUNCTION STR_REPCHAR

  FUNCTION STR_WILDEQ(A,B,AW,NW,R) RESULT(F)
    CHARACTER(LEN=*), INTENT(IN)                             :: A, B
    CHARACTER(LEN=1_JPIM), INTENT(IN), OPTIONAL              :: AW, NW
    LOGICAL, INTENT(IN), OPTIONAL                            :: R                     
    LOGICAL                                                  :: F

    CHARACTER(LEN=1_JPIM)                          :: TAW, TNW
    INTEGER(KIND=JPIM)                             :: I, SA
    LOGICAL                                        :: TR
    CHARACTER(LEN=LEN(B))                          :: TB

    IF(PRESENT(R)) THEN
       TR = R
    ELSE
       TR = .FALSE.
    END IF

    IF(PRESENT(AW)) THEN
       TAW = AW
    ELSE
       TAW = CINTR
    END IF

    IF(PRESENT(NW)) THEN
       TNW = NW
    ELSE
       TNW = CSTAR
    END IF

    IF(TR) THEN
       TB = STR_REPCHAR(B,TNW,TAW) 
    ELSE
       TB = B
    END IF
    SA = LEN(A)
    IF (SA /= LEN(B)) THEN
       F = .FALSE.
    ELSE
       F = .TRUE.
       LP : DO I=1_JPIM,SA
          IF (TB(I:I)  == TAW) CYCLE LP
          IF ((TB(I:I) == TNW).AND.((LGE(A(I:I),CZERO)).AND.(LLE(A(I:I),CNINE)))) CYCLE LP
          IF (TB(I:I) /= A(I:I)) THEN
             F = .FALSE.
             EXIT LP
          END IF
       END DO LP
    END IF
  END FUNCTION STR_WILDEQ

  FUNCTION NAME_FILE(PATH) RESULT (NAME)
    CHARACTER(LEN=*), INTENT(IN)                             :: PATH
    CHARACTER(LEN=LENNF)                                     :: NAME

    INTEGER(KIND=JPIM)                             :: LAST_SLASH

    LAST_SLASH = SCAN(PATH,CSLAH,.TRUE.)
    ! A cause du compilateur sun qui renvoie -xxx et pas 0
    ! si il n'y a pas d'occurence avec .TRUE.(voir mykind.h)
    _STATMT1_(LAST_SLASH)
    ! ------------------------------------------------------
    NAME = PATH(LAST_SLASH+1_JPIM:)
  END FUNCTION NAME_FILE
END MODULE STRING_CONVERT
