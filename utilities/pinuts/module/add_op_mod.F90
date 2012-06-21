MODULE ADD_OP
!
! Version 2005.1118 by JD GRIL
!
#include "mykind.h"
!
  USE PARKIND1, ONLY : JPIM, JPRB
  USE NEW_TYPES, ONLY : TRUNC, ARRAYDEF, FACAD, VALOUTEGGX
  USE EGGANGLES, ONLY : LOLA
  USE EGGX_TOOLS, ONLY : OUTEGGX
  IMPLICIT NONE

  INTERFACE OPERATOR (.EQAEPS.)
     MODULE PROCEDURE PEQ        
  END INTERFACE
  INTERFACE OPERATOR (.NEAEPS.)
     MODULE PROCEDURE PNE
  END INTERFACE
  INTERFACE OPERATOR(==)
     MODULE PROCEDURE EQIND, EQLOLA, EQDOM, EQTRUNC
  END INTERFACE
  INTERFACE OPERATOR(/=)
     MODULE PROCEDURE NEIND, NELOLA, NEDOM, NETRUNC 
  END INTERFACE

CONTAINS
  FUNCTION EQTRUNC(T1,T2) RESULT (L)
  TYPE(TRUNC),INTENT(IN)                                     :: T1, T2
  LOGICAL                                                    :: L
    
    IF ((T1%NMSMAX == T2%NMSMAX).AND.(T1%NSMAX == T2%NSMAX)) THEN
       L = .TRUE.
    ELSE
       L = .FALSE.
    ENDIF

  END FUNCTION EQTRUNC

  FUNCTION NETRUNC(T1,T2) RESULT (L)
    TYPE(TRUNC),INTENT(IN)                                   :: T1, T2
    LOGICAL                                                  :: L
    L = .NOT.(T1 == T2)      
  END FUNCTION NETRUNC

  FUNCTION EQIND(I1,I2) RESULT (L)
    TYPE(ARRAYDEF),INTENT(IN)                                :: I1, I2
    LOGICAL                                                  :: L

    IF ((I1%NDLON == I2%NDLON).AND.(I1%NDGL == I2%NDGL).AND.(I1%NDLUN == I2%NDLUN).AND.(I1%NDLUX == I2%NDLUX).AND.&
        (I1%NDGUN == I2%NDGUN).AND.(I1%NDGUX == I2%NDGUX).AND.(I1%NBZONL == I2%NBZONL).AND.(I1%NBZONG == I2%NBZONG)) THEN
       L = .TRUE.
    ELSE
       L = .FALSE.
    ENDIF
  END FUNCTION EQIND

  FUNCTION NEIND(I1,I2) RESULT (L)
    TYPE(ARRAYDEF),INTENT(IN)                                :: I1, I2
    LOGICAL                                                  :: L

    L = .NOT.(I1 == I2)
  END FUNCTION NEIND

  FUNCTION NEDOM(D1,D2) RESULT (L)
    TYPE (FACAD), INTENT(IN)                                 :: D1, D2  
    LOGICAL                                                  :: L

    L = .NOT.(D1 == D2)
  END FUNCTION NEDOM

  FUNCTION PEQ(A,B) RESULT (L)
    REAL(KIND=JPRB), INTENT(IN)                              :: A, B
    LOGICAL                                                  :: L

    REAL(KIND=JPRB)                                :: EPS
    EPS = DEFEPS() 
    IF (ABS(A-B) > EPS) THEN
       L=.FALSE.
    ELSE
       L=.TRUE.   
    ENDIF
  END FUNCTION PEQ

  FUNCTION PNE(A,B) RESULT (L)
    REAL(KIND=JPRB), INTENT(IN)                              :: A, B
    LOGICAL                                                  :: L 

    L = .NOT.(A.EQAEPS.B)
  END FUNCTION PNE

  FUNCTION EQLOLA(OA1,OA2) RESULT (L)
    TYPE(LOLA), INTENT(IN)                                   :: OA1, OA2
    LOGICAL                                                  :: L 

    IF ((OA1%LON.EQAEPS.OA2%LON).AND.(OA1%LAT.EQAEPS.OA2%LAT)) THEN
       L=.TRUE.
    ELSE
       L= .FALSE.
    ENDIF
  END FUNCTION EQLOLA

  FUNCTION NELOLA(OA1,OA2) RESULT (L)
    TYPE(LOLA), INTENT(IN)                                   :: OA1, OA2
    LOGICAL                                                  :: L 

    L = .NOT.(OA1 == OA2)
  END FUNCTION NELOLA

  FUNCTION DEFEPS(EPS) RESULT (REPS)
    REAL(KIND=JPRB), INTENT(IN), OPTIONAL                    :: EPS
    REAL(KIND=JPRB)                                          :: REPS
    REAL(KIND=JPRB), SAVE                                    :: TREPS = 1E-10_JPRB

    IF (PRESENT(EPS)) THEN
       TREPS = EPS
    ENDIF
    REPS = TREPS
  END FUNCTION DEFEPS

  FUNCTION EQDOM(D1,D2) RESULT (L)
    TYPE (FACAD), INTENT(IN)                                 :: D1, D2  
    LOGICAL                                                  :: L

    TYPE (VALOUTEGGX)                              :: OEGG1, OEGG2

    OEGG1=OUTEGGX(D1)
    OEGG2=OUTEGGX(D2)
  
    IF (((D1%VAREGG%PARAP%ZCODIL*D2%VAREGG%PARAP%ZCODIL) < 0.).OR.&
         ((D1%VAREGG%INDICES.NE.D2%VAREGG%INDICES).OR.&
         ((D1%VAREGG%PARAP%ZCODIL > 0).AND.&
         ((D1%VAREGG%PARAP%NSOTRP.NE.D2%VAREGG%PARAP%NSOTRP).OR.&
         (D1%VAREGG%PARAP%NROTEQ.NE.D2%VAREGG%PARAP%NROTEQ).OR.& 
         (D1%VAREGG%PARAP%EBETA.EQAEPS.D2%VAREGG%PARAP%EBETA).OR.& 
         (D1%VAREGG%PARAP%ERPK.EQAEPS.D2%VAREGG%PARAP%ERPK).OR.& 
         (D1%VAREGG%PARAG%REF.NE.D2%VAREGG%PARAG%REF).OR.& 
         (D1%VAREGG%PARAG%ROT.NE.D2%VAREGG%PARAG%ROT).OR.& 
         (OEGG1%PGE(D1%VAREGG%INDICES%NDLUN,D1%VAREGG%INDICES%NDGUN).NE.&
         OEGG2%PGE(D2%VAREGG%INDICES%NDLUN,D2%VAREGG%INDICES%NDGUN)).OR.& 
         (OEGG1%PGE(D1%VAREGG%INDICES%NDLUX,D1%VAREGG%INDICES%NDGUX).NE.&
         OEGG2%PGE(D2%VAREGG%INDICES%NDLUX,D2%VAREGG%INDICES%NDGUX)))))) THEN
       L=.FALSE.
    ELSE
       L=.TRUE.
    ENDIF
  END FUNCTION EQDOM

END MODULE ADD_OP
