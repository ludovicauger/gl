MODULE DATAS_FA
  !
  ! Version 2008.0710 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART , ONLY : LENCH
  USE NEW_TYPES, ONLY : FACAD, DELTA
  USE ARRAY_LIB, ONLY : REDIM, MIX_ODEV, SPLIT_ODEV
  IMPLICIT NONE

CONTAINS

  FUNCTION ALIFA(IUNIT, VCAD, NOMCHP) RESULT (GRP)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNIT
    TYPE(FACAD), INTENT(IN)                                  :: VCAD
    CHARACTER(LEN=LENCH), INTENT(IN)                         :: NOMCHP
    REAL(KIND=JPRB), DIMENSION(1_JPIM:VCAD%VAREGG%INDICES%NDLON,1_JPIM:VCAD%VAREGG%INDICES%NDGL) :: GRP

    INTEGER(KIND=JPIM)                             :: IR,JN,NSEFRE,NDLSUR,NFTM,NDGLSUR
    REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE     :: SP,SP2,TRIGSE
    REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: GP,ZFFT
    INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE  :: NFAXE

    IF (ANY(VCAD%CHAMP(:)%NOMCH == NOMCHP)) THEN
       IF(ALL( PACK(VCAD%CHAMP(:)%SPECTRAL,VCAD%CHAMP(:)%NOMCH == NOMCHP))) THEN
          NDLSUR  = VCAD%VAREGG%INDICES%NDLON+MOD(VCAD%VAREGG%INDICES%NDLON,2_JPIM)+2_JPIM
          NDGLSUR = VCAD%VAREGG%INDICES%NDGL+MOD(VCAD%VAREGG%INDICES%NDGL,2_JPIM)+2_JPIM
          NFTM    = 2_JPIM*(VCAD%TRONC%NMSMAX+1_JPIM)
          NSEFRE  = 4_JPIM*ELIPS_AREA(VCAD%TRONC%NMSMAX,VCAD%TRONC%NSMAX)                          
          ALLOCATE(SP(1_JPIM:NSEFRE))
          CALL FACILE(IR, IUNIT, NOMCHP(1_JPIM:4_JPIM), 0_JPIM, NOMCHP(5_JPIM:LENCH), SP, .TRUE.)
          ALLOCATE(SP2(NDGLSUR*NFTM))
          SP2     = 0.0_JPRB
          SP2     = CONVRT2FFT(SP,VCAD%TRONC%NMSMAX,VCAD%TRONC%NSMAX,NDGLSUR)
          DEALLOCATE(SP)
          ALLOCATE(NFAXE(1_JPIM:10_JPIM))
          ALLOCATE(TRIGSE(1_JPIM:VCAD%VAREGG%INDICES%NDGL)) 
          CALL SET99(TRIGSE,NFAXE,VCAD%VAREGG%INDICES%NDGL)   
          CALL FFT992(SP2, TRIGSE, NFAXE, 1_JPIM, NDGLSUR, VCAD%VAREGG%INDICES%NDGL, NFTM, 1_JPIM)
          DEALLOCATE(TRIGSE)
          DEALLOCATE(NFAXE)
          ALLOCATE(ZFFT(1_JPIM:NDGLSUR,1_JPIM:NFTM))
          ZFFT(1_JPIM:,1_JPIM:)=REDIM(SP2(1_JPIM:),NDGLSUR)
          DEALLOCATE(SP2)
          ALLOCATE(GP(1_JPIM:NDLSUR,1_JPIM:VCAD%VAREGG%INDICES%NDGL))
          GP      = 0.0_JPRB
          GP(1_JPIM:NFTM,1_JPIM:VCAD%VAREGG%INDICES%NDGL)=TRANSPOSE(ZFFT(1_JPIM:VCAD%VAREGG%INDICES%NDGL,1_JPIM:NFTM))
          DEALLOCATE(ZFFT)
          IF ((VCAD%VAREGG%PARAP%ZCODIL >= 0.0).OR.(VCAD%VAREGG%INDICES%NDLON > 1)) THEN
             ! (NON ACADEMIC CASE) or (ACADEMIC CASE and NDLON>1)              
             ALLOCATE(NFAXE(1_JPIM:10_JPIM))
             ALLOCATE(TRIGSE(1_JPIM:VCAD%VAREGG%INDICES%NDLON))    
             CALL SET99(TRIGSE,NFAXE,VCAD%VAREGG%INDICES%NDLON)   
             DO JN=1_JPIM,VCAD%VAREGG%INDICES%NDGL                                  
                CALL FFT992(GP(1_JPIM:,JN),TRIGSE,NFAXE,1_JPIM,NDLSUR,VCAD%VAREGG%INDICES%NDLON,1_JPIM,1_JPIM)
             END DO
             DEALLOCATE(TRIGSE)
             DEALLOCATE(NFAXE)
          ENDIF
          GRP=GP(1_JPIM:VCAD%VAREGG%INDICES%NDLON,1_JPIM:VCAD%VAREGG%INDICES%NDGL)
          DEALLOCATE(GP)         
       ELSE
          ALLOCATE(SP(1_JPIM:VCAD%VAREGG%INDICES%NDLON*VCAD%VAREGG%INDICES%NDGL))
          CALL FACILE(IR, IUNIT, NOMCHP(1_JPIM:4_JPIM), 0_JPIM, NOMCHP(5_JPIM:LENCH), SP, .FALSE.)
          GRP=REDIM(SP,VCAD%VAREGG%INDICES%NDLON)
          DEALLOCATE(SP)
       END IF
    ELSE
       WRITE(*,*) ' Le champ : ',NOMCHP," n'existe pas !!!"
       STOP
    END IF
  END FUNCTION ALIFA

  FUNCTION ELIPS_NRJ(X,Y,E) RESULT(R)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: X, Y
    REAL(KIND=JPRB), DIMENSION(:) , INTENT(IN)               :: E         
    REAL(KIND=JPRB), DIMENSION(0_JPIM:X)                     :: R

    REAL(KIND=JPRB),DIMENSION(1_JPIM:SIZE(E)/4_JPIM)                   :: EI, MXI
    REAL(KIND=JPRB),DIMENSION(1_JPIM:SIZE(E))                          :: ET
    INTEGER(KIND=JPIM),DIMENSION(1_JPIM:SIZE(E)/4_JPIM)                :: IMIXI 
    INTEGER(KIND=JPIM)                                                 :: I, J, S
    INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE                        :: KN, KM
    REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE                           :: COEF
    REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE                         :: MXI2
    REAL(KIND=JPRB)                                                    :: RATIO       

    S  = SIZE(E)/4_JPIM
    ET = E*E
    DO I=1_JPIM,S
       EI(I)=SUM(ET(4_JPIM*I-3_JPIM:4_JPIM*I))
    END DO
    ALLOCATE (KN(0_JPIM:Y))
    ALLOCATE (KM(0_JPIM:X))
    KN = 0_JPIM
    KM = 0_JPIM 
    CALL ELLIPS(X,Y,KN,KM)
    DEALLOCATE(KN)
    ! Valeur en x (y=0) de l'ellipse de meme excentricite que celle issue de NMSMAX et NSMAX
    ! pour chaque paquet de 4 coefficients spectraux
    ! La partie decimale permettant de ponderer la contribution aux ellipses "entieres" associees
    ALLOCATE(MXI2(0_JPIM:X,0_JPIM:Y))
    MXI2  = -1.0_JPRB 
    RATIO = REAL(X*X,KIND=JPRB)/REAL(Y*Y,KIND=JPRB) ! excentricite de l'ellipse        
    DO I=0_JPIM,X
       DO J=0_JPIM,KM(I)
          MXI2(I,J)=SQRT(REAL(I*I,KIND=JPRB)+(REAL(J*J,KIND=JPRB)*RATIO))
       END DO
    END DO
    MXI(1_JPIM:) = PACK(MXI2(:,:),MXI2(:,:) >= 0.0_JPRB)
    DEALLOCATE(MXI2)
    ! COEFF car 1/4 d'ellipse
    ALLOCATE(MXI2(0_JPIM:X,0_JPIM:Y))
    MXI2  = -1.0_JPRB           
    DO I=0_JPIM,X
       DO J=0_JPIM,KM(I)
          MXI2(I,J)=(2.0_JPRB**(MIN(1_JPIM,I)))*(2.0_JPRB**(MIN(1_JPIM,J)))
       END DO
    END DO
    DEALLOCATE(KM)
    ALLOCATE(COEF(1_JPIM:S))
    ! 1 en X=Y=0, 2 si X*Y=0, 4 sinon. Car on travaille sur 1/4 d'ellipse
    COEF(1_JPIM:)=PACK(MXI2(:,:),MXI2(:,:) >= 0.0_JPRB)
    DEALLOCATE(MXI2) 
    EI(1_JPIM:)=EI(1_JPIM:)*COEF(1_JPIM:)
    DEALLOCATE(COEF)            
    IMIXI(1_JPIM:)=INT(MXI(1_JPIM:))
    R   = 0.0_JPRB
    DO I=1_JPIM,S
       IF ((IMIXI(I).EQ.0_JPIM).AND.(MXI(I).NE.0.0_JPRB)) THEN
          ! cas ou Y > X, ces valeurs ne peuvent etre comptabilisees en X=0 mais en X=1, sinon 
          ! survaleur car en X=0 R=somme des 4 coefs uniquement
          R(IMIXI(I)+1_JPIM)=EI(I)+R(IMIXI(I)+1_JPIM)
       ELSE
          ! IMIXI(I) varie dans [0,MAX(X,Y)]
          IF (IMIXI(I).LT.X) R(IMIXI(I)+1_JPIM)=(EI(I)*(MXI(I)-REAL(IMIXI(I),KIND=JPRB)))+R(IMIXI(I)+1_JPIM) !contrib ellipse n+1
          ! A voir ===> faut-il reinjecter dans R(IMIXI(I)) si IMIXI(I).GT.X, soit :
          ! IF (IMIXI(I).LT.X) THEN
          !    R(IMIXI(I)+1_JPIM)=(EI(I)*(MXI(I)-REAL(IMIXI(I),KIND=JPRB)))+R(IMIXI(I)+1_JPIM) !contrib ellipse n+1
          ! ELSE
          !    R(IMIXI(I))=(EI(I)*(MXI(I)-REAL(IMIXI(I),KIND=JPRB)))+R(IMIXI(I)) !contrib ellipse n
          ! ENDIF
          R(IMIXI(I))=(EI(I)*(1.0_JPRB-(MXI(I)-REAL(IMIXI(I),KIND=JPRB))))+R(IMIXI(I)) !contrib ellipse n (n=IMIXI(I))
       END IF
    END DO
  END FUNCTION ELIPS_NRJ

  FUNCTION ELIPS_AREA(X,Y) RESULT (L)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: X, Y
    INTEGER(KIND=JPIM)                                       :: L

    INTEGER(KIND=JPIM),DIMENSION(0_JPIM:X)                             :: KM
    INTEGER(KIND=JPIM),DIMENSION(0_JPIM:Y)                             :: KN

    CALL ELLIPS(X,Y,KN,KM) 
    L=SUM(KM+1_JPIM)
  END FUNCTION ELIPS_AREA

  FUNCTION CONVRT2FFT(IN,X,Y,N) RESULT(OU)
    REAL(KIND=JPRB),DIMENSION(:),INTENT(IN)                  :: IN
    INTEGER(KIND=JPIM),INTENT(IN)                            :: X, Y, N
    REAL(KIND=JPRB),DIMENSION(N*2_JPIM*(X+1_JPIM))           :: OU

    INTEGER(KIND=JPIM),DIMENSION(2_JPIM*(X+1_JPIM),(N/2_JPIM))         :: MINQ 
    INTEGER(KIND=JPIM),DIMENSION((N/2_JPIM),2_JPIM*(X+1_JPIM))         :: TMINQ 
    REAL(KIND=JPRB),DIMENSION(2_JPIM*(X+1_JPIM),(N/2_JPIM))            :: OMINQ, EMINQ
    REAL(KIND=JPRB),DIMENSION((N/2_JPIM),2_JPIM*(X+1_JPIM))            :: TOMINQ, TEMINQ   
    REAL(KIND=JPRB),DIMENSION(N*(X+1_JPIM))                            :: OINI, EINI

    CALL SPLIT_ODEV(IN,OINI,EINI)
    MINQ   = MASQ(X,Y,N)
    OMINQ  = UNPACK(OINI,MINQ == 1_JPIM,0.0_JPRB)
    TOMINQ = TRANSPOSE(OMINQ)
    EMINQ  = UNPACK(EINI,MINQ == 1_JPIM,0.0_JPRB)
    TEMINQ = TRANSPOSE(EMINQ)
    TMINQ  = 1_JPIM
    OINI   = PACK(TOMINQ,TMINQ > 0_JPIM)
    EINI   = PACK(TEMINQ,TMINQ > 0_JPIM)
    OU     = MIX_ODEV(OINI,EINI)
  END FUNCTION CONVRT2FFT

  FUNCTION MASQ(X,Y,N) RESULT(T)
    INTEGER(KIND=JPIM),INTENT(IN)                                                :: X, Y, N
    INTEGER(KIND=JPIM),DIMENSION(1_JPIM:2_JPIM*(X+1_JPIM),1_JPIM:(N/2_JPIM))     :: T

    INTEGER(KIND=JPIM)                                                 :: I, J
    INTEGER(KIND=JPIM),DIMENSION(0_JPIM:X)                             :: KM
    INTEGER(KIND=JPIM),DIMENSION(0_JPIM:Y)                             :: KN
    CALL ELLIPS(X,Y,KN,KM) 

    T = 0_JPIM
    DO I=0_JPIM,Y
       DO J=0_JPIM,2_JPIM*KN(I)+1_JPIM
          T(J+1_JPIM,I+1_JPIM)=1_JPIM
       END DO
    END DO
  END FUNCTION MASQ

  FUNCTION EWN2MN(M, N, EWNX, EWNY) RESULT (EWN)
    INTEGER(KIND=JPIM),INTENT(IN)                            :: M, N
    REAL(KIND=JPRB),INTENT(IN)                               :: EWNX, EWNY
    TYPE(DELTA),DIMENSION(:),POINTER                         :: EWN

    INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE    :: KN, KM
    REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE     :: MXI2
    INTEGER(KIND=JPIM)                             :: SOEWN, I, J

    SOEWN = ELIPS_AREA(M,N)
    ALLOCATE (KN(0_JPIM:N))
    ALLOCATE (KM(0_JPIM:M))
    KN = 0_JPIM
    KM = 0_JPIM 
    CALL ELLIPS(M,N,KN,KM)
    DEALLOCATE(KN)
    ALLOCATE(MXI2(0_JPIM:M,0_JPIM:N))
    MXI2 = -1.0_JPRB           
    DO I=0_JPIM,M
       DO J=0_JPIM,KM(I)
          MXI2(I,J) = I*EWNX
       END DO
    END DO
    ALLOCATE(EWN(1_JPIM:SOEWN))
    EWN(1_JPIM:)%ONX=PACK(MXI2(:,:),MXI2(:,:) >= 0.0_JPRB)
    DEALLOCATE(MXI2)
    ALLOCATE(MXI2(0_JPIM:M,0_JPIM:N))
    MXI2 = -1.0_JPRB           
    DO I=0_JPIM,M
       DO J=0_JPIM,KM(I)
          MXI2(I,J) = J*EWNY
       END DO
    END DO
    EWN(1_JPIM:)%ONY=PACK(MXI2(:,:),MXI2(:,:) >= 0.0_JPRB)
    DEALLOCATE(MXI2)
    DEALLOCATE(KM)  
  END FUNCTION EWN2MN

  FUNCTION VORTI(U,V,EW) RESULT (VOR)
    REAL(KIND=JPRB), DIMENSION(:) , INTENT(IN)               :: U, V
    TYPE(DELTA),DIMENSION(:),INTENT(IN)                      :: EW
    REAL(KIND=JPRB), DIMENSION(SIZE(U))                      :: VOR

    INTEGER(KIND=JPIM)                             :: I, S

    S=SIZE(EW)
    DO I=1_JPIM,S
       VOR(4_JPIM*I-3_JPIM) = -EW(I)%ONX*V(4_JPIM*I-1_JPIM) + EW(I)%ONY*U(4_JPIM*I-2_JPIM)
       VOR(4_JPIM*I-2_JPIM) = -EW(I)%ONX*V(4_JPIM*I)        - EW(I)%ONY*U(4_JPIM*I-3_JPIM)
       VOR(4_JPIM*I-1_JPIM) =  EW(I)%ONX*V(4_JPIM*I-3_JPIM) + EW(I)%ONY*U(4_JPIM*I)
       VOR(4_JPIM*I)        =  EW(I)%ONX*V(4_JPIM*I-2_JPIM) - EW(I)%ONY*U(4_JPIM*I-1_JPIM)
    END DO
  END FUNCTION VORTI
  FUNCTION DIVERG(U,V,EW) RESULT (DIV)
    REAL(KIND=JPRB), DIMENSION(:) , INTENT(IN)               :: U, V
    TYPE(DELTA),DIMENSION(:),INTENT(IN)                      :: EW
    REAL(KIND=JPRB), DIMENSION(SIZE(U))                      :: DIV

    INTEGER(KIND=JPIM)                             :: I, S

    S=SIZE(EW)
    DO I=1_JPIM,S
       DIV(4_JPIM*I-3_JPIM)  = -EW(I)%ONX*U(4_JPIM*I-1_JPIM) - EW(I)%ONY*V(4_JPIM*I-2_JPIM)
       DIV(4_JPIM*I-2_JPIM)  = -EW(I)%ONX*U(4_JPIM*I)        + EW(I)%ONY*V(4_JPIM*I-3_JPIM)
       DIV(4_JPIM*I-1_JPIM)  =  EW(I)%ONX*U(4_JPIM*I-3_JPIM) - EW(I)%ONY*V(4_JPIM*I)
       DIV(4_JPIM*I)         =  EW(I)%ONX*U(4_JPIM*I-2_JPIM) + EW(I)%ONY*V(4_JPIM*I-1_JPIM)
    END DO
  END FUNCTION DIVERG
END MODULE DATAS_FA

