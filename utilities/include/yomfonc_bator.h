C  CD YOMFONC  : fonctions statistiques "inline"
C  ----------
C  Ph. Caille    10.03.1998
C-----------------------------------------------------------------------------------------
      FDLP2(P1,P2)                  = (P2-P1) * (P2-P1)
      FV(P1,P2,PK)                  = 1. / (1. + PK * FDLP2(P1,P2))
      FRVZZ(P1,P2,PKZ)              = FV(P1,P2,PKZ)
      FSIGDZ(PETZS,PETZI,PS,PI,PKZ) =
     &  SQRT( PETZS**2 + PETZI**2 - 2. *PETZS*PETZI*FRVZZ(PS,PI,PKZ) )
C-----------------------------------------------------------------------------------------

