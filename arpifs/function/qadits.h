C****-------------------------------------------------------------------
C**** CD QADITS : 1) CALCUL DE LA DISTANCE SUR LA SPHERE ENTRE DEUX
C**** ---------      POINTS P1 ET P2 (ARC DE GRAND CERCLE OU RUSTIQUE)
C****             2) CALCUL DES ANGLES BETA1 ET BETA2 EXISTANT EN P1 ET
C****                P2 ENTRE DIRECTION EST ET ARC DE GRAND CERCLE ORIENTE
C****                DE P1 A P2. 
C****                 (fin des calculs dans FUNCTIONS :
C****                          CACO1T CASI1T CACO2T CASI2T).
C****
C****          REMARQUE: ON A BESOIN DU COMDECK YOMCST (pour RA)
C****-------------------------------------------------------------------
C**** AUTEUR : YD 08/89  MCP 12/90,04/91  PB 03/91,09/91  VC 09/94  FT 06/95
C****-------------------------------------------------------------------
C 1. DISTANCE ENTRE 2 POINTS (ARC DE GRAND CERCLE):
C    ==============================================
C 1.1 COSINUS ET ABS(SINUS) DE L'ANGLE AU CENTRE ENTRE P1 ET P2
C     ------------------------------------------------------------------
      CACOSJ(PLA1,PLA2,PCOLO) = MIN ( MAX ( -1. ,
     s                          0.5 * ( COS(PLA2-PLA1) * (PCOLO+1.)
     s                                + COS(PLA2+PLA1) * (PCOLO-1.) )
     s                          ) , 1. )
      CACOSI(PLA1,PLO1,PLA2,PLO2) = CACOSJ(PLA1,PLA2,COS(PLO2-PLO1))
C
      CASINV(PCOSI) = MAX ( SQRT (1. - PCOSI*PCOSI) , 1.E-11 )
      CASINU(PLA1,PLO1,PLA2,PLO2) =
     s                   CASINV ( CACOSJ (PLA1,PLA2,COS(PLO2-PLO1)) )
C
C 1.2 DISTANCE ENTRE 2 PTS (LONGUEUR ARC GD CERCLE)
C     ------------------------------------------------------------------
cc    CADITS(PLA1,PLO1,PLA2,PLO2) =
cc   s               RA * ACOS ( CACOSJ (PLA1,PLA2,COS(PLO2-PLO1)) )
      CADIT2(PLA1,PLO1,PLA2,PLO2) =
     s      RA**2 * ( 1. - ( CACOSJ (PLA1,PLA2,COS(PLO2-PLO1)) )**2 )
C
C 1.3 DISTANCE ENTRE 2 PTS (RUSTIQUE: UTILISABLE POUR DLA ET DLO PETITS)
C     ------------------------------------------------------------------
cc    CADITR(PLA1,PLA2,PDLO) = RA * SQRT ( (PLA1-PLA2)*(PLA1-PLA2) +
cc   s                               .5*PDLO*PDLO*(1.+COS(PLA1+PLA2)) )
C ----------------------------------------------------------------------
C 2. ANGLES BETA1 ET BETA2.
C    ======================
C 2.1 COSINUS ET SINUS DE L'ANGLE BETA1
C     ---------------------------------
      CACON(PLA,PSILO) = COS(PLA) * PSILO
      CASI1N(PLA1,PLA2,PCOLO) = 0.5 * (SIN(PLA2-PLA1)*(1.+PCOLO)
     s                               + SIN(PLA2+PLA1)*(1.-PCOLO))
c fonctions mises en FUNCTION (f90 - cy13r6 - 06/95), puis (cy14 - 08/95)
c integrees dans le code (CATRMA et CACOVA) pour en diminuer le cout :
c     CACO1T(PLA1,PLO1,PLA2,PLO2,PSINUS) = MERGE
c    s    ( CACON(PLA2,SIN(PLO2-PLO1))/PSINUS , 1. , PSINUS.GE.1.E-10 )
c     CASI1T(PLA1,PLO1,PLA2,PLO2,PSINUS) = MERGE
c    s ( CASI1N(PLA1,PLA2,COS(PLO2-PLO1))/PSINUS ,
c    s    0. , PSINUS.GE.1.E-10 )
c fonctions non reconstruites (f90) car inutilisees :
cc    CACO1S(PLA1,PLO1,PLA2,PLO2) = CACO1T(PLA1,PLO1,PLA2,PLO2,
cc   s                              CASINU(PLA1,PLO1,PLA2,PLO2))
cc    CASI1S(PLA1,PLO1,PLA2,PLO2) = CASI1T(PLA1,PLO1,PLA2,PLO2,
cc   s                              CASINU(PLA1,PLO1,PLA2,PLO2))
C
C COSINUS ET SINUS DE L'ANGLE BETA2
C ---------------------------------
      CASI2N(PLA1,PLA2,PCOLO) = 0.5 * (SIN(PLA2-PLA1)*(PCOLO+1.)
     s                               + SIN(PLA2+PLA1)*(PCOLO-1.))
c fonctions mises en FUNCTION (f90 - cy13r6 - 06/95), puis (cy14 - 08/95)
c integrees dans le code (CATRMA et CACOVA) pour en diminuer le cout :
c     CACO2T(PLA1,PLO1,PLA2,PLO2,PSINUS) = MERGE
c    s    ( CACON(PLA1,SIN(PLO2-PLO1))/PSINUS , 1. , PSINUS.GE.1.E-10 )
c     CASI2T(PLA1,PLO1,PLA2,PLO2,PSINUS) = MERGE
c    s ( CASI2N(PLA1,PLA2,COS(PLO2-PLO1))/PSINUS ,
c    s    0. , PSINUS.GE.1.E-10 )
c fonctions non reconstruites (f90) car inutilisees :
cc    CACO2S(PLA1,PLO1,PLA2,PLO2) = CACO2T(PLA1,PLO1,PLA2,PLO2,
cc   s                              CASINU(PLA1,PLO1,PLA2,PLO2))
cc    CASI2S(PLA1,PLO1,PLA2,PLO2) = CASI2T(PLA1,PLO1,PLA2,PLO2,
cc   s                              CASINU(PLA1,PLO1,PLA2,PLO2))
C                                                      *****************
C                                                      * FIN DE QADITS *
C****--------------------------------------------------*****************
