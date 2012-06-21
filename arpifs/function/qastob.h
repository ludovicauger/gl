C***************************************************************************
C                                                          DEBUT DE QASTOB *
C***************************************************************************
C  CD QASTOB:
C  ---------  MODELISATION STATISTIQUE DES CORRELATIONS ENTRE ERREURS
C             D'OBSERVATION.
C
C  AUTEUR:    MCP + PB   LE 27/05/91
C  -------
C
C  HYPOTHESES:
C  ----------
C            POUR LES RADIOSONDAGES, LES COVARIANCES ENTRE ERREURS DE
C            TEMPERATURE SONT OBTENUES PAR DERIVATION DES COVARIANCES
C            ENTRE ERREURS DE GEOPOTENTIEL (LES ECARTS-TYPES DOIVENT
C            DONC ETRE COHERENTS).
C            POUR LES SATEM, LES EPAISSEURS SONT CONSIDEREES COMME DES
C            DERIVEES VERTICALES (TEMPERATURES) ET NON COMME DES DIFFE-
C            RENCES, CONTRAIREMENT AUX ERREURS GUESS. LE MODELE ME
C            SEMBLE FAUX ET EST A REVOIR (MCP LE 25/04/91)
C
C  MODIFICATIONS:  effet de pepite                             V.Casse 03/92
C  -------------
C***************************************************************************
C
C A. DEFINITION DES VARIABLES ET FONCTIONS UTILISEES.
C    -----------------------------------------------
C
C A.1 ARGUMENTS DES FONCTIONS IN-LINE:
C     - - - - - - - - - - - - - - - -
C     PD   : DISTANCE (METRES) ENTRE LES 2 POINTS CONCERNES;
C     P.   : PRESSION (PASCALS) DES POINTS CONCERNES;
C     PET..: ECART-TYPE D'ERREUR D'OBS POUR PARAMETRE ET POINT CONCERNES
C            (VALEURS EXPERIMENTALES).
C
C   ATTENTION! LA VARIABLE PD DEPEND DE LA SPHERE SUR LAQUELLE ON SE PLACE
C              ATTENTION DONC DANS LES ROUTINES D'APPEL...
C
C   ARGUMENTS A INITIALISER PAR LE CD QAERRO:
C
C     PKZO5  : "PORTEE" VERTICALE Z RS
C     PKHO5  : "PORTEE" VERTICALE H RS
C     PKUO5  : "PORTEE" VERTICALE U RS
C     PKUO6  : "PORTEE" VERTICALE U PILOT
C     PKDZO7 : "PORTEE" VERTICALE DZ SATEM
C
C     PODZO7 : "PORTEE" HORIZONTALE DZ SATEM
C
C A.2 FONCTIONS IN-LINE UTILISEES (DU CD QASTAT):
C     - - - - - - - - - - - - - - - - - - - - - -
C     FV    : FONCTION DE STRUCTURE VERTICALE
C     FRVTT : FONCTION DE CORR. VERTICALE   T_T
C     FRVTZ :    "         "        "       T_Z
C     FRVZT :    "         "        "       Z_T
C     FRHTT :    "         "    HORIZONTALE T_T
C
C     ------------------------------------------------------------------
C
C B. MODELES DE COVARIANCE. (TERME GENERIQUE:  FC X Y O N ,   AVEC
C    ---------------------   X,Y : VARIABLES METEO  ET  N: TYPE D'OBS)
C
C B.3 SATOB:
C     - - -
C  VENTS:
      FCUUO3(PET1,PET2,PD,P1,P2) = 0.
C  HUMIDITES:
      FCHHO3(PET1,PET2,PD,P1,P2) = 0.
C
C B.5 RADIOSONDAGES:
C     - - - - - - - -
C  GEOPOTENTIEL ET TEMPERATURE:
      FCZZO5(PET1,PET2,P1,P2,PKZO5) = 0.8*PET1*PET2*FV(P1,P2,PKZO5)
      FCTZO5(PET1,PET2,P1,P2,PKZO5) = 0.8*PET1*PET2*FRVTZ(P1,P2,PKZO5)
      FCZTO5(PET1,PET2,P1,P2,PKZO5) = 0.8*PET1*PET2*FRVZT(P1,P2,PKZO5)
      FCTTO5(PET1,PET2,P1,P2,PKZO5) = 0.8*PET1*PET2*FRVTT(P1,P2,PKZO5)
C  HUMIDITES:
      FCHHO5(PET1,PET2,P1,P2,PKHO5) = 0.8*PET1*PET2*FV(P1,P2,PKHO5)
C  VENTS:
      FCUUO5(PET1,PET2,P1,P2,PKUO5) = 0.8*PET1*PET2*FV(P1,P2,PKUO5)
C
C B.6 PILOT:
C     - - - -
C  VENTS:
      FCUUO6(PET1,PET2,P1,P2,PKUO6) = 0.8*PET1*PET2*FV(P1,P2,PKUO6)
C
C B.7 SATEM:
C     - - - -
C  EPAISSEURS (ON LES CONSIDERE COMME DES TEMPERATURES AU NIVEAU MEDIAN):
      FCZZO7(PET1,PET2,PD,P1S,P1I,P2S,P2I,PODZO7,PKDZO7) = 0.8 *
     .      PET1*PET2*FRHTT(PD,PODZO7)
     .               *FRVTT(SQRT(P1S*P1I),SQRT(P2S*P2I),PKDZO7)
C  HUMIDITES:
      FCHHO7(PET1,PET2,PD,P1,P2) = 0.
C                                                           ****************
C                                                            FIN DE QASTOB *
C***************************************************************************
