      SUBROUTINE WPRCUB(KNBLON,KNBLAT,PELON,PELAT,LDHEMN,LDHEMS,
     S           KNBSOR,PSLON,PSLAT,PCALST,KOIN,PZ,PXYLON,PXYLAT,
     S           LDPOLN,LDPOLS,PECSUV,PSCSUV)
C****
C********************************************************************
C****                                                               *
C****   WPRCUB : SOUS-PROGRAMME DE PREPARATION DE CONSTANTES        *
C****            UTILES POUR L'INTERPOLATION DE CHAMPS PAR          *
C****            LA METHODE BICUBIQUE.                              *
C****                                                               *
C****   OBJET: ON CALCULE ICI DES COEFFICIENTS DEPENDANT UNIQUE-    *
C****   -----  MENT DE LA GRILLE D'ENTREE ET DE LA POSITION DES     *
C****          POINTS DE SORTIE PAR RAPPORT A CELLE-CI.             *
C****                                                               *
C****   INTERFACE: CALL WPRCUB(KNBLON,KNBLAT,PELON,PELAT,LDGLOB,    *
C****   ---------  KNBSOR,PSLON,PSLAT,KOIN,PZ,PXYLON,PXYLAT,        *
C****              LDPOLN,LDPOLS)                                   *
C****                                                               *
C****     ENTREE:                                                   *
C****       KNBLON: NOMBRE DE LONGITUDES DE LA GRILLE DE DEPART     *
C****       KNBLAT: NOMBRE DE LATITUDES DE LA GRILLE DE DEPART      *
C****       PELON:  LISTE DES LONGITUDES DE LA GRILLE DE DEPART.    *
C****               ELLES SONT DONNEES DANS LE SENS CROISSANT       *
C****               D'OUEST EN EST, EN RD ET COMPRISES ENTRE        *
C****               0 ET 4*PI.                                      *
C****       PELAT:  LISTE DES LATITUDES DE LA GRILLE DE DEPART.     *
C****               DONNEES EN RD DU NORD AU SUD. INTERVALLE        *
C****               [ PI/2 ; -PI/2 ].                               *
C****       LDHEMN: VARIABLE LOGIQUE A VRAI SI LE DOMAINE DE DEPART *
C****               CONTIENT L'HEMISPHERE NORD EN ENTIER.           *
C****       LDHEMS: VARIABLE LOGIQUE A VRAI SI LE DOMAINE DE DEPART *
C****               CONTIENT L'HEMISPHERE SUD EN ENTIER.            *
C****       KNBSOR: NOMBRE DE POINTS D'INTERPOLATION.               *
C****       PSLON:  LISTE DES LONGITUDES DES POINTS D'INTERPOLA-    *
C****               TION ([ 0 ; 4*PI ]).                            *
C****       PSLAT:  LISTE DES LATITUDES DES POINTS D'INTERPOLATION. *
C****               ([ -PI/2 ; PI/2])                               *
C****       PCALST: ANGLE DE CALAGE ENTRE LA GRILLE D'ENTREE ET LA  *
C****               GRILLE DE PROJECTION STEREOGRAPHIQUE ASSOCIEE.  *
C****               ([ 0 ; 2*PI ]). PARAMETRE UTILE POUR LES INTER- *
C****               POLATIONS DE CHAMPS VECTORIELS.                 *
C****                                                               *
C****     SORTIE:                                                   *
C****       KOIN:   TABLEAU CONTENANT POUR CHAQUE POINT D'INTERPO-  *
C****               LATION LES COORDONNEES DU COIN N-W DU CARRE LE  *
C****               CONTENANT.                                      *
C****       PZ:     TABLEAU DE POSITION DE CHAQUE POINT D'INTERPO-  *
C****               LATION DANS LE CARRE LE CONTENANT.              *
C****       PXYLON: TABLEAU CONTENANT LES COEFFICIENTS X ET Y NECES-*
C****               SAIRES AU CALCUL DES CUBIQUES POUR CHAQUE LONGI-*
C****               TUDE DE LA GRILLE DE DEPART.(SAUF EXCEPTIONS)   *
C****       PXYLAT: ID POUR CHAQUE LATITUDE.(SAUF EXCEPTIONS)       *
C****       LDPOLN: VARIABLE LOGIQUE A VRAI SI LA GRILLE DE DEPART  *
C****               A UNE LATITUDE AU POLE NORD.                    *
C****       LDPOLS: ID POUR LE POLE SUD.                            *
C****       LDHEMN                                                  *
C****       LDHEMS                                                  *
C****       PECSUV: LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE DU POINT POUR CHAQUE LONGITUDE        *
C****               DE LA GRILLE D'ENTREE - PCALST.                 *
C****       PSCSUV: LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE DU POINT POUR CHAQUE POINT D'INTER-   *
C****               POLATION - PCALST.                              *
C****                                                               *
C****  METHODE: CONTROLE DES DONNEES D'ENTREE PUIS APPLICATION DES  *
C****  -------  FORMULES.                                           *
C****                                                               *
C****  REFERENCES EXTERNES: AUCUNE.                                 *
C****  -------------------                                          *
C****                                                               *
C****  AUTEUR: FABIENNE DUPONT -- POSTE 7251 -- 1/12/1988           *
C****  ------                                                       *
C****  DERNIERE MODIFICATION: CORRECTION DE BUGS AUX BORDS NORD     *
C****  ---------------------  ET SUD                                *
C****                         FABIENNE DUPONT -- 1/02/1990          *
C********************************************************************
C****
      PARAMETER (ZEPSI=1.E-5)
C
      DIMENSION PELON(KNBLON),PELAT(KNBLAT),PSLON(KNBSOR),PSLAT(KNBSOR)
      DIMENSION KOIN(KNBSOR,2),PZ(KNBSOR,2),
     S          PXYLON(KNBLON,2),PXYLAT(KNBLAT-1,2),
     S          PECSUV(KNBLON,2),PSCSUV(KNBSOR,2)
C
      LOGICAL LDHEMN,LDHEMS,LDPOLN,LDPOLS
C*
C*    -----------------------------------------------------------------
C*    1. INITIALISATION DE VARIABLES
C*       ---------------------------
C*
      DO 10 JI=1,KNBLON
         PXYLON(JI,1)=-1.
         PXYLON(JI,2)=2.
10    CONTINUE
C
      DO 11 JK=1,KNBLAT-1
         PXYLAT(JK,1)=2.
         PXYLAT(JK,2)=3.
11    CONTINUE
C
      ZPI=4.*ATAN(1.)
      ZPIS2=ZPI/2.
      ZPIS2M=-ZPIS2
      ZPI2=2*ZPI
      ZPI4=4*ZPI
C*
C*    -----------------------------------------------------------------
C*    2. CONTROLE DES ARGUMENTS D'ENTREE AU SOUS-PROGRAMME
C*       -------------------------------------------------
C*    2.1 GRILLE DE DEPART
C         - LONGITUDES
C
      ZLONMN=0.-ZEPSI
      ZLONMX=ZPI4+ZEPSI
C
      DO 210 JI=1,KNBLON
         IF(.NOT.(PELON(JI).LE.ZLONMX.AND.PELON(JI).GE.ZLONMN)) THEN
           WRITE(*,900) 'LONGITUDE',JI,PELON(JI)
           GOTO 1000
         ENDIF
210   CONTINUE
C
C         - LATITUDES
C
      IF(LDHEMN.AND..NOT.LDHEMS) THEN
        ZLATMX=ZPIS2+ZEPSI
        ZLATMN=0.-ZEPSI
      ELSE
        IF(LDHEMS.AND..NOT.LDHEMN) THEN
          ZLATMX=0.+ZEPSI
          ZLATMN=ZPIS2M-ZEPSI
        ELSE
          ZLATMX=ZPIS2+ZEPSI
          ZLATMN=ZPIS2M-ZEPSI
        ENDIF
      ENDIF
C
      DO 211 JK=1,KNBLAT
         IF(.NOT.(PELAT(JK).LE.ZLATMX.AND.PELAT(JK).GE.ZLATMN)) THEN
           WRITE(*,900) 'LATITUDE',JK,PELAT(JK)
           GOTO 1000
         ENDIF
211   CONTINUE
C*
C*    2.2 POINTS D'INTERPOLATION
C*        DANS LE CAS DU DOMAINE GLOBAL, ON CONTROLE QUE LES VALEURS
C*        ONT UN SENS.
C*        DANS LE CAS DU DOMAINE LIMITE, ON CONTROLE QUE LES POINTS
C*        SONT BIEN A L'INTERIEUR DU DOMAINE.
C         - LONGITUDES
C
      IF(LDHEMN.OR.LDHEMS) THEN
        ZLONMX=ZPI4+ZEPSI
        ZLONMN=0.-ZEPSI
      ELSE
        ZLONMX=PELON(KNBLON)+ZEPSI
        ZLONMN=PELON(1)-ZEPSI
      ENDIF
C
      DO 220 JN=1,KNBSOR
         IF(.NOT.(PSLON(JN).LE.ZLONMX.AND.PSLON(JN).GE.ZLONMN)) THEN
           WRITE(*,901) 'LONGITUDE',JN,PSLON(JN)
           GOTO 1000
         ENDIF
220   CONTINUE
C
C         - LATITUDES
C
      IF(LDHEMN) THEN
        ZLATMX=ZPIS2+ZEPSI
      ELSE
        ZLATMX=PELAT(1)+ZEPSI
      ENDIF
      IF(LDHEMS) THEN
        ZLATMN=ZPIS2M-ZEPSI
      ELSE
        ZLATMN=PELAT(KNBLAT)-ZEPSI
      ENDIF
C
      DO 221 JN=1,KNBSOR
         IF(.NOT.(PSLAT(JN).LE.ZLATMX.AND.PSLAT(JN).GE.ZLATMN)) THEN
           WRITE(*,901) 'LATITUDE',JN,PSLAT(JN)
           GOTO 1000
         ENDIF
221   CONTINUE
C*
C*    2.3 ANGLE DE CALAGE (GRILLE D'ENTREE,GRILLE STEREO), PCALST.
C*
      ZVALMN=0.-ZEPSI
      ZVALMX=ZPI2+ZEPSI
C
      IF(.NOT.(PCALST.LE.ZVALMX.AND.PCALST.GE.ZVALMN)) THEN
        WRITE(*,902) PCALST
        GOTO 1000
      ENDIF
C*
C*    -----------------------------------------------------------------
C*    3. INITIALISATION DES VARIABLES LOGIQUES LDPOLN ET LDPOLS.
C*       -------------------------------------------------------
C*       LDPOLN, RESPECTIVEMENT LDPOLS, EST A .TRUE. SI LE POLE NORD,
C*       RESPECTIVEMENT LE POLE SUD, EST UNE LATITUDE DE LA GRILLE DE
C*       DEPART.
C*
      LDPOLN=.FALSE.
      IF(LDHEMN) THEN
        IF(PELAT(1).GT.(ZPIS2-ZEPSI)) LDPOLN=.TRUE.
      ENDIF
C
      LDPOLS=.FALSE.
      IF(LDHEMS) THEN
        IF(PELAT(KNBLAT).LT.(ZPIS2M+ZEPSI)) LDPOLS=.TRUE.
      ENDIF
C*
C*    -----------------------------------------------------------------
C*    4. POUR CHAQUE POINT D'INTERPOLATION, CALCUL DES INDICES DE
C*       POSITION DU COIN N-W DU CARRE DE LA GRILLE DE DEPART LE
C*       CONTENANT.
C*       --------------------------------------------------------
C*
      DO 4 JN=1,KNBSOR
C
         DO 40 JI=1,KNBLON
            IF(PSLON(JN).LT.PELON(JI)-ZEPSI) THEN
              KOIN(JN,2)=JI-1
              GOTO 400
            ENDIF
40       CONTINUE
         KOIN(JN,2)=KNBLON
400      IF(KOIN(JN,2).EQ.0) KOIN(JN,2)=KNBLON
C
         DO 41 JK=1,KNBLAT
            IF(PSLAT(JN).GT.PELAT(JK)-ZEPSI) THEN
              KOIN(JN,1)=JK-1
              GOTO 410
            ENDIF
41       CONTINUE
         KOIN(JN,1)=KNBLAT
410      CONTINUE
         IF(LDPOLN) KOIN(JN,1)=MAX0(1,KOIN(JN,1))
C
4     CONTINUE
C*
C*    ----------------------------------------------------------------
C*    5. CALCUL DES COEFFICIENTS Z DE REPERAGE DES POINTS
C*       D'INTERPOLATION DANS LE TABLEAU PZ.
C*       ------------------------------------------------
C        PZ(I,1): POSITIONNEMENT EN LATITUDE
C        PZ(I,2): POSITIONNEMENT EN LONGITUDE
C
      DO 50 JN=1,KNBSOR
C
         IF(KOIN(JN,1).GE.2.AND.KOIN(JN,1).LE.KNBLAT-2) THEN
C
           PZ(JN,1)=(PSLAT(JN)-PELAT(KOIN(JN,1)-1))/
     S              (PELAT(KOIN(JN,1))-PELAT(KOIN(JN,1)-1))
C
         ELSE
C
           IF (KOIN(JN,1).EQ.1) THEN
             PZ(JN,1)=(PELAT(1)-PSLAT(JN))/(PELAT(1)-PELAT(2))
           ELSE IF (KOIN(JN,1).EQ.0) THEN
             PZ(JN,1)=(ZPIS2-PSLAT(JN))/(ZPIS2-PELAT(1))
           ELSE IF (KOIN(JN,1).EQ.(KNBLAT-1)) THEN
             PZ(JN,1)=(PSLAT(JN)-PELAT(KNBLAT-1))/
     S                (PELAT(KNBLAT)-PELAT(KNBLAT-1))
           ELSE IF (KOIN(JN,1).EQ.KNBLAT) THEN
             PZ(JN,1)=(PELAT(KNBLAT)-PSLAT(JN))/
     S                (PELAT(KNBLAT)+ZPIS2)
           ENDIF
C
         ENDIF
C
50    CONTINUE
C
      DO 51 JN=1,KNBSOR
C
         IF(KOIN(JN,2).LE.KNBLON-1) THEN
           PZ(JN,2)=(PSLON(JN)-PELON(KOIN(JN,2)))/
     S              (PELON(KOIN(JN,2)+1)-PELON(KOIN(JN,2)))
         ELSE
           PZ(JN,2)=(PSLON(JN)-PELON(KNBLON))/
     S              (ZPI2+PELON(1)-PELON(KNBLON))
         ENDIF
C
51    CONTINUE
C*
C*    -----------------------------------------------------------------
C*    6. CALCUL DES COEFFICIENTS X ET Y POUR CHAQUE LATITUDE POUR
C*       LAQUELLE ILS SONT SUSCEPTIBLES D'AVOIR UN SENS. RESULTAT
C*       DANS PXYLAT.
C*       --------------------------------------------------------
C        PXYLAT(I,1): COEFFICIENT X LORSQUE KOIN(JN,1)=I
C        PXYLAT(I,2): COEFFICIENT Y LORSQUE KOIN(JN,1)=I
C
      DO 60 JK=2,KNBLAT-1
         PXYLAT(JK,1)=(PELAT(JK+1)-PELAT(JK-1))/
     S                (PELAT(JK)-PELAT(JK-1))
60    CONTINUE
C
      IF(LDHEMN.AND..NOT.LDPOLN) PXYLAT(1,1)=(PELAT(2)-ZPIS2)/
     S                           (PELAT(1)-ZPIS2)
C
      DO 61 JK=2,KNBLAT-2
         PXYLAT(JK,2)=(PELAT(JK+2)-PELAT(JK-1))/
     S                (PELAT(JK)-PELAT(JK-1))
61    CONTINUE
C
      IF(LDHEMN.AND..NOT.LDPOLN) PXYLAT(1,2)=(PELAT(3)-ZPIS2)/
     S                           (PELAT(1)-ZPIS2)
      IF(LDHEMS.AND..NOT.LDPOLS) PXYLAT(KNBLAT-1,2)=
     S  (ZPIS2M-PELAT(KNBLAT-2))/(PELAT(KNBLAT-1)-PELAT(KNBLAT-2))
C*
C*    ------------------------------------------------------------------
C*    7. CALCUL DES COEFFICIENTS X ET Y POUR CHAQUE LONGITUDE POUR
C*       LAQUELLE ILS SONT SUSCEPTIBLES D'AVOIR UN SENS. RESULTATS
C*       DANS PXYLON.
C*       ---------------------------------------------------------
C        PXYLON(I,1): COEFFICIENT X LORSQUE KOIN(JN,2)=I
C        PXYLON(I,2): COEFFICIENT Y LORSQUE KOIN(JN,2)=I
C
      DO 70 JI=2,KNBLON-1
         PXYLON(JI,1)=(PELON(JI-1)-PELON(JI))/
     S                (PELON(JI+1)-PELON(JI))
70    CONTINUE
C
      IF(LDHEMN.OR.LDHEMS) THEN
        PXYLON(1,1)=(PELON(KNBLON)-ZPI2-PELON(1))/(PELON(2)-PELON(1))
        PXYLON(KNBLON,1)=(PELON(KNBLON-1)-PELON(KNBLON))/
     S                   (PELON(1)+ZPI2-PELON(KNBLON))
      ENDIF
C
      DO 71 JI=1,KNBLON-2
         PXYLON(JI,2)=(PELON(JI+2)-PELON(JI))/
     S                (PELON(JI+1)-PELON(JI))
71    CONTINUE
C
      IF(LDHEMN.OR.LDHEMS) THEN
        PXYLON(KNBLON-1,2)=(PELON(1)+ZPI2-PELON(KNBLON-1))/
     S                     (PELON(KNBLON)-PELON(KNBLON-1))
        PXYLON(KNBLON,2)=(PELON(2)+ZPI2-PELON(KNBLON))/
     S                   (PELON(1)+ZPI2-PELON(KNBLON))
      ENDIF
C*
C*    -----------------------------------------------------------------
C*    8. CALCUL DES LIGNES TRIGONOMETRIQUES UTILES POUR LES INTER-
C*       POLATIONS DE CHAMPS VECTORIELS.
C*       ---------------------------------------------------------
C        8.1 RELATIVES A LA GRILLE D'ENTREE DANS PECSUV.
C            PECSUV(I,1): COS(LAMBDA(I)-PCALST)
C            PECSUV(I,2): SIN(LAMBDA(I)-PCALST)
C
      DO 810 JI=1,KNBLON
         PECSUV(JI,1)=COS(PELON(JI)-PCALST)
         PECSUV(JI,2)=SIN(PELON(JI)-PCALST)
810   CONTINUE
C
C        8.2 RELATIVES AUX POINTS D'INTERPOLATION DANS PSCSUV.
C            PSCSUV(I,1): COS(LAMBDA(I)-PCALST)
C            PSCSUV(I,2): SIN(LAMBDA(I)-PCALST)
C
      DO 820 JN=1,KNBSOR
C
         IF(.NOT.(PSLAT(JN).GT.ZPIS2-ZEPSI.OR.PSLAT(JN).LT.
     S      ZPIS2M+ZEPSI)) THEN
           PSCSUV(JN,1)=COS(PSLON(JN)-PCALST)
           PSCSUV(JN,2)=SIN(PSLON(JN)-PCALST)
         ELSE
           PSCSUV(JN,1)=0.
           PSCSUV(JN,2)=-1.
         ENDIF
C
820   CONTINUE
C*
C*    -----------------------------------------------------------------
C*    9. FORMATS
C*       -------
C*
900   FORMAT(2X,'*** VALEUR DE LA ',A9,' NO ',I3,' HORS BORNES. ( ',
     SF10.2,' ) ***')
901   FORMAT(2X,'*** VALEUR DE LA ',A9,' DU POINT D''INTERPOLATION NO ',
     SI3,' HORS DOMAINE OU HORS BORNES. ( ',F10.2,' ) ***')
902   FORMAT(2X,'*** VALEUR DE L''ANGLE DE CALAGE (GRILLE D''ENTREE,',
     S' GRILLE STEREO) HORS BORNES. ( ',F10.2,' ) ***')
C
C
1000  RETURN
      END
