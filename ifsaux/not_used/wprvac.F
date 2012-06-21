      SUBROUTINE WPRVAC(KNLONX,KNBLON,KNBLAT,PELON,PELAT,LDHEMN,LDHEMS,
     S                  KNBSOR,PSLON,PSLAT,PCALST,KOINO,KOINA,PZO,PZA,
     S                  PXYLON,PXYLAT,LDPOLN,LDPOLS,PECSUV,PSCSUV)
C****
C********************************************************************
C****                                                               *
C****   WPRVAC : SOUS-PROGRAMME DE PREPARATION DE CONSTANTES        *
C****            UTILES POUR L'INTERPOLATION DE CHAMPS PAR          *
C****            LA METHODE BICUBIQUE, A PARTIR D'UNE GRILLE        *
C****            COMPTANT UN NOMBRE DE POINTS VARIABLE PAR          *
C****            PARALLELE.                                         *
C****                                                               *
C****   OBJET: ON CALCULE ICI DES COEFFICIENTS DEPENDANT UNIQUE-    *
C****   -----  MENT DE LA GRILLE D'ENTREE ET DE LA POSITION DES     *
C****          POINTS DE SORTIE PAR RAPPORT A CELLE-CI.             *
C****                                                               *
C****   INTERFACE: CALL WPRVAC(NKLONX,KNBLON,KNBLAT,PELON,PELAT,    *
C****   ---------  LDHEMN,LDHEMS,KNBSOR,PSLON,PSLAT,PCALST,KOINO,   *
C****              KOINA,PZO,PZA,PXYLON,PXYLAT,LDPOLN,LDPOLS,       *
C****              PECSUV,PSCSUV                                    *
C****                                                               *
C****     ENTREE:                                                   *
C****       KNLONX: NOMBRE MAXIMAL DE POINTS PAR PARALLELE DE LA    *
C****               GRILLE DE DEPART                                *
C****       KNBLON: TABLEAU (0:KNBLAT+1) CONTENANT LE NOMBRE DE     *
C****               POINTS POUR CHAQUE PARALLELE DE LA GRILLE DE    *
C****               DEPART. LES DONNEES D'ENTREE SONT DANS LA       *
C****               PARTIE 1:KNBLAT DU TABLEAU.                     *
C****       KNBLAT: NOMBRE DE LATITUDES DE LA GRILLE DE DEPART      *
C****       PELON:  LISTE DES LONGITUDES DE CHAQUE PARALLELE DE LA  *
C****               GRILLE DE DEPART.                               *
C****               TABLEAU (0:KNLONX+2,0:KNBLAT+1).                *
C****               ELLES SONT DONNEES DANS LE SENS CROISSANT       *
C****               D'OUEST EN EST, EN RD, ET COMPRISES ENTRE       *
C****               0 ET 4*PI. ELLE SONT DANS LA PARTIE DU          *
C****               TABLEAU (1:KNLONX,1:KNBLAT).                    *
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
C****      PECSUV:  LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE-PCALST POUR CHAQUE POINT DE LA GRILLE *
C****               D'ENTREE. TABLEAU(KNLONX,KNBLAT,2).             *
C****      PSCSUV:  LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE-PCALST POUR CHAQUE POINT DE SORTIE.   *
C****                                                               *
C****     SORTIE:                                                   *
C****       KOINO:  TABLEAU CONTENANT POUR CHAQUE POINT D'INTERPO-  *
C****               LATION LE NUMERO DES LONGITUDES IMMEDIATEMENT   *
C****               A L'OUEST DE CE POINT POUR LES 4 LATITUDES QUI  *
C****               L'ENTOURENT.                                    *
C****       KOINA:  TABLEAU CONTENANT POUR CHAQUE POINT D'INTERPO-  *
C****               LATION LE NUMERO DE LA LATITUDE IMMEDIATEMENT   *
C****               AU NORD DE CE POINT.                            *
C****       PZO:    TABLEAU DE POSITION EN LONGITUDE DE CHAQUE      *
C****               POINT D'INTERPOLATION  POUR LES 4 LATITUDES     *
C****               DE LA GRILLE D'ENTREE QUI L'ENCADRENT           *
C****       PZA:    TABLEAU DE POSITION EN LATITUDE DE CHAQUE POINT *
C****               D'INTERPOLATION                                 *
C****       PXYLON: TABLEAU CONTENANT LES COEFFICIENTS X ET Y DE    *
C****               SITION EN LONGITUDE NECESSAIRES POUR LE CALCUL  *
C****               DES CUBIQUES POUR LES 4 LATITUDES QUI ENCADRENT *
C****               CHAQUE POINT D'INTERPOLATION                    *
C****       PXYLAT: TABLEAU DES COEFFICIENT X ET Y EN LATITUDE POUR *
C****               CHAQUE POINT D'INTERPOLATION                    *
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
C****  AUTEUR: FABIENNE DUPONT -- POSTE 7251 -- 15/04/1990          *
C****  ------                                                       *
C****                                                               *
C********************************************************************
C****
      PARAMETER (ZEPSI=1.E-5)
C
      DIMENSION KNBLON(0:KNBLAT+1),PELON(0:KNLONX+2,0:KNBLAT+1),
     S          PELAT(KNBLAT),PSLON(KNBSOR),PSLAT(KNBSOR),
     S          KOINO(KNBSOR,4),KOINA(KNBSOR),PZO(KNBSOR,4),PZA(KNBSOR),
     S          PXYLON(KNBSOR,4,2),PXYLAT(KNBSOR,2),
     S          PECSUV(KNLONX,KNBLAT,2),PSCSUV(KNBSOR,2)
C
      LOGICAL LDHEMN,LDHEMS,LDPOLN,LDPOLS
C*
C*    ------------------------------
C*    1. INITIALISATION DE VARIABLES
C*    ------------------------------
C*
      ZPI=2.*ASIN(1.)
      ZPIS2=ZPI/2.
      ZPIS2M=-ZPIS2
      ZPI2=ZPI*2
      ZPI4=ZPI*4
C*
C*    ----------------------------------------------------
C*    2. CONTROLE DES ARGUMENTS D'ENTREE AU SOUS-PROGRAMME
C*    ----------------------------------------------------
C*    2.1 GRILLE DE DEPART
C         - LONGITUDES
C
      ZLONMN=0.-ZEPSI
      ZLONMX=ZPI4+ZEPSI
C
      DO 210 JK=1,KNBLAT
      DO 210 JI=1,KNBLON(JK)
         IF(.NOT.(PELON(JI,JK).LE.ZLONMX.AND.PELON(JI,JK).GE.ZLONMN))
     S   THEN
           WRITE(*,900) JI,PELON(JI,JK),JK,PELAT(JK)
           GOTO 1000
         ENDIF
210   CONTINUE
C
C     - LATITUDES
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
           WRITE(*,901) JK,PELAT(JK)
           GOTO 1000
         ENDIF
211   CONTINUE
C*
C*    2.2 POINTS D'INTERPOLATION
C*        DANS LE CAS DU DOMAINE GLOBAL, ON CONTROLE QUE LES VALEURS
C*        ONT UN SENS.
C*        DANS LE CAS DU DOMAINE LIMITE, ON CONTROLE QUE LES POINTS
C*        SONT BIEN A L'INTERIEUR DU DOMAINE EN LATITUDE.
C*        POUR LA LONGITUDE, UN PREMIER CONTROLE CONSISTE A VERIFIER
C*        QUE LES POINTS SONT BIEN A L'INTERIEUR DU DOMAINE LIMITE
C*        PAR LES LONGITUDES EXTREMES.
C
C         - LONGITUDES
C
      IF(LDHEMN.OR.LDHEMS) THEN
        ZLONMX=ZPI4+ZEPSI
        ZLONMN=0.-ZEPSI
      ELSE
        ZLONMX=0.
        ZLONMN=ZPI4
        DO 220 JK=1,KNBLAT
           ZLONMX=AMAX1(ZLONMX,PELON(KNBLON(JK),JK))
           ZLONMN=AMIN1(ZLONMN,PELON(1,JK))
220     CONTINUE
        ZLONMX=ZLONMX+ZEPSI
        ZLONMN=ZLONMN-ZEPSI
      ENDIF
C
      DO 221 JN=1,KNBSOR
         IF(.NOT.(PSLON(JN).LE.ZLONMX.AND.PSLON(JN).GE.ZLONMN)) THEN
           WRITE(*,902) 'LONGITUDE',JN,PSLON(JN)
           GOTO 1000
         ENDIF
221   CONTINUE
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
      DO 222 JN=1,KNBSOR
         IF(.NOT.(PSLAT(JN).LE.ZLATMX.AND.PSLAT(JN).GE.ZLATMN)) THEN
           WRITE(*,902) 'LATITUDE',JN,PSLAT(JN)
           GOTO 1000
         ENDIF
222   CONTINUE
C*
C*    2.3 ANGLE DE CALAGE (GRILLE D'ENTREE,GRILLE STEREO), PCALST.
C*
      ZVALMN=0.-ZEPSI
      ZVALMX=ZPI2+ZEPSI
C
      IF(.NOT.(PCALST.LE.ZVALMX.AND.PCALST.GE.ZVALMN)) THEN
        WRITE(*,903) PCALST
        GOTO 1000
      ENDIF
C*
C*    ----------------------------------------------------------
C*    3. INITIALISATION DES VARIABLES LOGIQUES LDPOLN ET LDPOLS.
C*    ----------------------------------------------------------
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
C*    ---------------------------------------------------------------
C*    4. ON ETEND LA GRILLE D'ENTREE D'UN PARALLELE AU NORD ET AU SUD
C*       ET D'UNE RANGEE DE LONGITUDE A L'OUEST ET 2 A L'EST (EVENTU-
C*       ELLEMENT VALEURS PERIODIQUES, AFIN D'EVITER DES TESTS DANS
C*       LA SUITE.
C*    ---------------------------------------------------------------
C*
      KNBLON(0)=KNBLON(1)
      KNBLON(KNBLAT+1)=KNBLON(KNBLAT)
C
      DO 40 JI=1,KNBLON(0)
         PELON(JI,0)=PELON(JI,1)
40    CONTINUE
      DO 41 JI=1,KNBLON(KNBLAT+1)
         PELON(JI,KNBLAT+1)=PELON(JI,KNBLAT)
41    CONTINUE
C
CDIR$ IVDEP
      DO 42 JK=0,KNBLAT+1
         PELON(0,JK)=PELON(KNBLON(JK),JK)-ZPI2
         PELON(KNBLON(JK)+1,JK)=PELON(1,JK)+ZPI2
         PELON(KNBLON(JK)+2,JK)=PELON(2,JK)+ZPI2
42    CONTINUE
C*
C*    -----------------------------------------------------------
C*    5. COEFFICIENTS SUIVANT LA LATITUDE.
C*       POUR CHAQUE POINT D'INTERPOLATION, CALCUL DE L'INDICE DE
C*       POSITION DE LA LATITUDE IMMEDIATEMENT AU NORD.
C*       PUIS CALCUL DES ABCISSES X ET Y DES POINTS PAR LESQUELS
C*       PASSE LA CUBIQUE ET ENFIN DE L'ABCISSE Z DU POINT DE
C*       SORTIE.
C*    -----------------------------------------------------------
C*
      DO 5 JN=1,KNBSOR
C
         DO 50 JK=1,KNBLAT
            IF(PSLAT(JN).GT.PELAT(JK)-ZEPSI) THEN
              KOINA(JN)=JK-1
              GOTO 500
            ENDIF
50       CONTINUE
         KOINA(JN)=KNBLAT
500      CONTINUE
         IF(LDPOLN) KOINA(JN)=MAX0(1,KOINA(JN))
C
         IF(KOINA(JN).GE.2.AND.KOINA(JN).LE.KNBLAT-2) THEN
C
           PZA(JN)=(PSLAT(JN)-PELAT(KOINA(JN)-1))/
     S             (PELAT(KOINA(JN))-PELAT(KOINA(JN)-1))
           PXYLAT(JN,1)=(PELAT(KOINA(JN)+1)-PELAT(KOINA(JN)-1))/
     S                  (PELAT(KOINA(JN))-PELAT(KOINA(JN)-1))
           PXYLAT(JN,2)=(PELAT(KOINA(JN)+2)-PELAT(KOINA(JN)-1))/
     S                  (PELAT(KOINA(JN))-PELAT(KOINA(JN)-1))
C
         ELSE
C
           IF (KOINA(JN).EQ.1) THEN
             PZA(JN)=(PELAT(1)-PSLAT(JN))/(PELAT(1)-PELAT(2))
           ELSE IF (KOINA(JN).EQ.0) THEN
             PZA(JN)=(ZPIS2-PSLAT(JN))/(ZPIS2-PELAT(1))
           ELSE IF (KOINA(JN).EQ.(KNBLAT-1)) THEN
             PZA(JN)=(PSLAT(JN)-PELAT(KNBLAT-1))/
     S                (PELAT(KNBLAT)-PELAT(KNBLAT-1))
           ELSE IF (KOINA(JN).EQ.KNBLAT) THEN
             PZA(JN)=(PELAT(KNBLAT)-PSLAT(JN))/
     S                (PELAT(KNBLAT)+ZPIS2)
           ENDIF
           PXYLAT(JN,1)=2.
           PXYLAT(JN,2)=3.
C
         ENDIF
C
5     CONTINUE
C*
C*    -------------------------------------------------------------
C*    6. DANS LE CAS DU DOMAINE LIMITE, ON VERIFIE QUE LA LONGITUDE
C*       DE CHAQUE POINT DE SORTIE EST BIEN COMPRISE ENTRE LES LON-
C*       GITUDES EXTREMES DES 2 PARALLELES QUI L'ENCADRENT.
C*    -------------------------------------------------------------
C*
      IF(.NOT.(LDHEMN.OR.LDHEMS)) THEN
C
      DO 6 JN=1,KNBSOR
C
         ZLONMX=AMIN1(PELON(KNBLON(KOINA(JN)),KOINA(JN)),
     S                PELON(KNBLON(KOINA(JN)+1),KOINA(JN)+1))+ZEPSI
         ZLONMN=AMAX1(PELON(1,KOINA(JN)),PELON(1,KOINA(JN)+1))-ZEPSI
C
         IF(.NOT.(PSLON(JN).GE.ZLONMN.AND.PSLON(JN).LE.ZLONMX)) THEN
           WRITE(*,902) 'LONGITUDE',JN,PSLON(JN)
           GOTO 1000
         ENDIF
C
6     CONTINUE
C
      ENDIF
C*
C*    ------------------------------------------------------------
C*    7. COEFFICIENTS SUIVANT LA LONGITUDE.
C*       POUR CHAQUE POINT D'INTERPOLATION ET POUR LES 4 LATITUDES
C*       QUI L'ENCADRENT, CALCUL DE L'INDICE DE POSITION DE LA
C*       LONGITUDE IMMEDIATEMENT A L'OUEST DU POINT, CALCUL DE
C*       L'ABCISSE Z DU POINT DE SORTIE ET DES ABCISSES X ET Y
C*       DES POINTS PAR LESQUELS PASSE LA CUBIQUE.
C*       LES CUBIQUES SONT EVENTUELLEMENT FICTIVES.
C*    ------------------------------------------------------------
C*
      DO 7 JN=1,KNBSOR
C
         ILATN=MAX0(KOINA(JN)-1,0)
         ILATX=MIN0(KOINA(JN)+2,KNBLAT+1)
         INDI=ILATN-KOINA(JN)+2
         INDF=ILATX-KOINA(JN)+2
C
         JLAT=INDI
         DO 70 JK=ILATN,ILATX
C
            DO 700 JI=1,KNBLON(JK)
               IF(PSLON(JN).LT.PELON(JI,JK)-ZEPSI) THEN
                 IKO=JI-1
                 GOTO 701
               ENDIF
700         CONTINUE
            IKO=KNBLON(JK)
701         IF(IKO.EQ.0) IKO=KNBLON(JK)
C
            PZO(JN,JLAT)=(PSLON(JN)-PELON(IKO,JK))/
     S                   (PELON(IKO+1,JK)-PELON(IKO,JK))
C
            PXYLON(JN,JLAT,1)=(PELON(IKO-1,JK)-PELON(IKO,JK))/
     S                        (PELON(IKO+1,JK)-PELON(IKO,JK))
            PXYLON(JN,JLAT,2)=(PELON(IKO+2,JK)-PELON(IKO,JK))/
     S                        (PELON(IKO+1,JK)-PELON(IKO,JK))
C
            KOINO(JN,JLAT)=IKO
            JLAT=JLAT+1
C
70       CONTINUE
C
CDIR$ IVDEP
         DO 71 I=1,INDI-1
            KOINO(JN,I)=KOINO(JN,INDI)
            PZO(JN,I)=PZO(JN,INDI)
            PXYLON(JN,I,1)=PXYLON(JN,INDI,1)
            PXYLON(JN,I,2)=PXYLON(JN,INDI,2)
71       CONTINUE
CDIR$ IVDEP
         DO 72 I=INDF+1,4
            KOINO(JN,I)=KOINO(JN,INDF)
            PZO(JN,I)=PZO(JN,INDF)
            PXYLON(JN,I,1)=PXYLON(JN,INDF,1)
            PXYLON(JN,I,2)=PXYLON(JN,INDF,2)
72       CONTINUE
C
7     CONTINUE
C*
C*    -----------------------------------------------------------------
C*    8. CALCUL DES LIGNES TRIGONOMETRIQUES UTILES POUR LES INTER-
C*       POLATIONS DE CHAMPS VECTORIELS.
C*    ------------------------------------------------------------
C        8.1 RELATIVES A LA GRILLE D'ENTREE DANS PECSUV.
C            PECSUV(JI,JK,1): COS(LAMBDA(JI,JK)-PCALST)
C            PECSUV(JI,JK,2): SIN(LAMBDA(JI,JK)-PCALST)
C
      DO 81 JK=1,KNBLAT
      DO 81 JI=1,KNBLON(JK)
         PECSUV(JI,JK,1)=COS(PELON(JI,JK)-PCALST)
         PECSUV(JI,JK,2)=SIN(PELON(JI,JK)-PCALST)
81    CONTINUE
C
C        8.2 RELATIVES AUX POINTS D'INTERPOLATION DANS PSCSUV.
C            PSCSUV(I,1): COS(LAMBDA(I)-PCALST)
C            PSCSUV(I,2): SIN(LAMBDA(I)-PCALST)
C
      DO 82 JN=1,KNBSOR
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
82    CONTINUE
C*
C*    -----------------------------------------------------------------
C*    9. FORMATS
C*    ----------
C*
900   FORMAT(2X,'*** VALEUR DE LA LONGITUDE NO ',I3,' HORS BORNES ( ',
     SF10.2,' ) POUR LA LATITUDE NO ',I3,' ( ',F10.2,' ).')
901   FORMAT(2X,'*** VALEUR DE LA LATITUDE NO ',I3,' HORS BORNES ( ',
     SF10.2,' ).')
902   FORMAT(2X,'*** VALEUR DE LA ',A9,' DU POINT D''INTERPOLATION NO ',
     SI3,' HORS DOMAINE OU HORS BORNES. ( ',F10.2,' ) ***')
903   FORMAT(2X,'*** VALEUR DE L''ANGLE DE CALAGE (GRILLE D''ENTREE,',
     S' GRILLE STEREO) HORS BORNES. ( ',F10.2,' ) ***')
C
C
1000  RETURN
      END
