      SUBROUTINE WPRVA4(KNLONX,KNBLON,KNBLAT,PELON,PELAT,LDHEMN,LDHEMS,
     S                  LMASK,PEMASK,PMPOLN,PMPOLS,KNBSOR,PSLON,PSLAT,
     S                  PSMASK,PCALST,KOIN,PXY,LDPOLN,LDPOLS,PXYMAS,
     S                  PECSUV,PSCSUV)
C****
C********************************************************************
C****                                                               *
C****   WPRVA4 : SOUS-PROGRAMME DE PREPARATION DE CONSTANTES        *
C****            UTILES POUR L'INTERPOLATION DE CHAMPS PAR          *
C****            LA METHODE BILINEAIRE A PARTIR D'UNE GRILLE        *
C****            COMPTANT UN NOMBRE DE POINTS VARIABLE PAR          *
C****            PARALLELE.                                         *
C****            SUIVANT OPTION, L'INTERPOLATION PEUT PRENDRE       *
C****            EN COMPTE L'INDICATEUR TERRE/MER OU NON.           *
C****                                                               *
C****   OBJET: ON CALCULE ICI DES COEFFICIENTS DEPENDANT UNIQUE-    *
C****   -----  MENT DE LA GRILLE D'ENTREE ET DE LA POSITION DES     *
C****          POINTS DE SORTIE PAR RAPPORT A CELLE-CI.             *
C****                                                               *
C****   INTERFACE: CALL WPRVA4(KNLONX,KNBLON,KNBLAT,PELON,PELAT,    *
C****   ---------  LDHEMN,LDHEMS,LMASK,PEMASK,KNBSOR,PSLON,PSLAT,   *
C****              PSMASK,PCALST,KOIN,PXY,LDPOLN,LDPOLS,PXYMAS,     *
C****              PECSUV,PSCSUV)                                   *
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
C****               TABLEAU (KNLONX+1,0:KNBLAT+1).                  *
C****               ELLES SONT DONNEES DANS LE SENS CROISSANT       *
C****               D'OUEST EN EST, EN RD, ET COMPRISES ENTRE       *
C****               0 ET 4*PI. ELLE SONT DANS LA PARTIE DU          *
C****               TABLEAU (1:KNLONX,1:KNBLAT).                    *
C****       PELAT:  LISTE DES LATITUDES DE LA GRILLE DE DEPART.     *
C****               DONNEES EN RD DU NORD AU SUD. INTERVALLE        *
C****               [ PI/2 ; -PI/2 ].                               *
C****       LDHEMN: VARIABLE LOGIQUE A VRAI SI LE DOMAINE DE DEPART *
C****               CONTIENT L'HEMISPHERE NORD.                     *
C****       LDHEMS: VARIABLE LOGIQUE A VRAI SI LE DOMAINE DE DEPART *
C****               CONTIENT L'HEMISPHERE SUD.                      *
C****       LMASK:  VARIABLE LOGIQUE A VRAI S'IL EST NECESSAIRE DE  *
C****               CALCULER LES POIDS POUR INTERPOLER DES CHAMPS   *
C****               DEPENDANT DU MASQUE TERRE/MER.                  *
C****       PEMASK: MASQUE TERRE/MER POUR LA GRILLE D'ENTREE.       *
C****               TABLEAU (KNLONX+1,0:KNBLAT+1).                  *
C****       PMPOLN: INDICATEUR TERRE/MER POUR LE POLE NORD DE LA    *
C****               GRILLE D'ENTREE. (VAUT 1. POUR TERRE ET 0.      *
C****               POUR MER).                                      *
C****               EST NECESSAIRE SI LMASK EST A VRAI ET SI L'H.N. *
C****               FAIT PARTIE DE LA GRILLE D'ENTREE A L'EXCLUSION *
C****               DU POLE NORD.                                   *
C****       PMPOLS: INDICATEUR TERRE/MER POUR LE POLE SUD DE LA     *
C****               GRILLE D'ENTREE. MEMES CONDITIONS QUE PMPOLN    *
C****               APPLIQUEES AU SUD.                              *
C****       KNBSOR: NOMBRE DE POINTS D'INTERPOLATION.               *
C****       PSLON:  LISTE DES LONGITUDES DES POINTS D'INTERPOLA-    *
C****               TION ([ 0 ; 4*PI ]).                            *
C****       PSLAT:  LISTE DES LATITUDES DES POINTS D'INTERPOLATION. *
C****               ([ -PI/2 ; PI/2])                               *
C****       PSMASK: MASQUE TERRE/MER POUR LES POINTS DE SORTIE.     *
C****               TABLEAU (KNBSOR).                               *
C****       PCALST: ANGLE DE CALAGE ENTRE LA GRILLE D'ENTREE ET LA  *
C****               GRILLE DE PROJECTION STEREOGRAPHIQUE ASSOCIEE.  *
C****               ([ 0 ; 2*PI ]). PARAMETRE UTILE POUR LES INTER- *
C****               POLATIONS DE CHAMPS VECTORIELS.                 *
C****                                                               *
C****     SORTIE:                                                   *
C****       KOIN:   TABLEAU CONTENANT POUR CHAQUE POINT D'INTERPO-  *
C****               LATION LE NUMERO DE LA LATITUDE IMMEDIATEMENT   *
C****               AU NORD ET DE LA LONGITUDE IMMEDIATEMENT A L'   *
C****               OUEST POUR LES 2 PARALLELES QUI L'ENCADRENT.    *
C****               TABLEAU (KNBSOR,3).                             *
C****       PXY:    TABLEAU CONTENANT LE POIDS ASSOCIE A CHACUN DES *
C****               4 POINTS SELECTIONNES POUR INTERPOLER EN UN     *
C****               POINT DE SORTIE DONNE, DANS LE CAS OU LE CHAMP  *
C****               EST INDEPENDANT DU MASQUE TERRE/MER.            *
C****               TABLEAU (KNBSOR,4).                             *
C****       LDPOLN: VARIABLE LOGIQUE A VRAI SI LA GRILLE DE DEPART  *
C****               A UNE LATITUDE AU POLE NORD.                    *
C****       LDPOLS: ID POUR LE POLE SUD.                            *
C****       PXYMAS: TABLEAU CONTENANT LE POIDS ASSOCIE A CHACUN DES *
C****               4 POINTS SELECTIONNES POUR INTERPOLER EN UN     *
C****               POINT DE SORTIE DONNE, DANS LE CAS OU LE CHAMP  *
C****               DEPENDANT DU MASQUE TERRE/MER.                  *
C****               TABLEAU (KNBSOR,4).                             *
C****       PECSUV: LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE-PCALST POUR CHAQUE POINT DE LA GRILLE *
C****               D'ENTREE. TABLEAU(KNLONX,KNBLAT,2).             *
C****       PSCSUV: LIGNES TRIGONOMETRIQUES (COS,SIN) DE L'ANGLE    *
C****               LONGITUDE-PCALST POUR CHAQUE POINT DE SORTIE.   *
C****                                                               *
C****       KNBLON, PELON, PELAT, PEMASK, PSMASK SONT AUSSI DES     *
C****       ARGUMENTS DE SORTIE.                                    *
C****                                                               *
C****  METHODE: CONTROLE DES DONNEES D'ENTREE PUIS APPLICATION DES  *
C****  -------  FORMULES.                                           *
C****                                                               *
C****  REFERENCES EXTERNES: AUCUNE.                                 *
C****  -------------------                                          *
C****                                                               *
C****  AUTEUR: FABIENNE DUPONT -- POSTE 7251 -- 15/06/1990          *
C****  ------                                                       *
C****                                                               *
C********************************************************************
C****
      PARAMETER (ZEPSI=1.E-5)
C
      DIMENSION KNBLON(0:KNBLAT+1),PELON(KNLONX+1,0:KNBLAT+1),
     S          PELAT(0:KNBLAT+1),PSLON(KNBSOR),PSLAT(KNBSOR),
     S          KOIN(KNBSOR,3),PXY(KNBSOR,4),PXYMAS(KNBSOR,4),
     S          PECSUV(KNLONX,KNBLAT,2),PSCSUV(KNBSOR,2),
     S          PEMASK(KNLONX+1,0:KNBLAT+1),PSMASK(KNBSOR)
C
      LOGICAL LDHEMN,LDHEMS,LMASK,LDPOLN,LDPOLS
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
C*        DANS LE CAS D'UN DOMAINE HEMISPHERIQUE, ON VERIFIE QU'ON NE
C*        DEPASSE PAS LA LATITUDE LA PLUS AU SUD POUR L'H.N. OU LA
C*        LATITUDE LA PLUS AU NORD POUR L'H.S..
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
C*    3. INITIALISATION DES VARIABLES LOGIQUES LDPOLN ET LDPOLS
C*       ET EXTENSION DE LA GRILLE D'ENTREE SUIVANT LES CAS.
C*    ----------------------------------------------------------
C*       LDPOLN, RESPECTIVEMENT LDPOLS, EST A .TRUE. SI LE POLE NORD,
C*       RESPECTIVEMENT LE POLE SUD, EST UNE LATITUDE DE LA GRILLE DE
C*       DEPART.
C*
      ILATN=1
      LDPOLN=.FALSE.
      IF(LDHEMN) THEN
C
        IF(PELAT(1).GT.(ZPIS2-ZEPSI)) THEN
          LDPOLN=.TRUE.
        ELSE
          ILATN=0
          KNBLON(0)=KNBLON(1)
          PELAT(0)=ZPIS2
          DO 30 JI=1,KNBLON(0)
             PELON(JI,0)=PELON(JI,1)
30        CONTINUE
          IF (LMASK) THEN
            IF(PMPOLN.NE.0..AND.PMPOLN.NE.1.) THEN
              WRITE(*,904) 'POLE N',PMPOLN
              GOTO 1000
            ENDIF
            DO 33 JI=1,KNBLON(0)
               PEMASK(JI,0)=PMPOLN
33          CONTINUE
          ENDIF
        ENDIF
C
      ENDIF
C
      ILATX=KNBLAT
      LDPOLS=.FALSE.
      IF(LDHEMS) THEN
C
        IF(PELAT(KNBLAT).LT.(ZPIS2M+ZEPSI)) THEN
          LDPOLS=.TRUE.
        ELSE
          ILATX=KNBLAT+1
          KNBLON(KNBLAT+1)=KNBLON(KNBLAT)
          PELAT(KNBLAT+1)=ZPIS2M
          DO 31 JI=1,KNBLON(KNBLAT+1)
             PELON(JI,KNBLAT+1)=PELON(JI,KNBLAT)
31        CONTINUE
          IF (LMASK) THEN
            IF(PMPOLS.NE.0..AND.PMPOLS.NE.1.) THEN
              WRITE(*,904) 'POLE S',PMPOLS
              GOTO 1000
            ENDIF
            DO 34 JI=1,KNBLON(KNBLAT+1)
               PEMASK(JI,KNBLAT+1)=PMPOLS
34          CONTINUE
          ENDIF
        ENDIF
C
      ENDIF
C
      IF(LDHEMN.OR.LDHEMS) THEN
C
CDIR$ IVDEP
      DO 32 JK=ILATN,ILATX
         PELON(KNBLON(JK)+1,JK)=PELON(1,JK)+ZPI2
32    CONTINUE
C
      ENDIF
C*
C*    -----------------------------------------------------------
C*    4. COEFFICIENTS SUIVANT LA LATITUDE.
C*       POUR CHAQUE POINT D'INTERPOLATION, CALCUL DE L'INDICE DE
C*       POSITION DE LA LATITUDE IMMEDIATEMENT AU NORD.
C*       PUIS CALCUL DE L'ABCISSE DU POINT DE SORTIE SUIVANT LA
C*       LATITUDE. ON LA STOCKE DANS PXYMAS(JN,1).
C*    -----------------------------------------------------------
C*
      DO 4 JN=1,KNBSOR
C
         DO 40 JK=1,KNBLAT
            IF(PSLAT(JN).GT.PELAT(JK)-ZEPSI) THEN
              KOIN(JN,1)=JK-1
              GOTO 400
            ENDIF
40       CONTINUE
         KOIN(JN,1)=KNBLAT
400      CONTINUE
         IF(LDPOLN) KOIN(JN,1)=MAX0(1,KOIN(JN,1))
C
         PXYMAS(JN,1)=(PSLAT(JN)-PELAT(KOIN(JN,1)))/
     S                (PELAT(KOIN(JN,1)+1)-PELAT(KOIN(JN,1)))
C
4     CONTINUE
C*
C*    -------------------------------------------------------------
C*    5. DANS LE CAS DU DOMAINE LIMITE, ON VERIFIE QUE LA LONGITUDE
C*       DE CHAQUE POINT DE SORTIE EST BIEN COMPRISE ENTRE LES LON-
C*       GITUDES EXTREMES DES 2 PARALLELES QUI L'ENCADRENT.
C*    -------------------------------------------------------------
C*
      IF(.NOT.(LDHEMN.OR.LDHEMS)) THEN
C
      DO 5 JN=1,KNBSOR
C
         ZLONMX=AMIN1(PELON(KNBLON(KOIN(JN,1)),KOIN(JN,1)),
     S                PELON(KNBLON(KOIN(JN,1)+1),KOIN(JN,1)+1))+ZEPSI
         ZLONMN=AMAX1(PELON(1,KOIN(JN,1)),PELON(1,KOIN(JN,1)+1))-ZEPSI
C
         IF(.NOT.(PSLON(JN).GE.ZLONMN.AND.PSLON(JN).LE.ZLONMX)) THEN
           WRITE(*,902) 'LONGITUDE',JN,PSLON(JN)
           GOTO 1000
         ENDIF
C
5     CONTINUE
C
      ENDIF
C*
C*    ------------------------------------------------------------
C*    6. COEFFICIENTS SUIVANT LA LONGITUDE.
C*       POUR CHAQUE POINT D'INTERPOLATION ET POUR LES 2 LATITUDES
C*       QUI L'ENCADRENT, CALCUL DE L'INDICE DE POSITION DE LA
C*       LONGITUDE IMMEDIATEMENT A L'OUEST DU POINT ET DE L'ABSCIS-
C*       SE DU POINT DE SORTIE. ON LES STOCKE DANS PXYMAS(JN,2) ET
C*       PXYMAS(JN,3).
C*    ------------------------------------------------------------
C*
      DO 6 JN=1,KNBSOR
C
         ILATN=KOIN(JN,1)
         ILATX=KOIN(JN,1)+1
C
         DO 60 JK=ILATN,ILATX
C
            DO 600 JI=1,KNBLON(JK)
               IF(PSLON(JN).LT.PELON(JI,JK)-ZEPSI) THEN
                 IKO=JI-1
                 GOTO 601
               ENDIF
600         CONTINUE
            IKO=KNBLON(JK)
601         IF(IKO.EQ.0) IKO=KNBLON(JK)
C
            PXYMAS(JN,JK-ILATN+2)=(PSLON(JN)-PELON(IKO,JK))/
     S                            (PELON(IKO+1,JK)-PELON(IKO,JK))
C
            KOIN(JN,JK-ILATN+2)=IKO
C
60       CONTINUE
C
6     CONTINUE
C*
C*    ------------------------------------------------------------
C*    7. CALCUL DES POIDS ASSOCIES A CHACUN DES 4 POINTS ENCADRANT
C*       CHAQUE POINT DE SORTIE A PARTIR DES ABSCISSES EN LAT-LON
C*       STOCKEES DANS PXY.
C*    ------------------------------------------------------------
C*
      DO 7 JN=1,KNBSOR
C
         PXY(JN,4)=PXYMAS(JN,1)*(1.-PXYMAS(JN,3))
         PXY(JN,3)=PXYMAS(JN,1)*PXYMAS(JN,3)
         PXY(JN,2)=(1.-PXYMAS(JN,1))*PXYMAS(JN,2)
         PXY(JN,1)=(1.-PXYMAS(JN,1))*(1.-PXYMAS(JN,2))
C
7     CONTINUE
C*
C*    -----------------------------------------------------------------
C*    8. DANS LE CAS OU LMASK EST A VRAI, CALCUL DES POIDS NECESSAIRES
C*       POUR INTERPOLER UN CHAMP EN TENANT COMPTE DU MASQUE TERRE/MER:
C*       POUR UN POINT DE SORTIE DONNE, ON N'UTILISE PARMI LES 4 POINTS
C*       SELECTIONNES QUE CEUX QUI SONT DE LA MEME NATURE QUE CE POINT.
C*    -----------------------------------------------------------------
C*
      IF (LMASK) THEN
C
      DO 8 JN=1,KNBSOR
C
         PA=1.-ABS(PEMASK(KOIN(JN,2),KOIN(JN,1))-PSMASK(JN))+ZEPSI
         PB=1.-ABS(PEMASK(KOIN(JN,2)+1,KOIN(JN,1))-PSMASK(JN))+ZEPSI
         PAB=(1.-PXYMAS(JN,2))*PA+PXYMAS(JN,2)*PB
C
         PC=1.-ABS(PEMASK(KOIN(JN,3)+1,KOIN(JN,1)+1)-PSMASK(JN))+ZEPSI
         PD=1.-ABS(PEMASK(KOIN(JN,3),KOIN(JN,1)+1)-PSMASK(JN))+ZEPSI
         PCD=(1.-PXYMAS(JN,3))*PD+PXYMAS(JN,3)*PC
C
         PE=AMAX1(PA,PB)
         PF=AMAX1(PC,PD)
C
         PEF=(1.-PXYMAS(JN,1))*PE+PXYMAS(JN,1)*PF
C
         PXYMAS(JN,1)=PXY(JN,1)*PA*PE/PAB/PEF
         PXYMAS(JN,2)=PXY(JN,2)*PB*PE/PAB/PEF
         PXYMAS(JN,3)=PXY(JN,3)*PC*PF/PCD/PEF
         PXYMAS(JN,4)=PXY(JN,4)*PD*PF/PCD/PEF
C
8     CONTINUE
C
      ENDIF
C*
C*    ------------------------------------------------------------
C*    9. CALCUL DES LIGNES TRIGONOMETRIQUES UTILES POUR LES INTER-
C*       POLATIONS DE CHAMPS VECTORIELS.
C*    ------------------------------------------------------------
C        9.1 RELATIVES A LA GRILLE D'ENTREE DANS PECSUV.
C            PECSUV(JI,JK,1): COS(LAMBDA(JI,JK)-PCALST)
C            PECSUV(JI,JK,2): SIN(LAMBDA(JI,JK)-PCALST)
C
      DO 91 JK=1,KNBLAT
      DO 91 JI=1,KNBLON(JK)
         PECSUV(JI,JK,1)=COS(PELON(JI,JK)-PCALST)
         PECSUV(JI,JK,2)=SIN(PELON(JI,JK)-PCALST)
91    CONTINUE
C
C        9.2 RELATIVES AUX POINTS D'INTERPOLATION DANS PSCSUV.
C            PSCSUV(I,1): COS(LAMBDA(I)-PCALST)
C            PSCSUV(I,2): SIN(LAMBDA(I)-PCALST)
C
      DO 92 JN=1,KNBSOR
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
92    CONTINUE
C*
C*    -----------------------------------------------------------------
C*    10. FORMATS
C*    -----------
C*
900   FORMAT(2X,'*** VALEUR DE LA LONGITUDE NO ',I3,' HORS BORNES ( ',
     SF10.2,' ) POUR LA LATITUDE NO ',I3,' ( ',F10.2,' ).')
901   FORMAT(2X,'*** VALEUR DE LA LATITUDE NO ',I3,' HORS BORNES ( ',
     SF10.2,' ).')
902   FORMAT(2X,'*** VALEUR DE LA ',A9,' DU POINT D''INTERPOLATION NO ',
     SI3,' HORS DOMAINE OU HORS BORNES. ( ',F10.2,' ) ***')
903   FORMAT(2X,'*** VALEUR DE L''ANGLE DE CALAGE (GRILLE D''ENTREE,',
     S' GRILLE STEREO) HORS BORNES. ( ',F10.2,' ) ***')
904   FORMAT(2X,'*** VALEUR DE L''INDICATEUR TERRE/MER DU ',A6,
     S' ABERRANTE : ',F10.2,' ***')
C
C
1000  RETURN
      END
