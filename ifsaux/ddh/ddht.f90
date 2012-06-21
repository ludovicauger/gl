#ifdef VPP
@OPTIONS NODOUBLE
#endif

      ! --------------------------------------------------------------
      !
      ! Conseils a l'utilisateur:
      !
      ! 1. VOUS COMPILEZ LES ENTIERS EN 32 BITS:
      ! Utilisez alors les routines
      ! - ecartds: Ecart en secondes entre deux dates
      ! - ecartdj: Ecart en jours entre deux dates
      ! - dapluss: Date dans n secondes
      ! - daplusj: Date dans n jours
      ! - qqmmaa: Conversion d'un entier type AAAAQQMM vers une date en clair
      ! - ijoursem: Jour de la semaine de la date d'entree.
      ! Ces routines sont compatibles avec des entiers 32 bits.
      ! En effet elles appelent les routines citees ci-dessous, mais avec
      ! les parametres subsequents assurant que seuls des entiers
      ! representables en 32 bits y soient utilises.
      !
      ! 2. VOUS COMPILEZ LES ENTIERS EN 64 BITS:
      ! Vous pouvez alors utiliser toutes les routines ci-dessus
      ! plus les suivantes, qui traitent des formats de dates
      ! en entree/sortie en JOURS, HEURES, MINUTES ou SECONDES:
      ! - ecartd: Ecart entre deux dates
      ! - gregod: Conversion Date > Ecart par rapport a une date fixe
      ! - gregoi: Conversion Ecart par rapport a une date fixe > Date
      ! - daplus: Quelle sera la date dans n jours (ou heures, etc...)?
      !
      ! --------------------------------------------------------------
      SUBROUTINE ECARTDS(CD1,CD2,KEC)
      ! --------------------------------------------------------------
      ! **** *ecartds* Ecart en secondes entre deux dates.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   97-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! cd1 date de depart au format 'AAAAMMQQHHNNSS'.
      ! cd2 date d'arrivee au format 'AAAAMMQQHHNNSS'.
      ! En sortie:
      ! kec: nombre de secondes entre les deux dates.
      ! --------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! Cette routine est utilisable avec des entiers 32 bits,
      ! si l'ecart entre les deux dates est inferieur a 2**31 secondes,
      ! soit 68 ans!...
      !
      ! Au-dela de cette duree, les entiers doivent etre 64 bits.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      CHARACTER*(*) CD1,CD2
      !
      ! -------------------------------------------------
      ! On lit les dates sur des entiers.
      ! -------------------------------------------------
      !
      READ(CD1,FMT='(i8,3i2)') IAMQ1,IH1,IM1,IS1
      READ(CD2,FMT='(i8,3i2)') IAMQ2,IH2,IM2,IS2
      !
      ! -------------------------------------------------
      ! Ecart entre les deux dates au jour pres.
      ! -------------------------------------------------
      !
      CALL ECARTD(IAMQ1,IAMQ2,1,KECQ)
      !
      ! -------------------------------------------------
      ! Ecart en secondes.
      ! -------------------------------------------------
      !
      KEC=KECQ*86400+(IH2-IH1)*3600+(IM2-IM1)*60+IS2-IS1
      END
      SUBROUTINE ECARTDJ(K1,K2,KEC)
      ! --------------------------------------------------------------
      ! **** *ecartdj* Ecart en jours entre deux dates.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   97-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! k1 date de depart au format AAAAMMQQ.
      ! k2 date d'arrivee au format AAAAMMQQ.
      ! En sortie:
      ! kec: nombre de jours entre les deux dates.
      ! --------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! Cette routine est utilisable avec des entiers 32 bits,
      ! si l'ecart entre les deux dates est inferieur a 2**31 jours,
      ! soit 5879489 ans!...
      !
      ! Au-dela de cette duree, les entiers doivent etre 64 bits.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      !
      ! -------------------------------------------------
      ! Ecart entre les deux dates au jour pres.
      ! -------------------------------------------------
      !
      CALL ECARTD(K1,K2,1,KEC)
      END
      SUBROUTINE DAPLUSS(CD1,KEC,CD2)
      ! --------------------------------------------------------------
      ! **** *dapluss* Date dans n secondes.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   97-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! cd1 date de depart au format 'AAAAMMQQHHNNSS'.
      ! kec nombre de secondes ecoulees.
      ! En sortie:
      ! cd2 date d'arrivee au format 'AAAAMMQQHHNNSS'.
      ! --------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! Cette routine est utilisable avec des entiers 32 bits,
      ! si l'ecart entre les deux dates est inferieur a 2**31 secondes,
      ! soit 68 ans!...
      !
      ! Au-dela de cette duree, les entiers doivent etre 64 bits.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      CHARACTER*(*) CD1,CD2
      !
      ! -------------------------------------------------
      ! On lit les dates sur des entiers.
      ! -------------------------------------------------
      !
      READ(CD1,FMT='(i8,3i2)') IAMQ1,IH1,IM1,IS1
      !
      ! -------------------------------------------------
      ! Calculs d'ecarts et de leur partition
      ! en multiples de 86400 et sous-multiples.
      ! -------------------------------------------------
      !
      ! Ligne suivante: nombre de secondes ecoulees depuis cd1 0h.
      ISEC=IH1*3600+IM1*60+IS1
      ! Ligne suivante: nombre de secondes entre cd1 0h et cd2.
      IDELTA=KEC+ISEC
      ! Ligne suivante: nombre de secondes entre cd2 0h et cd2.
      IRESTE=IVMOD(IDELTA,86400)
      ! Ligne suivante: nombre de jours entre cd1 0h et cd2 0h.
      IECJOURS=(IDELTA-IRESTE)/86400
      !
      ! -------------------------------------------------
      ! Date d'arrivee au jour pres.
      ! -------------------------------------------------
      !
      CALL DAPLUS(IAMQ1,1,IECJOURS,IAMQ2)
      !
      ! -------------------------------------------------
      ! Date finale a la seconde pres.
      ! -------------------------------------------------
      !
      IH2=IRESTE/3600
      IRESTE=IRESTE-3600*IH2
      IM2=IRESTE/60
      IRESTE=IRESTE-60*IM2
      IS2=IRESTE
      WRITE(CD2,FMT='(i8,3i2.2)') IAMQ2,IH2,IM2,IS2
      END
      SUBROUTINE DAPLUSJ(K1,KEC,K2)
      ! --------------------------------------------------------------
      ! **** *daplusj* Date dans n jours.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   97-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! k1 date de depart au format AAAAMMQQ.
      ! kec nombre de secondes ecoulees.
      ! En sortie:
      ! k2 date d'arrivee au format AAAAMMQQ.
      ! --------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! PRECISION:
      ! Cette routine est utilisable avec des entiers 32 bits ou 64 bits.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      !
      ! -------------------------------------------------
      ! Date d'arrivee au jour pres.
      ! -------------------------------------------------
      !
      CALL DAPLUS(K1,1,KEC,K2)
      END
      SUBROUTINE QQMMAA(KDATD,CDRESD)
      ! --------------------------------------------------------------------------
      ! **** *QQMMAA *  - Conversion d'un entier type AAAAQQMM vers une date en clair.
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 92-05-27, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      CHARACTER*(*) CDRESD
      CHARACTER*03 CLJOUR
      IQQ=MOD(KDATD,100)
      ILOC=KDATD/100
      IMM=MOD(ILOC,100)
      IAN=ILOC/100
      CALL GREGOD(KDATD,1,IGRE)
      IGRE=MOD(IGRE,7)
      IF(IGRE.EQ.0) THEN
        CLJOUR='Lun'
      ELSEIF(IGRE.EQ.1) THEN
        CLJOUR='Mar'
      ELSEIF(IGRE.EQ.2) THEN
        CLJOUR='Mer'
      ELSEIF(IGRE.EQ.3) THEN
        CLJOUR='Jeu'
      ELSEIF(IGRE.EQ.4) THEN
        CLJOUR='Ven'
      ELSEIF(IGRE.EQ.5) THEN
        CLJOUR='Sam'
      ELSEIF(IGRE.EQ.6) THEN
        CLJOUR='Dim'
      ENDIF
      WRITE(CDRESD,FMT='(a3,a1,i2,a1,i2.2,a1,i4.4)') &
      CLJOUR,' ',IQQ,'.',IMM,'.',IAN
      END
      SUBROUTINE ECARTD(KDAT1,KDAT2,KOPT,KGRE)
      ! --------------------------------------------------------------------------
      ! **** *ECART* Ecart entre deux dates.
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 97-01-09, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree: kopt option de precision sur les dates:
      ! 1 : au jour pres
      ! 2 : a l'heure pres
      ! 3 : a la minute pres
      ! 4 : a la seconde pres
      ! - si kopt=1 : kdat au format AAAAMMQQ
      ! - si kopt=2 : kdat au format AAAAMMQQHH
      ! - si kopt=3 : kdat au format AAAAMMQQHHMM
      ! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
      ! kdat1 et kdat2 dates au format ci-dessus.
      ! En sortie:
      ! - si kopt=1 : kgre nombre de jours    entre kdat1 et kdat2
      ! - si kopt=2 : kgre nombre d'heures    entre kdat1 et kdat2
      ! - si kopt=3 : kgre nombre de minutes  entre kdat1 et kdat2
      ! - si kopt=4 : kgre nombre de secondes entre kdat1 et kdat2
      ! --------------------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! 1. Vous compilez les entiers sur 32 bits:
      ! Vous devez alors vous limiter a kopt <= 2.
      ! L'ecart entre les deux dates doit etre inferieur a
      ! - 2**31 heures si kopt=2
      ! - 2**31 jours si kopt=1
      ! 2. Vous compilez les entiers sur 64 bits:
      ! Vous pouvez utiliser toutes les valeurs de kopt.
      ! L'ecart entre les deux dates doit etre inferieur a
      ! - 2**63 secondes si kopt=4
      ! - 2**63 minutes si kopt=3
      ! - 2**63 heures si kopt=2
      ! - 2**63 jours si kopt=1
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      CALL GREGOD(KDAT1,KOPT,IGRE1)
      CALL GREGOD(KDAT2,KOPT,IGRE2)
      KGRE=IGRE2-IGRE1
      END
      SUBROUTINE GREGOD(KDAT,KOPT,KGRE)
      ! --------------------------------------------------------------------------
      ! **** *GREGOD *  - Conversion Date > Ecart par rapport a une date fixe.
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 92-05-27, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree: kopt option de precision sur les dates:
      ! 1 : au jour pres
      ! 2 : a l'heure pres
      ! 3 : a la minute pres
      ! 4 : a la seconde pres
      ! - si kopt=1 : kdat au format AAAAMMQQ
      ! - si kopt=2 : kdat au format AAAAMMQQHH
      ! - si kopt=3 : kdat au format AAAAMMQQHHMM
      ! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
      ! En sortie:
      ! - si kopt=1 : kgre nombre de jours    entre 19000101       et kdat
      ! - si kopt=2 : kgre nombre d'heures    entre 1900010100     et kdat
      ! - si kopt=3 : kgre nombre de minutes  entre 190001010000   et kdat
      ! - si kopt=4 : kgre nombre de secondes entre 19000101000000 et kdat
      ! --------------------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! 1. Vous compilez les entiers sur 32 bits:
      ! Vous devez alors vous limiter a kopt <= 2.
      ! 2. Vous compilez les entiers sur 64 bits:
      ! Vous pouvez utiliser toutes les valeurs de kopt.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      INTEGER IDEBM(12)
      DATA IDEBM/0,31,59,90,120,151,181,212,243,273,304,334/
      !
      ! --------------------------------------------------------------------------
      ! **      1. Calcul du nb de jours separant ki2 du 1er janv 1900
      !
      ! *       1.1 Extraction des quantieme, mois et annee
      IF(KOPT.EQ.1) THEN
        ! Date de type AAAAMMQQ
        ICONV=1
        IFRJOUR=0
        II=KDAT
      ELSEIF(KOPT.EQ.2) THEN
        ! Date de type AAAAMMQQHH
        ICONV=24
        IFRJOUR=MOD(KDAT,100)
        II=KDAT/100
      ELSEIF(KOPT.EQ.3) THEN
        ! Date de type AAAAMMQQHHMM
        ICONV=1440
        IFRJOUR=MOD(KDAT,100)
        II=KDAT/100
        IFRJOUR=IFRJOUR+MOD(II,100)*60
        II=II/100
      ELSEIF(KOPT.EQ.4) THEN
        ! Date de type AAAAMMQQHHMMSS
        ICONV=86400
        IFRJOUR=MOD(KDAT,100)
        II=KDAT/100
        IFRJOUR=IFRJOUR+MOD(II,100)*60
        II=II/100
        IFRJOUR=IFRJOUR+MOD(II,100)*3600
        II=II/100
      ELSE
        ! Cas d'entree erronee de l'utilisateur.
        PRINT*,'GREGODR/ERREUR: argument kopt errone!...'
        PRINT*,' '
        STOP 1
      ENDIF
      IQQ=II-(II/100)*100
      IN=(II-IQQ)/100
      IMM=IN-(IN/100)*100
      IAAAA=(IN-IMM)/100
      ! *       1.2 L'annee est-elle bissextile?
      ! Une annee est bissextile ssi elle est
      ! (mult de 4 et non mult de 100) ou (mult de 400)
      IAAAA=IAAAA
      IA400=400*(IAAAA/400)
      IA100=100*(IAAAA/100)
      IA4=4*(IAAAA/4)
      IF((IAAAA.EQ.IA400).OR.((IAAAA.EQ.IA4).AND.(IAAAA.NE.IA100))) &
      THEN
        IBISSEXT=1
      ELSE
        IBISSEXT=0
      ENDIF
      IF ((IBISSEXT.EQ.1).AND.(IMM.GT.2)) THEN
        IJOURP=1
      ELSE
        IJOURP=0
      ENDIF
      ! *       1.3 Nombre de jours ecoules depuis le 1er janv
      IF(IMM.GT.12) THEN
        PRINT*,'GREGODR/ERREUR: mois errone.'
        STOP 1
      ENDIF
      IN2=IDEBM(IMM)+IJOURP+IQQ-1
      ! *       1.4 Calcul du nb de jours separant les 1er janvier de ii et 1900
      I0=1900
      IN2=IN2+365*(IAAAA-I0)+INT((IAAAA-1)/4)-INT((I0-1)/4) &
      -INT((IAAAA-1)/100)+INT((I0-1)/100) &
      +INT((IAAAA-1)/400)-INT((I0-1)/400)
      ! --------------------------------------------------------------------------
      ! **      2. Calcul du nb de jours separant ii1 du 1er janv 1900
      !
      ! *       2.1 Extraction des quantieme, mois et annee
      II1=19000101
      II=II1
      IQQ=II-(II/100)*100
      IN=(II-IQQ)/100
      IMM=IN-(IN/100)*100
      IAAAA=(IN-IMM)/100
      ! *       2.2 L'annee est-elle bissextile?
      ! Une annee est bissextile ssi elle est
      ! (mult de 4 et non mult de 100) ou (mult de 400)
      IAAAA=IAAAA
      IA400=400*(IAAAA/400)
      IA100=100*(IAAAA/100)
      IA4=4*(IAAAA/4)
      IF((IAAAA.EQ.IA400).OR.((IAAAA.EQ.IA4).AND.(IAAAA.NE.IA100))) &
      THEN
        IBISSEXT=1
      ELSE
        IBISSEXT=0
      ENDIF
      IF ((IBISSEXT.EQ.1).AND.(IMM.GT.2)) THEN
        IJOURP=1
      ELSE
        IJOURP=0
      ENDIF
      ! *       2.3 Nombre de jours ecoules depuis le 1er janv
      IN1=IDEBM(IMM)+IJOURP+IQQ-1
      ! *       2.4 Calcul du nb de jours separant les 1er janvier de ii et 1900
      I0=1900
      IN1=IN1+365*(IAAAA-I0)+INT((IAAAA-1)/4)-INT((I0-1)/4) &
      -INT((IAAAA-1)/100)+INT((I0-1)/100) &
      +INT((IAAAA-1)/400)-INT((I0-1)/400)
      ! --------------------------------------------------------------------------
      ! **      3. Difference in2-in1
      KGRE=(IN2-IN1)*ICONV+IFRJOUR
      END
      SUBROUTINE GREGOI(KGRE,KOPT,KDAT)
      ! --------------------------------------------------------------------------
      ! **** *GREGOI *  - Conversion Ecart par rapport a une date fixe > Date.
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 92-05-27, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree: kopt option de precision sur les dates:
      ! 1 : au jour pres
      ! 2 : a l'heure pres
      ! 3 : a la minute pres
      ! 4 : a la seconde pres
      ! - si kopt=1 : kgre nombre de jours    entre 19000101       et kdat
      ! - si kopt=2 : kgre nombre d'heures    entre 1900010100     et kdat
      ! - si kopt=3 : kgre nombre de minutes  entre 190001010000   et kdat
      ! - si kopt=4 : kgre nombre de secondes entre 19000101000000 et kdat
      ! En sortie:
      ! - si kopt=1 : kdat au format AAAAMMQQ
      ! - si kopt=2 : kdat au format AAAAMMQQHH
      ! - si kopt=3 : kdat au format AAAAMMQQHHMM
      ! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
      ! --------------------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! 1. Vous compilez les entiers sur 32 bits:
      ! Vous devez alors vous limiter a kopt <= 2.
      ! 2. Vous compilez les entiers sur 64 bits:
      ! Vous pouvez utiliser toutes les valeurs de kopt.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      INTEGER IJOURS(12)
      DATA IJOURS/31,28,31,30,31,30,31,31,30,31,30,31/
      ! --------------------------------------------------------------------------
      ! **   On determine la date approximative d'arrivee en annees decimales
      !
      IF(KOPT.EQ.1) THEN
        ! Date de type AAAAMMQQ
        ICONV=1
      ELSEIF(KOPT.EQ.2) THEN
        ! Date de type AAAAMMQQHH
        ICONV=24
      ELSEIF(KOPT.EQ.3) THEN
        ! Date de type AAAAMMQQHHMM
        ICONV=1440
      ELSEIF(KOPT.EQ.4) THEN
        ! Date de type AAAAMMQQHHMMSS
        ICONV=86400
      ELSE
        ! Cas d'entree erronee de l'utilisateur.
        PRINT*,'GREGOI/ERREUR: argument kopt errone!...'
        PRINT*,' '
        STOP 1
      ENDIF
      ZARRDEC=1900.+(FLOAT(KGRE)/ICONV-5.)/365.2425
      ! --------------------------------------------------------------------------
      ! **   On determine la date en clair ii2p associee a la date decimale
      !
      IAAAA=NINT(ZARRDEC-.5)
      ZARRDEC=12.*(ZARRDEC-IAAAA)
      IMM=NINT(ZARRDEC-.5)+1
      ZARRDEC=28.*(ZARRDEC-IMM+1)
      IQQ=NINT(ZARRDEC-.5)+1
      II2P=IQQ+IMM*100+IAAAA*10000
      ! --------------------------------------------------------------------------
      ! **   On calcule le nombre de jours separant 19000101 de ii2p
      !
      CALL GREGOD(II2P,1,IGII2P)
      IMOD=MOD(KGRE,ICONV)
      IF(IMOD.LT.0) IMOD=IMOD+ICONV
      IEC=(KGRE-IMOD)/ICONV-IGII2P
      ! --------------------------------------------------------------------------
      ! **   On avance de iec jours par rapport a ii2p
      !
      ! *       L'annee est-elle bissextile?
      ! Une annee est bissextile ssi elle est
      ! (mult de 4 et non mult de 100) ou (mult de 400)
      IAAAA=IAAAA
      IA400=400*(IAAAA/400)
      IA100=100*(IAAAA/100)
      IA4=4*(IAAAA/4)
      IF((IAAAA.EQ.IA400).OR.((IAAAA.EQ.IA4).AND.(IAAAA.NE.IA100))) &
      THEN
        IBISSEXT=1
      ELSE
        IBISSEXT=0
      ENDIF
      ! Si oui, 29 jours en fevrier
      IF(IBISSEXT.EQ.1) IJOURS(2)=29
      ! *       Boucle sur les jours
      DO IECI=1,IEC
        IQQ=IQQ+1
        IF(IQQ.GT.IJOURS(IMM)) THEN
          IQQ=1
          IMM=IMM+1
        ENDIF
        IF(IMM.GT.12) THEN
          IMM=1
          IAAAA=IAAAA+1
        ENDIF
      ENDDO
      ! --------------------------------------------------------------------------
      ! **   On met en forme la date finale
      !
      IDAT=IQQ+IMM*100+IAAAA*10000
      IF(KOPT.EQ.2) THEN
        IMOD=MOD(KGRE,ICONV)
        IF(IMOD.LT.0) IMOD=IMOD+ICONV
        IDAT=IDAT*100+IMOD
      ELSEIF(KOPT.EQ.3) THEN
        IMOD=MOD(KGRE,ICONV)
        IF(IMOD.LT.0) IMOD=IMOD+ICONV
        IDAT=IDAT*100+IMOD/60
        IMOD=MOD(IMOD,60)
        IDAT=IDAT*100+IMOD
      ELSEIF(KOPT.EQ.4) THEN
        IMOD=MOD(KGRE,ICONV)
        IF(IMOD.LT.0) IMOD=IMOD+ICONV
        IDAT=IDAT*100+IMOD/3600
        IMOD=MOD(IMOD,3600)
        IDAT=IDAT*100+IMOD/60
        IMOD=MOD(IMOD,60)
        IDAT=IDAT*100+IMOD
      ENDIF
      KDAT=IDAT
      END
      SUBROUTINE DAPLUS(KDAT1,KOPT,KDELT,KDAT2)
      ! --------------------------------------------------------------------------
      ! **** *DAPLUS* Quelle sera la date dans n jours (ou heures, etc...)?
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 94-10-31, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree:
      ! kdat1
      ! kopt option de precision sur les dates:
      ! 1 : au jour pres
      ! 2 : a l'heure pres
      ! 3 : a la minute pres
      ! 4 : a la seconde pres
      ! - si kopt=1 : kdat au format AAAAMMQQ
      ! - si kopt=2 : kdat au format AAAAMMQQHH
      ! - si kopt=3 : kdat au format AAAAMMQQHHMM
      ! - si kopt=4 : kdat au format AAAAMMQQHHMMSS
      ! (cf. GREGOD).
      ! kdelt duree a ajouter a kdat1, unite: celle imposee par kopt.
      ! En sortie:
      ! kdat2 date finale.
      !
      ! --------------------------------------------------------------------------
      ! Exemple: call DAPLUS(19940503,1,456,ires) fournira
      ! dans ires la date au format AAAAMMQQ situee 456 jours apres
      ! le 3 mai 1994.
      ! --------------------------------------------------------------------------
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      ! ATTENTION A LA PRECISION:
      ! 1. Vous compilez les entiers sur 32 bits:
      ! Vous devez alors vous limiter a kopt <= 2.
      ! 2. Vous compilez les entiers sur 64 bits:
      ! Vous pouvez utiliser toutes les valeurs de kopt.
      ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      CALL GREGOD(KDAT1,KOPT,IGRE)
      IGRE=IGRE+KDELT
      CALL GREGOI(IGRE,KOPT,KDAT2)
      END
      FUNCTION IJOURSEM(KDAT)
      ! --------------------------------------------------------------------------
      ! **** *IJOURSEM* Jour de la semaine de la date d'entree.
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 94-10-31, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree:
      ! kdat1 au format AAAAMMQQ
      ! En sortie:
      ! ijour=0 si dimanche, 1 lundi, ..., 6 samedi.
      ! --------------------------------------------------------------------------
      CALL GREGOD(KDAT,1,IGRE)
      ! Ligne suivante: cette date etait un dimanche.
      IDATDIM=19941030
      CALL GREGOD(IDATDIM,1,IGREDIM)
      IECART=IGRE-IGREDIM
      IJOURSEM=IVMOD(IECART,7)
      END
      FUNCTION IVMOD(K1,K2)
      ! --------------------------------------------------------------------------
      ! **** *IVMOD* vraie fonction modulo (periodique sur les entiers relatifs).
      ! --------------------------------------------------------------------------
      ! Auteur:
      ! -------
      ! 94-10-31, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      ! En entree:
      ! k1 entier quelconque, k2 entier positif.
      ! En sortie:
      ! k2 modulo k1, avec une sortie positive et periodique sur les entiers
      ! relatifs. La fonction mod du fortran ne verifie en effet
      ! aucune de ces deux proprietes.
      ! --------------------------------------------------------------------------
      ITMP=MOD(K1,K2)
      IF(ITMP.LT.0) ITMP=ITMP+K2
      IVMOD=ITMP
      END
      SUBROUTINE RECH(CD1,KDEB1,KFIN1,CD2,KDEB2,KFIN2,KREP)
      ! --------------------------------------------------------------------------
      ! **** *rech*  - Recherche de la chaine cd1 dans la chaine cd2.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Methode:
      ! --------
      ! Auteur:  J.M.Piriou
      ! -------
      ! Original : 91-11
      ! ----------
      ! Modifications:
      ! --------------------------------------------------------------------------
      ! En entree
      ! cd1(kdeb1:kfin1): chaine-occurrence a chercher.
      ! cd2(kdeb2:kfin2): chaine dans laquelle chercher.
      ! En sortie
      ! krep: 0 si chaine non trouvee, sinon position de debut de cd1 dans cd
      ! Si cd1 est presente plusieurs fois dans cd2, la position
      ! de la premiere est retournee.
      ! --------------------------------------------------------------------------
      CHARACTER*(*) CD1
      CHARACTER*(*) CD2
      IL1=KFIN1-KDEB1+1
      IL2=KFIN2-KDEB2+1
      KREP=0
      IF(IL1.GT.IL2) THEN
      ELSE
        IDELTA=IL2-IL1
        DO JC=0,IDELTA
          IF(CD1(KDEB1:KFIN1).EQ.CD2(KDEB2+JC:KDEB2+JC+IL1-1)) THEN
            KREP=KDEB2+JC
            GOTO 200
          ENDIF
        ENDDO
  200   CONTINUE
      ENDIF
      END
      SUBROUTINE CASC(CDOP,KCRIM,CDMOT,KMOT)
      ! --------------------------------------------------------------------------
      ! **** *CASC*  - Cassure d'une chaine en ses differents mots.
      ! --------------------------------------------------------------------------
      ! Auteur:  J.M.Piriou
      ! -------
      ! Modifications.
      ! --------------
      ! Original : 93-06
      ! --------------------------------------------------------------------------
      ! En entree: cdop chaine a casser.
      ! kcrim critere de mot:
      ! 1 si mot=suite continue de "non (blancs ou tabulations)".
      ! 2 si mot=suite continue de "a-z,A-Z,0-9,.,_".
      ! 3 si mot=suite continue de "0-9,E,e,+,-,.".
      ! 4 si mot=suite continue de "a-z,A-Z,0-9".
      ! 5 si mot=suite continue de "a-z,A-Z,0-9,_,-".
      ! 6 si mot=suite continue de "non (- ou . ou blancs ou tabulations)".
      ! 7 si mot=suite continue de "non .".
      ! 8 si mot=suite continue de "0-9".
      !
      ! En sortie: kmot nombre de mots trouves sur cdop.
      ! cdmot tableau contenant ces mots.
      ! --------------------------------------------------------------------------
      CHARACTER*(*) CDOP
      CHARACTER*(*) CDMOT(180)
      CHARACTER*01 CL1
      LOGICAL LLLET
      KMOT=0
      IPRESMOT=0
      IC=LEN(CDOP)
      DO JC=1,IC
        CL1=CDOP(JC:JC)
        IASC=ICHAR(CL1)
        !
        ! lllet: vrai si le caractère est
        ! une lettre ASCII accentuée.
        !
        LLLET=.FALSE.
        IF(IASC.GE.192.AND.IASC.LE.198) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.EQ.199) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.200.AND.IASC.LE.203) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.204.AND.IASC.LE.207) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.210.AND.IASC.LE.214) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.217.AND.IASC.LE.220) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.221.AND.IASC.LE.221) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.224.AND.IASC.LE.229) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.231.AND.IASC.LE.231) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.232.AND.IASC.LE.235) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.236.AND.IASC.LE.239) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.242.AND.IASC.LE.246) THEN
          LLLET=.TRUE.
        ELSEIF(IASC.GE.249.AND.IASC.LE.252) THEN
          LLLET=.TRUE.
        ENDIF
        IF(KCRIM.EQ.1) THEN
          IF(CL1.NE.' '.AND.CL1.NE.'	') THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.2) THEN
          IF((CL1.GE.'a'.AND.CL1.LE.'z') &
          .OR.(CL1.GE.'A'.AND.CL1.LE.'Z') &
          .OR.(CL1.GE.'0'.AND.CL1.LE.'9') &
          .OR.CL1.EQ.'_' &
          .OR.CL1.EQ.'.'.OR.LLLET) THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.3) THEN
          IF(CL1.EQ.'E'.OR.CL1.EQ.'e') THEN
            IF(JC.EQ.1.OR.JC.EQ.IC) THEN
              !
              ! On est en présence d'un "E" en début
              ! ou en fin de ligne. Ce mot n'est pas un
              ! nombre valide.
              !
              IMOT=0
            ELSE
              !
              ! On est en présence d'un "E"
              ! à l'intérieur de la ligne.
              ! Ce "E" sera celui d'une exponentiation
              ! ssi le caractère qui le précède est
              ! un chiffre et que le suivant est un chiffre
              ! ou un signe.
              !
              IF((CDOP(JC-1:JC-1).GE.'0'.AND.CDOP(JC-1:JC-1).LE.'9'). &
              AND.(CDOP(JC+1:JC+1).EQ.'+'.OR.CDOP(JC+1:JC+1).EQ.'-')) THEN
                IMOT=1
              ELSE
                IMOT=0
              ENDIF
            ENDIF
          ELSEIF(CL1.EQ.'+'.OR.CL1.EQ.'-') THEN
            IF(JC.EQ.1) THEN
              !
              ! On est en présence d'un signe en début
              ! de ligne.
              !
              IMOT=0
              IF(IC.EQ.1) THEN
                !
                ! La ligne a un seul caractère, ce signe!...
                !
                IMOT=0
              ELSE
                !
                ! Le caractère suivant doit être
                ! un chiffre ou séparateur décimal.
                !
                IF((CDOP(2:2).GE.'0'.AND.CDOP(2:2).LE.'9').OR.CDOP(2:2) &
                .EQ.'.') THEN
                  IMOT=1
                ELSE
                  IMOT=0
                ENDIF
              ENDIF
            ELSEIF(JC.EQ.IC) THEN
              !
              ! On est en présence d'un signe en fin
              ! de ligne.
              !
              IMOT=0
            ELSE
              !
              ! On est en présence d'un signe à l'intérieur de la ligne.
              ! Le caractère suivant doit être
              ! un chiffre ou séparateur décimal.
              !
              IF((CDOP(JC+1:JC+1).GE.'0'.AND.CDOP(JC+1:JC+1).LE.'9').OR &
              .CDOP(JC+1:JC+1).EQ.'.') THEN
                IMOT=1
              ELSE
                IMOT=0
              ENDIF
            ENDIF
          ELSEIF(CL1.GE.'0'.AND.CL1.LE.'9') THEN
            IMOT=1
          ELSEIF(CL1.EQ.'.') THEN
            IF(JC.EQ.1) THEN
              !
              ! On est en présence d'un point en début
              ! de ligne.
              ! Le caractère suivant doit être
              ! un chiffre.
              !
              IF(CDOP(2:2).GE.'0'.AND.CDOP(2:2).LE.'9') THEN
                IMOT=1
              ELSE
                IMOT=0
              ENDIF
            ELSEIF(JC.EQ.IC) THEN
              !
              ! On est en présence d'un point en fin
              ! de ligne.
              IMOT=0
            ELSE
              !
              ! On est en présence d'un point à l'intérieur de la ligne.
              ! Le caractère suivant doit être
              ! un chiffre.
              !
              IF(CDOP(JC+1:JC+1).GE.'0'.AND.CDOP(JC+1:JC+1).LE.'9') THEN
                IMOT=1
              ELSE
                IMOT=0
              ENDIF
            ENDIF
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.4) THEN
          IF((CL1.GE.'a'.AND.CL1.LE.'z') &
          .OR.(CL1.GE.'A'.AND.CL1.LE.'Z') &
          .OR.(CL1.GE.'0'.AND.CL1.LE.'9') &
          .OR.LLLET) THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.5) THEN
          IF((CL1.GE.'a'.AND.CL1.LE.'z') &
          .OR.(CL1.GE.'A'.AND.CL1.LE.'Z') &
          .OR.(CL1.GE.'0'.AND.CL1.LE.'9') &
          .OR.CL1.EQ.'_' &
          .OR.CL1.EQ.'-' &
          .OR.LLLET) THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.6) THEN
          IF(CL1.NE.' '.AND.CL1.NE.'	'.AND.CL1.NE.'-'.AND.CL1.NE.'.') &
          THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.7) THEN
          IF(CL1.NE.'.') THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSEIF(KCRIM.EQ.8) THEN
          IF(CL1.GE.'0'.AND.CL1.LE.'9') THEN
            IMOT=1
          ELSE
            IMOT=0
          ENDIF
        ELSE
          PRINT*,'CASC/ERREUR: option kcrim=',KCRIM,' non reconnue!...'
          STOP 1
        ENDIF
        IF(IMOT.EQ.0.AND.IPRESMOT.EQ.0) THEN
          !
          ! Le caractère courant est hors d'un mot, le précédent aussi.
          !
        ELSEIF(IMOT.EQ.0) THEN
          !
          ! Le caractère courant est hors d'un mot, le précédent était dedans.
          !
          KMOT=KMOT+1
          CDMOT(KMOT)=CDOP(IPRESMOT:JC-1)
          IPRESMOT=0
        ELSEIF(IPRESMOT.EQ.0) THEN
          !
          ! Le caractère courant est dans un mot, le précédent était en dehors.
          !
          IPRESMOT=JC
        ENDIF
        IF(JC.EQ.IC.AND.IMOT.NE.0) THEN
          !
          ! Le dernier caractère de la ligne est dans un mot.
          !
          KMOT=KMOT+1
          CDMOT(KMOT)=CDOP(IPRESMOT:JC)
        ENDIF
      ENDDO
      END
      SUBROUTINE POSIT(CDMOT,KLMOT,KMOT,CDC,KDEBMOT,KFINMOT,LDREEL)
      ! --------------------------------------------------------------
      ! **** *POSIT* Position des différents mots dans la chaîne principale.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   97-08, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! cdmot: mots de la chaîne cdc.
      ! klmot: dimension physique de cdmot, kdebmot, kfinmot.
      ! kmot: nombre de mots dans la chaîne cdc.
      ! cdc: chaîne principale, chaîne de laquelle les mots ont été extraits.
      ! En sortie:
      ! kdebmot: kdebmot(jmot) contient la position dans cdc (en caractères depuis la gauche) du début du mot numéro jmot.
      ! kfinmot: kfinmot(jmot) contient la position dans cdc (en caractères depuis la gauche) de la fin du mot numéro jmot.
      ! --------------------------------------------------------------
      IMPLICIT CHARACTER*80 (C)
      IMPLICIT LOGICAL (L)
      CHARACTER*(*) CDMOT(KLMOT)
      CHARACTER*(*) CDC
      INTEGER KDEBMOT(KLMOT)
      INTEGER KFINMOT(KLMOT)
      LOGICAL LDREEL(KLMOT)
      ! Ligne suivante: position de début de recherche pour la fonction "index".
      IDEBRECH=1
      DO JMOT=1,KMOT
        !
        ! Longueur du mot jmot de la ligne.
        !
        CALL LONC(CDMOT(JMOT),ILMOT)
        !
        ! On recherche le mot jmot dans la ligne cdc.
        !
        IPOS=INDEX(CDC(IDEBRECH:),CDMOT(JMOT)(1:ILMOT))
        KDEBMOT(JMOT)=IPOS+IDEBRECH-1
        KFINMOT(JMOT)=IPOS+IDEBRECH-1+ILMOT-1
        !
        ! On recherche un point décimal
        ! afin de savoir si on est en présence
        ! d'un réel ou d'un entier.
        !
        IPOS=INDEX(CDC(KDEBMOT(JMOT):KFINMOT(JMOT)),'.')
        IF(IPOS.EQ.0) THEN
          !
          ! Pas de point décimal. Le nombre est un entier.
          !
          LDREEL(JMOT)=.FALSE.
        ELSE
          !
          ! Point décimal. Le nombre est un réel.
          !
          LDREEL(JMOT)=.TRUE.
        ENDIF
        IDEBRECH=KDEBMOT(JMOT)+ILMOT
      ENDDO
      END
      PROGRAM DDHT
      ! --------------------------------------------------------------------------
      ! **** *DDHT   * DDH-Transformations: utilitaires de somme, difference, etc.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 92-03-01, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
      ! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
      ! 96-02-14, J.M. Piriou: implémentation de la séparation
      ! en termes principal et complémentaire.
      ! 97-02-10, J.M. Piriou: implémentation de la fonctionnalité calculatrice
      ! dirigée par le fichier-liste.
      ! --------------------------------------------------------------------------
      !
      ! Dimensions maximales des donnees de fichiers de DDH.
      !
      ! Ligne suivante: nombre maximal de niveaux de variables.
      PARAMETER(JPLEV=50)
      ! Ligne suivante: nombre maximal de niveaux de flux.
      PARAMETER(JPLEV2=JPLEV+1)
      ! Ligne suivante: nombre maximal de domaines.
      PARAMETER(JPDOM=420)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFP.
      PARAMETER(JPNOMCT=300)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFI.
      PARAMETER(JPNOMCL=JPDOM*JPNOMCT)
      ! Ligne suivante: nombre max. d'arguments sur la ligne de commande.
      PARAMETER(JPARG=80)
      ! Ligne suivante: dimension maxi du tableau unidim. total.
      PARAMETER(JPPROD=JPLEV2*JPDOM)
      ! Ligne suivante: longueur des articles de documentation des domaines.
      PARAMETER(JPDOC=11)
      ! Ligne suivante: longueur maxi d'un tableau de champs sol.
      PARAMETER(JPSOL=50)
      ! Ligne suivante: longueur maxi d'un tableau unidim. de champs so
      PARAMETER(JPSOLT=JPSOL*JPDOM)
      IMPLICIT CHARACTER*240 (C)
      IMPLICIT LOGICAL (L)
      ! ----------------------------------------------------------------------
      ! cgconf: configuration de DDHT.
      ! lgrens: renseignements sur output standard.
      ! cgnfe1: nom du fichier d'entree 1.
      ! cgnfe2: nom du fichier d'entree 2.
      ! cgnfso: nom du fichier de sortie.
      ! cgnflc: nom du fichier-liste des champs a traiter.
      ! lgdebu: option debugging.
      ! lgfilaf: liste des articles ecrits sur le fichier de sortie.
      ! ----------------------------------------------------------------------
      COMMON/DDTENT/CGCONF,LGRENS,CGNFE1,CGNFSO,CGNFE2,CGNFLC, &
      LGDEBU,LGFILAF
      CHARACTER*240 CLARG(JPARG)
      CHARACTER *80 CLLISCT(JPNOMCT)
      CHARACTER *80 CLMOT(60)
      CHARACTER *03 CLCONVS
      !
      ! Ligne suivante: documentation sur les dates.
      INTEGER IDATEF1(11)
      INTEGER IDATEF2(11)
      INTEGER IDATEF3(11)
      !
      ! Ligne suivante: documentation sur les dimensions des champs diag.
      INTEGER IDOCFI1(15)
      INTEGER IDOCFI2(15)
      INTEGER IDOCFI3(15)
      !
      ! Ligne suivante: domaine a extraire (option -cEXTRAIT_DOMAIN).
      INTEGER IDOMA(JPDOM)
      !
      ! Ligne suivante: documentation sur les domaines.
      REAL ZDOCD1(JPDOC,JPDOM)
      ! Ligne suivante: documentation sur les domaines.
      REAL ZDOCD2(JPDOC,JPDOM)
      ! Ligne suivante: documentation sur les domaines.
      REAL ZDOCD3(JPDOC,JPDOM)
      ! Ligne suivante: documentation sur les domaines: pour lfalec.
      REAL ZDOCD(JPDOC)
      !
      ! Ligne suivante: donnees du fichier d'entree 1.
      REAL ZPROD1(JPPROD)
      ! Ligne suivante: donnees du fichier d'entree 2.
      REAL ZPROD2(JPPROD)
      ! Ligne suivante: donnees du fichier de sortie 3.
      REAL ZPROD3(JPPROD)
      ! Ligne suivante: tendance cumulee (cas separ_pr_compl).
      REAL ZCUMT(JPPROD)
      ! Ligne suivante: calculatrice: pile X.
      REAL ZCALCX(JPPROD)
      ! Ligne suivante: calculatrice: pile Y.
      REAL ZCALCY(JPPROD)
      ! Ligne suivante: calculatrice: pile Z.
      REAL ZCALCZ(JPPROD)
      ! Ligne suivante: calculatrice: pile T.
      REAL ZCALCT(JPPROD)
      ! Ligne suivante: calculatrice: pile U.
      REAL ZCALCU(JPPROD)
      ! Ligne suivante: calculatrice: pile V.
      REAL ZCALCV(JPPROD)
      ! Ligne suivante: VPP0.
      REAL ZPRE0(JPPROD)
      ! Ligne suivante: VPP1.
      REAL ZPRE1(JPPROD)
      ! Ligne suivante: PPP.
      REAL ZPREC(JPPROD)
      !
      ! Initialisation.
      !
      DO JDOM=1,JPDOM
        IDOMA(JDOM)=0
      ENDDO
      !
      ! **   Initialisation par defaut des variables d'entree.
      !
      CGCONF='DIFFE_EXP_REFE'
      CGNFE1='ddh1'
      CGNFE2='ddh2'
      CGNFLC='lc'
      CGNFSO='DDHT.lfa'
      LGRENS=.TRUE.
      LGDEBU=.FALSE.
      CLCONVS='NON'
      ! Ligne suivante: vrai si tous les champs du fichier d'entrée à traiter.
      LLTOUS=.TRUE.
      ! Ligne suivante: vrai si premier mot de la liste des opérations "calculatrice" rencontré.
      LLPREMR=.TRUE.
      ! Ligne suivante: liste des domaines (resp niveaux) a extraire (option -cEXTRAIT_DOMAIN (resp -cEXTRAIT_NIVEAUX)).
      CLLISDE='1,2,4'
      !
      ! Obtention des parametres d'entree par ligne de commande.
      !
      IERR=0
      DO JARG=1,JPARG
        CLARG(JARG)=' '
        CALL GETARG(JARG,CLARG(JARG))
        CALL LONC(CLARG(JARG),ILARG)
        IF(CLARG(JARG)(1:1).NE.' ') THEN
          ! L'argument numero jarg est non vide.
          IF(CLARG(JARG)(1:2).EQ.'-c') THEN
            CLLOC=CLARG(JARG)(3:)
            CALL LONC(CLLOC,ILLOC)
            IF(CLLOC(1:ILLOC).EQ.'SOMME_PONDEREE') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'SOMME_CONTIGUE') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'DIFFE_EXP_REFE') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'DIFFE_EC2_EC1') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'DIFFE_PONDEREE') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'DIFFE_COORD') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'SEPAR_PR_COMPL') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'MOY_VERTIC') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'MOY_HORIZ') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'EXTRAIT_DOMAIN') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'EXTRAIT_NIVEAUX') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'CALC') THEN
            ELSE
              IERR=1
              PRINT*,'DDHT/ERREUR: argument -c errone!...'
            ENDIF
            CGCONF=CLLOC
          ELSEIF(CLARG(JARG)(1:2).EQ.'-1') THEN
            CGNFE1=CLARG(JARG)(3:)
          ELSEIF(CLARG(JARG)(1:2).EQ.'-2') THEN
            CGNFE2=CLARG(JARG)(3:)
          ELSEIF(CLARG(JARG)(1:2).EQ.'-l') THEN
            LLTOUS=.FALSE.
            CGNFLC=CLARG(JARG)(3:)
          ELSEIF(CLARG(JARG)(1:2).EQ.'-L') THEN
            CLLOC=CLARG(JARG)(3:)
            CALL LONC(CLLOC,ILLOC)
            IF(CLLOC(1:ILLOC).EQ.'TOUS') THEN
              LLTOUS=.TRUE.
            ELSEIF(CLLOC(1:ILLOC).EQ.'PAR_FICHIER') THEN
              LLTOUS=.FALSE.
            ELSE
              IERR=1
              PRINT*,'DDHT/ERREUR: argument -L errone!...'
            ENDIF
          ELSEIF(CLARG(JARG)(1:2).EQ.'-E') THEN
            CLLISDE=CLARG(JARG)(3:)
          ELSEIF(CLARG(JARG)(1:2).EQ.'-s') THEN
            CGNFSO=CLARG(JARG)(3:)
          ELSEIF(CLARG(JARG)(1:2).EQ.'-r') THEN
            CLLOC=CLARG(JARG)(3:)
            CALL LONC(CLLOC,ILLOC)
            IF(CLLOC(1:ILLOC).EQ.'OUI') THEN
              LGRENS=.TRUE.
            ELSEIF(CLLOC(1:ILLOC).EQ.'NON') THEN
              LGRENS=.FALSE.
            ELSE
              IERR=1
              PRINT*,'DDHT/ERREUR: argument -r errone!...'
            ENDIF
          ELSEIF(CLARG(JARG)(1:2).EQ.'-S') THEN
            CLLOC=CLARG(JARG)(3:)
            CALL LONC(CLLOC,ILLOC)
            IF(CLLOC(1:ILLOC).EQ.'OUI') THEN
            ELSEIF(CLLOC(1:ILLOC).EQ.'NON') THEN
            ELSE
              IERR=1
              PRINT*,'DDHT/ERREUR: argument -S errone!...'
            ENDIF
            CLCONVS=CLLOC
          ELSEIF(CLARG(JARG)(1:2).EQ.'-d') THEN
            CLLOC=CLARG(JARG)(3:)
            CALL LONC(CLLOC,ILLOC)
            IF(CLLOC(1:ILLOC).EQ.'OUI') THEN
              LGDEBU=.TRUE.
            ELSEIF(CLLOC(1:ILLOC).EQ.'NON') THEN
              LGDEBU=.FALSE.
            ELSE
              IERR=1
              PRINT*,'DDHT/ERREUR: argument -d errone!...'
            ENDIF
          ELSE
            IERR=1
            PRINT*,'DDHT/ERREUR: argument d''entree ' &
            ,CLARG(JARG)(1:ILARG),' errone!...'
          ENDIF
        ENDIF
      ENDDO
      IF(CLARG(1)(1:1).EQ.' '.OR.IERR.EQ.1) THEN
        ! L'utilisateur n'a tape aucun argument.
        PRINT*,' '
        PRINT*,'Transformation de fichiers de DDH.'
        PRINT* &
        ,'Permet de calculer les somme ou difference de deux fichiers de DDH,'
        PRINT*,'effectuer des moyennes verticale ou horizontale,'
        PRINT*,'extraire des domaines ou niveaux,'
        PRINT*,'ou additionner n termes d''un bilan.'
        PRINT* &
        ,'Les fichiers d''entrée et de sortie sont des fichiers de DDH.'
        PRINT*,' '
        PRINT*,'Utilisation: ddht -c -1 -2 -l -S -s -r -d'
        PRINT*,' '
        PRINT*,'avec'
        PRINT*,'  -c configuration (SOMME_PONDEREE, SOMME_CONTIGUE,'
        PRINT*,'                    DIFFE_EXP_REFE, DIFFE_EC2_EC1'
        PRINT*,'                    DIFFE_PONDEREE, DIFFE_COORD,'
        PRINT*,'                    SEPAR_PR_COMPL, MOY_VERTIC,'
        PRINT*,'                    MOY_HORIZ, EXTRAIT_DOMAIN,'
        PRINT*,'                    EXTRAIT_NIVEAUX, CALC).'
        PRINT*,'     Defaut: DIFFE_EXP_REFE.'
        PRINT* &
        ,'     Les différences effectuent fichier 2 moins fichier 1,'
        PRINT*,'     au sens des arguments ci-dessous.'
        PRINT*,'  -1 fichier d''entree 1.'
        PRINT*,'     Defaut: ddh1.'
        PRINT*,'  -2 fichier d''entree 2.'
        PRINT*,'     Defaut: ddh2.'
        PRINT*,'  -L liste des champs a traiter (TOUS, PAR_FICHIER).'
        PRINT* &
        ,'     TOUS: tous les champs du fichier d''entree seront traites.'
        PRINT* &
        ,'       En ce cas l''option -S est inutile: elle est forcée à OUI.'
        PRINT* &
        ,'     PAR_FICHIER: les champs dont la liste est dans le fichier'
        PRINT*,'       de nom fourni par -l ci-dessous seront traites.'
        PRINT*,'     Defaut: TOUS.'
        PRINT*,'  -l fichier-liste des champs a traiter'
        PRINT*,'     dans le cas -LPAR_FICHIER,'
        PRINT* &
        ,'     ou liste des operations a effectuer dans le cas -cCALC.'
        PRINT*,'     Defaut: lc.'
        PRINT*,'     Les articles (VPP0, VPP1, PPP, VEP0, VEP1) '
        PRINT*,'     seront traites quelle que soit la liste d''entree.'
        PRINT*,'  -S traitement des champs sol (OUI, NON).'
        PRINT*,'     Defaut: NON.'
        PRINT*,'  -E dans le cas des options -cEXTRAIT_DOMAIN'
        PRINT* &
        ,'     ou -cEXTRAIT_NIVEAUX, liste des domaines ou niveaux a extraire.'
        PRINT* &
        ,'     On entre les niveaux ou domaines sous la forme 1,2,4'
        PRINT*,'     pour avoir les domaines 1, 2 et 4,'
        PRINT*,'     ou 7-11 pour avoir les domaines 7 a 11.'
        PRINT*,'     Defaut: 1,2,4.'
        PRINT*,'  -s fichier de sortie.'
        PRINT*,'     Defaut: DDHT.lfa.'
        PRINT*,'  -r renseignements en clair (OUI, NON).'
        PRINT*,'     Defaut: OUI.'
        PRINT*,'  -d mode debug (OUI, NON).'
        PRINT*,'     Defaut: NON.'
        PRINT*,'Exemples:'
        PRINT*,'	ddht -cMOY_HORIZ -1monfic -sficsor -llc2 -rOUI.'
        PRINT*,'	ddht -cEXTRAIT_DOMAIN -1f1 -sresul -E5,6,7.'
        PRINT*,'	ddht -cCALC -1f1 -sresul -lliste_des_oper.'
        PRINT*,'------------------------------------------------------'
        STOP 1
        ! cgconf='SEPAR_PR_COMPL'
        ! cgnfe1='DZ.lfa'
        ! cgnfe2='ddh2'
        ! cgnflc='lc'
        ! cgnfso='DDHT.lfa'
        ! lgrens=.true.
        ! lgdebu=.false.
        ! clconvs='NON'
        ! cllisde='1,2,4' ! liste des domaines (resp niveaux) a extraire (option -cEXTRAIT_DOMAIN (resp -cEXTRAIT_NIVEAUX)).
      ENDIF
      LGRENS=LGRENS.OR.LGDEBU
      !
      ! **   Impression des valeurs de namelist.
      !
      CALL LONC(CGCONF,ILCONF)
      IF(LGRENS) THEN
        PRINT*, '----------------------'
        PRINT*, '------DDHT------------'
        PRINT*, '----------------------'
        PRINT*, 'CGCONF   =',CGCONF(1:ILCONF)
        PRINT*, 'LGRENS   =',LGRENS
        PRINT*, 'LGDEBU   =',LGDEBU
        PRINT*, 'CGNFE1   =',CGNFE1(1:INDEX(CGNFE1,' ')-1)
        PRINT*, 'CGNFE2   =',CGNFE2(1:INDEX(CGNFE2,' ')-1)
        PRINT*, 'CGNFLC   =',CGNFLC(1:INDEX(CGNFLC,' ')-1)
        PRINT*, 'CGNFSO   =',CGNFSO(1:INDEX(CGNFSO,' ')-1)
      ENDIF
      IF(CLLOC(1:ILLOC).EQ.'CALC') THEN
        !
        ! Calculatrice.
        ! Mise à zéro de la pile de calcul.
        !
        IDIM=0
        DO JPROD=1,JPPROD
          ZCALCX(JPROD)=0.
          ZCALCY(JPROD)=0.
          ZCALCZ(JPROD)=0.
          ZCALCT(JPROD)=0.
          ZCALCU(JPROD)=0.
          ZCALCV(JPROD)=0.
        ENDDO
      ENDIF
      !
      ! **   Initialisation.
      !
      ! Unites logiques.
      !
      ! Ligne suivante: unite logique du fichier-liste des champs.
      IULFICC=3
      ! Ligne suivante: fichier d'entree 1.
      IUL1=13
      ! Ligne suivante: fichier d'entree 2.
      IUL2=14
      ! Ligne suivante: fichier de sortie.
      IUL3=15
      !
      ! **   Ouverture du fichier d'entree 1.
      !
      ! Ligne suivante: niveau de messagerie du logiciel lfa.
      IMES=1
      CALL LFAOUV(IUL1,CGNFE1,'R')
      CALL LFAMES(IUL1,IMES)
      !
      ! Fichier-liste des champs a estimer et(ou) tracer
      ! sur le tableau cllisct
      !
      ILISCT=0
      IF(.NOT.LLTOUS) THEN
        !
        ! L'utilisateur fournit la liste des champs à traiter
        ! dans un fichier.
        !
        CLFICC=CGNFLC
        INQUIRE(FILE=CLFICC,EXIST=LLEX)
        IF(LLEX) THEN
          OPEN(IULFICC,FILE=CLFICC,FORM='formatted')
  635     CONTINUE
          READ(IULFICC,FMT='(a)',END=130) CLI
          !
          ! On cherche la position d'un éventuel caractère
          ! marquant le début d'une zone commentaire
          ! sur la ligne.
          !
          IF(CLI(1:1).NE.'#'.AND.CLI(1:1).NE.'	') THEN
            !
            ! Le premier caractère n'est ni un blanc, ni une tabulation
            ! ni un '#'. La ligne n'est donc pas commentée.
            !
            ! Y a-t-il un "#" sur cette ligne?
            !
            ILI=LEN(CLI)
            CALL RECH('#',1,1,CLI,1,ILI,IREP)
            IF(IREP.EQ.0) THEN
              !
              ! Pas de "#" sur la ligne.
              !
              CALL LONC(CLI,IFINL)
            ELSE
              !
              ! "#" sur la ligne.
              !
              IFINL=IREP-1
            ENDIF
            !
            ! Une ligne de plus sur la liste des champs à traiter.
            !
            ILISCT=ILISCT+1
            IF(ILISCT.GT.JPNOMCT) THEN
              PRINT* &
 &
,'DDHT/ERREUR: recompiler avec une valeur plus grande de jpnomct!...'
              PRINT*,ILISCT,JPNOMCT
              STOP 1
            ENDIF
            !
            ! On saisit la ligne jusqu'à son éventuel commentaire.
            !
            CLLISCT(ILISCT)=CLI(1:IFINL)
          ENDIF
          GOTO 635
  130     CONTINUE
        ELSE
          PRINT*,'DDHT/ERREUR: fichier-liste des champs inexistant!...'
          PRINT*,CLFICC
          STOP 1
        ENDIF
      ELSE
        !
        ! L'utilisateur souhaite traiter tous les champs du fichier d'entrée.
        ! Etablissement de la liste de ces champs.
        !
        CALL LFALAFT(IUL1,CLLISCT,JPNOMCT,ILISCT0)
        !
        ! On va ne garder de cette liste que les noms différents
        ! au sens DDH du terme, i.e.
        ! ceux de nom tel que 'DATE' ne seront pas conservés.
        !
        ILISCT=0
        CLPREC=' '
        DO JLISCT=1,ILISCT0
          CLLIS=CLLISCT(JLISCT)
          CALL LONC(CLLIS,ILLIS)
          IF(CLLIS(1:ILLIS).NE.'DATE' &
          .AND.CLLIS(1:ILLIS).NE.'DOCFICHIER' &
          .AND.CLLIS(1:ILLIS).NE.'INDICE EXPERIENCE' &
          .AND.CLLIS(1:ILLIS).NE.'SVGFS' &
          .AND.CLLIS(1:ILLIS).NE.'SFGFS' &
          .AND.CLLIS(1:4).NE.'DOCD' &
          .AND.(CLLIS(1:1).NE.'S'.OR.CLLIS(4:4).NE.'_'.OR.(CLLIS(5:5) &
          .NE.'0'.AND.CLLIS(5:5).NE.'1')) &
          .AND.(CLLIS(1:1).NE.'G'.OR.ILLIS.NE.3) &
          .AND.CLLIS(1:ILLIS).NE.'ECHEANCE' &
          .AND.CLLIS(1:ILLIS).NE.'ECHEANCEDV') THEN
            !
            ! Il s'agit d'un article de champ réel DDH.
            ! On le porte sur la liste de sortie.
            !
            ILISCT=ILISCT+1
            CLLISCT(ILISCT)=CLLISCT(JLISCT)
          ENDIF
        ENDDO
      ENDIF
      IF(LGRENS) THEN
        PRINT*,ILISCT,' articles lus sur le fichier-liste.'
      ENDIF
      IF (CGCONF(1:ILCONF).NE.'SEPAR_PR_COMPL'.AND.CGCONF(1:ILCONF).NE &
      .'CALC'.AND..NOT.LLTOUS) THEN
        ! On ajoute systematiquement a la liste les articles de coordonnees
        ! car ils sont necessaires aux eventuels traces ulterieurs.
        IPLUS=5
        IF(ILISCT+IPLUS.GT.JPNOMCT) THEN
          PRINT* &
 &
,'DDHT/ERREUR "iplus": recompiler avec une valeur plus grande de jpnomct!...'
          PRINT*,ILISCT+IPLUS,JPNOMCT
          STOP 1
        ENDIF
        DO JLISCT=ILISCT,1,-1
          CLLISCT(JLISCT+IPLUS)=CLLISCT(JLISCT)
        ENDDO
        ILISCT=ILISCT+IPLUS
        CLLISCT(1)='VPP0         '
        CLLISCT(2)='VEP0         '
        CLLISCT(3)='VPP1         '
        CLLISCT(4)='VEP1         '
        CLLISCT(5)='PPP          '
      ENDIF
      !
      ! Initialisation des domaines ou niveaux a extraire.
      !
      CALL INIDE(CLLISDE,IDOMA,JPDOM,INDOMA)
      !
      ! Lecture des articles de documentation.
      !
      ! Lecture du premier article: indice en 4 lettres de l'experience.
      !
      CALL LFALECC(IUL1,'INDICE EXPERIENCE',1,CLNAMX1,ILONG,IREP)
      !
      ! Lecture du 2eme    article: DATE.
      !
      CALL LFALECI(IUL1,'DATE',11,IDATEF1,ILONG,IREP)
      IBASE1=IDATEF1(1)*1000000 &
      +IDATEF1(2)*10000 &
      +IDATEF1(3)*100 &
      +IDATEF1(4)
      !
      ! Lecture du 3eme    article: DOCFICHIER.
      !
      CALL LFALECI(IUL1,'DOCFICHIER',15,IDOCFI1,ILONG,IREP)
      ILEV1=IDOCFI1(6)
      IDOM1=IDOCFI1(15)
      IMAXV1=IDOM1*ILEV1
      IMAXF1=IDOM1*(ILEV1+1)
      IF(ILEV1.GT.JPLEV) THEN
        PRINT* &
        ,'DDHT/ERREUR: recompiler avec une valeur plus grande de jplev!...'
        PRINT*,ILEV1,JPLEV
        STOP 1
      ENDIF
      IF(IDOM1.GT.JPDOM) THEN
        PRINT* &
        ,'DDHT/ERREUR: recompiler avec une valeur plus grande de jpdom!...'
        PRINT*,IDOM1,JPDOM
        STOP 1
      ENDIF
      !
      ! Lecture du 4eme    article: ECHEANCE.
      !
      CALL LFALECR(IUL1,'ECHEANCE',1,ZECH1,ILONG,IREP)
      !
      ! Echéance caractéristique des "delta de variables".
      !
      ! Ligne suivante: on regarde si l'article est dans le fichier.
      CALL LFACAS(IUL1,'ECHEANCEDV',CLTYPE,ILONG,IREP)
      IF(IREP.EQ.0) THEN
        !
        ! L'article est dans le fichier.
        ! On y lit l'échéance.
        !
        CALL LFALECR(IUL1,'ECHEANCEDV',1,ZECHDV1,ILONG,IREP)
      ELSE
        !
        ! L'article n'est pas dans le fichier.
        ! L'échéance est prise égale à l'écheance nominale 'ECHEANCE'.
        !
        ZECHDV1=ZECH1
      ENDIF
      !
      ! Lecture des documentations sur les domaines.
      !
      DO JDOM=1,IDOM1
        WRITE(CLADCOU,FMT='(A4,I3.3)') 'DOCD',JDOM
        CALL LFALECR(IUL1,CLADCOU,JPDOC,ZDOCD,ILONG,IREP)
        DO JDOC=1,JPDOC
          ZDOCD1(JDOC,JDOM)=ZDOCD(JDOC)
          ZDOCD3(JDOC,JDOM)=ZDOCD(JDOC)
        ENDDO
      ENDDO
      !
      ! On rend non fatale toute erreur de lecture du fichier.
      !
      CALL LFAERF(IUL1,.FALSE.)
      !
      ! ** Ouverture du fichier d'entree 2.
      !
      IF (CGCONF(1:5).EQ.'SOMME'.OR.CGCONF(1:5).EQ.'DIFFE') THEN
        !
        ! Deux fichiers en entree.
        ! On ouvre le deuxieme.
        !
        CALL LFAOUV(IUL2,CGNFE2,'R')
        !
        ! Lecture des articles de documentation.
        !
        ! Lecture du premier article: indice en 4 lettres de l'experience.
        !
        CALL LFALECC(IUL2,'INDICE EXPERIENCE',1,CLNAMX2,ILONG,IREP)
        !
        ! Lecture du 2eme    article: DATE.
        !
        CALL LFALECI(IUL2,'DATE',11,IDATEF2,ILONG,IREP)
        IBASE2=IDATEF2(1)*1000000 &
        +IDATEF2(2)*10000 &
        +IDATEF2(3)*100 &
        +IDATEF2(5)
        !
        ! Lecture du 3eme    article: DOCFICHIER.
        !
        CALL LFALECI(IUL2,'DOCFICHIER',15,IDOCFI2,ILONG,IREP)
        ILEV2=IDOCFI2(6)
        IDOM2=IDOCFI2(15)
        IMAXV2=IDOM2*ILEV2
        IMAXF2=IDOM2*(ILEV2+1)
        !
        ! Test de cohérence de dimensions entre les deux fichiers
        ! d'entrée.
        !
        IERRD=0
        IF(ILEV1.NE.ILEV2) THEN
          WRITE(*,'(a)') &
          ' DDHT/ERREUR: nombre de niveaux différent entre les deux fichiers d''entrée!...'
          PRINT*,ILEV1,ILEV2
          IERRD=1
        ENDIF
        IF(IDOM1.NE.IDOM2) THEN
          WRITE(*,'(a)') &
          ' DDHT/ERREUR: nombre de domaines différent entre les deux fichiers d''entrée!...'
          PRINT*,IDOM1,IDOM2
          IERRD=1
        ENDIF
        IF(IERRD.EQ.1) STOP 1
        !
        ! Lecture du 4eme    article: ECHEANCE.
        !
        CALL LFALECR(IUL2,'ECHEANCE',1,ZECH2,ILONG,IREP)
        !
        ! Echéance caractéristique des "delta de variables".
        !
        ! Ligne suivante: on regarde si l'article est dans le fichier.
        CALL LFACAS(IUL2,'ECHEANCEDV',CLTYPE,ILONG,IREP)
        IF(IREP.EQ.0) THEN
          !
          ! L'article est dans le fichier.
          ! On y lit l'échéance.
          !
          CALL LFALECR(IUL2,'ECHEANCEDV',1,ZECHDV2,ILONG,IREP)
        ELSE
          !
          ! L'article n'est pas dans le fichier.
          ! L'échéance est prise égale à l'écheance nominale 'ECHEANCE'.
          !
          ZECHDV2=ZECH2
        ENDIF
        !
        ! Lecture des documentations sur les domaines.
        !
        DO JDOM=1,IDOM2
          WRITE(CLADCOU,FMT='(A4,I3.3)') 'DOCD',JDOM
          CALL LFALECR(IUL2,CLADCOU,JPDOC,ZDOCD,ILONG,IREP)
          DO JDOC=1,JPDOC
            ZDOCD2(JDOC,JDOM)=ZDOCD(JDOC)
          ENDDO
        ENDDO
        !
        ! On rend non fatale toute erreur de lecture du fichier.
        !
        CALL LFAERF(IUL2,.FALSE.)
        !
        ! Nouvel indice experience.
        !
        CLNAMX3=CGCONF
      ELSE
        !
        ! Un seul fichier en entree.
        !
        ! Nouvel indice experience.
        !
        CLNAMX3=CLNAMX1
      ENDIF
      !
      ! ** Combinaison des articles de documentation.
      !
      ! * Determination de la base du fichier resultant.
      !
      IF(CGCONF(1:ILCONF).EQ.'DIFFE_EC2_EC1') THEN
        !
        ! Nouvelle base: celle du fichier 1 + echeance 1.
        !
        ! Ligne suivante: ecart en heures.
        IECARTM=NINT(ZECH1/3600.)
        CALL DAPLUS(IBASE1,2,IECARTM,IBASE3)
      ELSE
        !
        ! Nouvelle base: celle du fichier 1.
        !
        IBASE3=IBASE1
      ENDIF
      !
      ! * Determination des articles idatef et idocfi.
      !
      DO JDATE=1,11
        IDATEF3(JDATE)=IDATEF1(JDATE)
      ENDDO
      DO JDOC=1,15
        IDOCFI3(JDOC)=IDOCFI1(JDOC)
      ENDDO
      IDOM3=IDOM1
      ILEV3=ILEV1
      IF(CGCONF(1:ILCONF).EQ.'DIFFE_PONDEREE' &
      .OR.CGCONF(1:ILCONF).EQ.'DIFFE_EC2_EC1') THEN
        ! Difference des articles extensifs dans le temps.
        IDATEF3(7)=IDATEF2(7)-IDATEF1(7)
        IDATEF3(10)=IDATEF2(10)-IDATEF1(10)
        IDOCFI3(5)=IDOCFI2(5)-IDOCFI1(5)
      ELSEIF(CGCONF(1:5).EQ.'SOMME') THEN
        ! Somme des articles extensifs dans le temps.
        IDATEF3(7)=IDATEF2(7)+IDATEF1(7)
        IDATEF3(10)=IDATEF2(10)+IDATEF1(10)
        IDOCFI3(5)=IDOCFI2(5)+IDOCFI1(5)
      ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_VERTIC') THEN
        ! Ligne suivante: on porte a 1 le nombre de niveaux verticaux.
        ILEV3=1
        IDOCFI3(6)=ILEV3
      ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_HORIZ') THEN
        IF(IDOCFI1(1).EQ.5) THEN
          !
          ! L'utilisateur veut faire un profil vertical
          ! d'un fichier deja global, operation
          ! denuee de sens...
          !
          ! print*,'DDHT/ERREUR: profil vertical de fichier global!...'
          ! stop 1
          IDOM3=1
          IDOCFI3(1)=5
          IDOCFI3(15)=IDOM3
          DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
          ENDDO
        ELSEIF(IDOCFI1(1).EQ.6) THEN
          !
          ! Profil vertical de fichier zonal.
          ! Le resultat est un fichier global.
          !
          IDOM3=1
          IDOCFI3(1)=5
          IDOCFI3(15)=IDOM3
          DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
          ENDDO
        ELSEIF(IDOCFI1(1).EQ.1) THEN
          !
          ! Profil vertical de fichier domaine limite.
          ! Le resultat est un fichier limite a 1 domaine.
          !
          IDOM3=1
          IDOCFI3(1)=1
          IDOCFI3(15)=IDOM3
          DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
          ENDDO
          DO JDOC=1,JPDOC
            DO JDOM=1,IDOM1
              ZDOCD3(JDOC,1)=ZDOCD3(JDOC,1) &
              +ZDOCD1(JDOC,JDOM)/IDOM1
            ENDDO
          ENDDO
        ENDIF
      ELSEIF(CGCONF(1:ILCONF).EQ.'EXTRAIT_DOMAIN') THEN
        IDOM3=INDOMA
        ! Ligne suivante: le fichier de sortie devient un fichier type "domaines limites".
        IDOCFI3(1)=1
        ! Ligne suivante: nombre de domaines presents dans le fichier de sortie.
        IDOCFI3(15)=INDOMA
      ELSEIF(CGCONF(1:ILCONF).EQ.'EXTRAIT_NIVEAUX') THEN
        ! Ligne suivante: le fichier de sortie devient un fichier a indoma niveaux.
        IDOCFI3(6)=INDOMA
      ENDIF
      IDATEF3(4)=MOD(IBASE3,100)
      IBASE3=IBASE3/100
      IDATEF3(3)=MOD(IBASE3,100)
      IBASE3=IBASE3/100
      IDATEF3(2)=MOD(IBASE3,100)
      IDATEF3(1)=IBASE3/100
      !
      ! * Determination de la nouvelle echeance.
      !
      IF(CGCONF(1:ILCONF).EQ.'SOMME_PONDEREE') THEN
        ! Ligne suivante: flux/tendances ajoutés.
        ZECH3=ZECH1+ZECH2
        ! Ligne suivante: variables moyennées.
        ZECHDV3=(ZECHDV1*ZECH1+ZECHDV2*ZECH2)/(ZECH1+ZECH2)
      ELSEIF(CGCONF(1:ILCONF).EQ.'SOMME_CONTIGUE') THEN
        ! Ligne suivante: flux/tendances ajoutés.
        ZECH3=ZECH1+ZECH2
        ! Ligne suivante: variables recopiées.
        ZECHDV3=ZECHDV1+ZECHDV2
      ELSEIF(CGCONF(1:ILCONF).EQ.'DIFFE_EXP_REFE' &
      .OR.CGCONF(1:ILCONF).EQ.'DIFFE_COORD') THEN
        !
        ! Difference de fichiers de meme echeance.
        !
        ! Ligne suivante: flux/tendances.
        ZECH3=ZECH1
        ! Ligne suivante: variables différenciées.
        ZECHDV3=ZECHDV1
      ELSEIF(CGCONF(1:ILCONF).EQ.'DIFFE_PONDEREE') THEN
        ! Ligne suivante: flux/tendances retranchés.
        ZECH3=ZECH2-ZECH1
        ! Ligne suivante: variables retranchées.
        ZECHDV3=ZECHDV2-ZECHDV1
      ELSEIF(CGCONF(1:ILCONF).EQ.'DIFFE_EC2_EC1') THEN
        ! Ligne suivante: flux/tendances retranchés.
        ZECH3=ZECH2-ZECH1
        ! Ligne suivante: variables retranchées.
        ZECHDV3=ZECHDV2-ZECHDV1
      ELSE
        ZECH3=ZECH1
        ZECHDV3=ZECHDV1
      ENDIF
      !
      ! * Determination des articles de documentation des domaines.
      !
      IF(CGCONF(1:ILCONF).EQ.'MOY_VERTIC') THEN
        !
        ! Les articles de documentation des domaines
        ! sont a modifier.
        !
      ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_HORIZ') THEN
        !
        ! Les articles de documentation des domaines
        ! sont a modifier.
        !
      ELSEIF(CGCONF(1:ILCONF).EQ.'EXTRAIT_DOMAIN') THEN
        !
        ! Les articles de documentation des domaines
        ! sont a modifier.
        !
        DO JINDOMA=1,INDOMA
          !
          ! Le domaine courant est a recopier dans le fichier de sortie.
          !
          DO JDOC=1,JPDOC
            ZDOCD3(JDOC,JINDOMA)=ZDOCD1(JDOC,IDOMA(JINDOMA))
          ENDDO
        ENDDO
      ELSE
        !
        ! Dans tous les autres cas, la documentation
        ! des domaines est celle du fichier d'entree 1.
        !
        IDOM3=IDOM1
        DO JDOM=1,IDOM3
          DO JDOC=1,JPDOC
            ZDOCD3(JDOC,JDOM)=ZDOCD1(JDOC,JDOM)
          ENDDO
        ENDDO
      ENDIF
      !
      ! ** Ecriture des articles documentaires du fichier de sortie.
      !
      CALL LFAOUV(IUL3,CGNFSO,'W')
      CALL LFAMES(IUL3,IMES)
      CALL LFAECRC(IUL3,'INDICE EXPERIENCE',CLNAMX3,1)
      CALL LFAECRI(IUL3,'DATE',IDATEF3,11)
      CALL LFAECRI(IUL3,'DOCFICHIER',IDOCFI3,15)
      CALL LFAECRR(IUL3,'ECHEANCE',ZECH3,1)
      CALL LFAECRR(IUL3,'ECHEANCEDV',ZECHDV3,1)
      DO JDOM=1,IDOM3
        DO JDOC=1,JPDOC
          ZDOCD(JDOC)=ZDOCD3(JDOC,JDOM)
        ENDDO
        WRITE(CLADCOU,FMT='(A4,I3.3)') 'DOCD',JDOM
        CALL LFAECRR(IUL3,CLADCOU,ZDOCD,JPDOC)
      ENDDO
      IF(CGCONF(1:ILCONF).EQ.'SEPAR_PR_COMPL') THEN
        !
        ! On écrit sur le lfa de sortie les articles
        ! de coordonnées permettant le tracé
        ! ultérieur.
        !
        CLADCOU='VPP0'
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE0,ILONG,IREP)
        CALL LFAECRR(IUL3,CLADCOU,ZPRE0,ILONG)
        CLADCOU='VEP0'
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
        CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
        CLADCOU='VPP1'
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE1,ILONG,IREP)
        CALL LFAECRR(IUL3,CLADCOU,ZPRE1,ILONG)
        CLADCOU='VEP1'
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
        CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
        CLADCOU='PPP'
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPREC,ILONG,IREP)
        CALL LFAECRR(IUL3,CLADCOU,ZPREC,ILONG)
      ENDIF
      !
      ! ** Traitement des articles scientifiques.
      !
      ! Boucle sur les champs.
      !
      DO JLISCT=1,ILISCT
        CLC=CLLISCT(JLISCT)
        IF((CLC(2:3).EQ.'A1'.AND.IDOCFI3(3).EQ.0) &
        .OR.(CLC(2:3).EQ.'A2'.AND.IDOCFI3(3).EQ.0) &
        .OR.(CLC(2:3).EQ.'A3'.AND.IDOCFI3(3).EQ.0) &
        .OR.(CLC(2:3).EQ.'SS'.AND.IDOCFI3(4).EQ.0)) THEN
          !
          ! L'utilisateur a demandé de traiter
          ! des champs qui, d'après l'autodocumentation
          ! du fichier, ne peuvent y être.
          ! Afin de ne pas lancer de lecture inutile,
          ! on passe directement au champ suivant.
          !
          PRINT*,'ddht: ATTENTION: champ ',CLC(1:13),' ignoré.'
          GOTO 755
        ENDIF
        ! print*,clc
        IF (CGCONF(1:ILCONF).EQ.'SEPAR_PR_COMPL') THEN
          !
          ! Separation de la tendance totale en termes
          ! principal et complementaire.
          ! Le terme principal est celui
          ! donne explicitement par la
          ! liste des champs cllisct().
          ! Le terme complementaire est (Vxx1-Vxx0-principal).
          !
          IF(LLTOUS) THEN
            PRINT* &
 &
,'DDHT/ERREUR: pour les séparations de tendance il faut fournir'
            PRINT*,'une liste explicite de champs. L''option -LTOUS'
            PRINT*,'n''est donc pas autorisée!...'
            STOP 1
          ENDIF
          IF(JLISCT.EQ.1) THEN
            !
            ! Debut de liste des champs a traiter.
            !
            CLADCOU=CLLISCT(1)(1:4)
            CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
            CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
            CLADCOU=CLLISCT(2)(1:4)
            CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
            CALL LFAECRR(IUL3,CLADCOU,ZPROD2,ILONG)
            !
            ! Il faut initialiser a zero le tableau de cumul.
            !
            DO JPROD=1,JPPROD
              ZCUMT(JPROD)=0.
            ENDDO
          ELSEIF(JLISCT.GE.3) THEN
            IF(CLC(1:1).EQ.'T'.AND.CLC(4:9).EQ.'DELTAP') THEN
              !
              ! L'article à cumuler est la tendance
              ! due a la variation de masse:
              ! -0.5*(Vx0/VPP0+Vx1/VPP1)*(VPP1-VPP0)*t_flux/t_var.
              !
              DO JPROD=1,IMAXV1
                ZPROD3(JPROD)=-0.5*(ZPROD1(JPROD)/ZPRE0(JPROD)+ &
                ZPROD2(JPROD)/ZPRE1(JPROD))*(ZPRE1(JPROD)- &
                ZPRE0(JPROD))*ZECH1/ &
                ZECHDV1
              ENDDO
              !
              ! Cumul de l'article de ddh dans le tableau de tendance zcumt.
              !
              CALL CUMUL(CLC,JPPROD,ZPROD3,IMAXV1,IDOM1,ILEV1,ZCUMT)
            ELSEIF(CLC(1:1).EQ.'F'.OR.CLC(1:1).EQ.'T') THEN
              !
              ! Lecture de l'article.
              !
              CALL LFALECR(IUL1,CLC,JPPROD,ZPROD3,ILONG,IREP)
              IF(IREP.NE.0) THEN
                IVAREX=0
                GOTO 669
              ENDIF
              !
              ! Cumul de l'article de ddh dans le tableau de tendance zcumt.
              !
              CALL CUMUL(CLC,JPPROD,ZPROD3,ILONG,IDOM1,ILEV1,ZCUMT)
            ENDIF
          ENDIF
          IF(JLISCT.EQ.ILISCT) THEN
            !
            ! On a lu le dernier article de la liste des champs.
            ! Le resultat courant est donc a porter dans le fichier de DDH.
            !
            WRITE(CLTITA,FMT='(A1,A2,A10)') 'T',CLLISCT(1)(2:3) &
            ,'PRINCIPAL '
            CALL LFAECRR(IUL3,CLTITA,ZCUMT,IMAXV1)
            !
            ! Calcul du terme complementaire: COMPLEMENT =  Xfinal-Xinitial-PRINCIPAL
            !
            DO JPROD=1,IMAXV1
              ZPROD2(JPROD)=(ZPROD2(JPROD)/ZPRE1(JPROD)-ZPROD1(JPROD)/ &
              ZPRE0(JPROD))/ZECHDV1*ZPREC(JPROD)-ZCUMT(JPROD)
            ENDDO
            WRITE(CLTITA,FMT='(A1,A2,A10)') 'T',CLLISCT(1)(2:3) &
            ,'COMPLEMENT'
            CALL LFAECRR(IUL3,CLTITA,ZPROD2,IMAXV1)
          ENDIF
  669     CONTINUE
        ELSEIF(CGCONF(1:ILCONF).EQ.'CALC') THEN
          !
          ! Fonction calculatrice.
          ! On rend fatale toute erreur de lecture du fichier.
          !
          CALL LFAERF(IUL1,.TRUE.)
          !
          ! On casse la chaîne en ses différents mots:
          ! il peut y avoir plusieurs ordres par ligne.
          !
          CALL CASC(CLC,1,CLMOT,ILMOT)
          !
          ! Boucle sur les différents ordres de la ligne.
          !
          DO JMOT=1,ILMOT
            CLC=CLMOT(JMOT)
            CALL LONC(CLC,ILC)
            IF(JMOT.EQ.1.AND.LLPREMR) THEN
              !
              ! Premier mot de la première ligne rencontré.
              !
              IF(CLC(1:ILC).EQ.'NCOORD') THEN
                !
                ! L'utilisateur veut que les coordonnées
                ! (champs VPP0, 1, PPP, etc...)
                ! ne soient pas recopiées dans le fichier de sortie.
                !
              ELSE
                !
                ! L'utilisateur veut que les coordonnées
                ! (champs VPP0, 1, PPP, etc...)
                ! soient recopiées dans le fichier de sortie.
                !
                ! On écrit sur le lfa de sortie les articles
                ! de coordonnées permettant le tracé
                ! ultérieur.
                !
                CLADCOU='VPP0'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE0,ILONG,IREP)
                CALL LFAECRR(IUL3,CLADCOU,ZPRE0,ILONG)
                CLADCOU='VEP0'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
                CLADCOU='VPP1'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE1,ILONG,IREP)
                CALL LFAECRR(IUL3,CLADCOU,ZPRE1,ILONG)
                CLADCOU='VEP1'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
                CLADCOU='PPP'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPREC,ILONG,IREP)
                CALL LFAECRR(IUL3,CLADCOU,ZPREC,ILONG)
              ENDIF
              LLPREMR=.FALSE.
            ENDIF
            IF(CLC(1:ILC).EQ.'NCOORD') THEN
            ELSEIF(CLC(1:ILC).EQ.'+') THEN
              !
              ! Addition.
              !
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=ZCALCX(JPROD)+ZCALCY(JPROD)
                ZCALCY(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCV(JPROD)
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'-') THEN
              !
              ! Soustraction.
              !
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=ZCALCY(JPROD)-ZCALCX(JPROD)
                ZCALCY(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCV(JPROD)
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'/') THEN
              !
              ! Division.
              !
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=ZCALCY(JPROD)/ZCALCX(JPROD)
                ZCALCY(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCV(JPROD)
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'*') THEN
              !
              ! Multiplication.
              !
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=ZCALCY(JPROD)*ZCALCX(JPROD)
                ZCALCY(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCV(JPROD)
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'X<>Y') THEN
              !
              ! Permutation d'X et Y.
              !
              DO JPROD=1,JPPROD
                ZGOL=ZCALCX(JPROD)
                ZCALCX(JPROD)=ZCALCY(JPROD)
                ZCALCY(JPROD)=ZGOL
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'ECHEANCE') THEN
              DO JPROD=1,JPPROD
                ZCALCV(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCY(JPROD)
                ZCALCY(JPROD)=ZCALCX(JPROD)
                ZCALCX(JPROD)=ZECH1
              ENDDO
            ELSEIF(CLC(1:ILC).EQ.'ECHEANCEDV') THEN
              DO JPROD=1,JPPROD
                ZCALCV(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCY(JPROD)
                ZCALCY(JPROD)=ZCALCX(JPROD)
                ZCALCX(JPROD)=ZECHDV1
              ENDDO
            ELSEIF(CLC(1:4).EQ.'ECR"') THEN
              !
              ! La valeur de la pile X soit être portée sur fichier.
              !
              CLADCOU=CLC(5:ILC-1)
              CALL LFAECRR(IUL3,CLADCOU,ZCALCX,IDIM)
            ELSEIF(CLC(1:4).EQ.'F>V') THEN
              !
              ! Passage d'un flux à une tendance sur les niveaux de variables.
              !
              IF(IDIM.NE.(ILEV1+1)*IDOM1) THEN
                PRINT* &
 &
,'DDHT/ERREUR: passage flux > tendance sur champ non de flux!...'
                PRINT*,IDIM,CLC
                STOP 1
              ENDIF
              !
              ! On initialise à 0 le tableau de cumul.
              !
              DO JPROD=1,JPPROD
                ZCUMT(JPROD)=0.
              ENDDO
              !
              ! On cumule dedans le flux avec opération
              ! de différenciation verticale.
              !
              CALL CUMUL(CLC,JPPROD,ZCALCX,IDIM,IDOM1,ILEV1,ZCUMT)
              !
              ! Le résultat zcumt est porté sur la pile X.
              !
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=ZCUMT(JPROD)
              ENDDO
              ! Ligne suivante: dimension de sortie (variable).
              IDIM=ILEV1*IDOM1
            ELSEIF(CLC(1:1).EQ.'V'.OR.CLC(1:1).EQ.'T'.OR.CLC(1:1).EQ &
            .'F') THEN
              !
              ! Lecture sur fichier d'un article de DDH.
              !
              DO JPROD=1,JPPROD
                ZCALCV(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCY(JPROD)
                ZCALCY(JPROD)=ZCALCX(JPROD)
              ENDDO
              IF(CLC(4:9).EQ.'DELTAP') THEN
                !
                ! L'article souhaité est la tendance
                ! due a la variation de masse:
                ! -0.5*(Vx0/VPP0+Vx1/VPP1)*(VPP1-VPP0)*t_flux/t_var.
                !
                CLADCOU='V'//CLC(2:3)//'0'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                CLADCOU='V'//CLC(2:3)//'1'
                CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
                IDIM=ILONG
                DO JPROD=1,IDIM
                  ZCALCX(JPROD)=-0.5*(ZPROD1(JPROD)/ZPRE0(JPROD)+ &
                  ZPROD2(JPROD)/ZPRE1(JPROD))*(ZPRE1(JPROD)- &
                  ZPRE0(JPROD))*ZECH1/ &
                  ZECHDV1
                ENDDO
                DO JPROD=IDIM+1,JPPROD
                  ZCALCX(JPROD)=0.
                ENDDO
              ELSE
                !
                ! L'article souhaité est une simple
                ! lecture sur fichier DDH.
                !
                CALL LFALECR(IUL1,CLC,JPPROD,ZCALCX,ILONG,IREP)
                IDIM=ILONG
              ENDIF
            ELSEIF(CLC(1:ILC).EQ.'COMPLEMENT') THEN
              !
              ! Calcul du complément à l'aide
              ! des valeurs de la pile X, Y et Z,
              ! par PPP/echdv*(Y/VPP1-Z/VPP0)-X.
              !
              IF(IDIM.NE.ILEV1*IDOM1) THEN
                PRINT* &
 &
,'DDHT/ERREUR: le champ en X doit être de dimension de variable!...'
                STOP 1
              ENDIF
              DO JPROD=1,JPPROD
                ZCALCX(JPROD)=(ZCALCY(JPROD)/ZPRE1(JPROD)-ZCALCZ(JPROD) &
                /ZPRE0(JPROD))/ZECHDV1*ZPREC(JPROD)-ZCALCX(JPROD)
                ZCALCZ(JPROD)=ZCALCT(JPROD)
                ZCALCY(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCV(JPROD)
              ENDDO
            ELSE
              !
              ! Entrée numérique.
              !
              CALL CARREE(CLC,ILC,ZVAL)
              DO JPROD=1,JPPROD
                ZCALCV(JPROD)=ZCALCU(JPROD)
                ZCALCU(JPROD)=ZCALCT(JPROD)
                ZCALCT(JPROD)=ZCALCZ(JPROD)
                ZCALCZ(JPROD)=ZCALCY(JPROD)
                ZCALCY(JPROD)=ZCALCX(JPROD)
                ZCALCX(JPROD)=ZVAL
              ENDDO
              ! Ligne suivante: cas d'une entrée numérique avant celle d'un champ DDH.
              IF(IDIM.EQ.0) IDIM=1
            ENDIF
          ENDDO
        ELSE
          !
          ! On n'est pas dans le cas d'une separation de tendance
          ! ni de la calculatrice.
          ! Lecture d'article sur le fichier d'entree 1.
          !
          CLADCOU=CLC
          CALL LONGA(CLADCOU(1:1),INIVV)
          ILEV1=INIVV+IDOCFI1(6)
          CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
          IF(IREP.EQ.0) THEN
            !
            ! L'article existe dans le fichier 1.
            ! On le lit eventuellement dans le fichier 2.
            !
            IF (CGCONF(1:5).EQ.'SOMME'.OR.CGCONF(1:5).EQ.'DIFFE') THEN
              !
              ! Il faut lire l'article du fichier 2.
              !
              CALL LFALECR(IUL2,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
              IF(IREP.EQ.0) CALL SOMDD(ZPROD1,ZPROD2,JPPROD,ILONG,ILEV1 &
              ,IDOM1 &
              ,CLADCOU,CGCONF,ILCONF,ZECH1,ZECH2,IUL3)
            ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_VERTIC') THEN
              !
              ! Profil horizontal.
              ! On va moyenner sur la verticale.
              !
              IB=0
              ! Ligne suivante: nombre de niveaux verticaux du champ courant.
              IMODV=ILONG/IDOM1
              IF(CLADCOU(1:1).EQ.'F') THEN
                !
                ! Flux sur les inter-niveaux;
                ! on conserve les deux valeurs sommet et base.
                !
                DO JB=1,ILONG
                  IMOD=MOD(JB-1,IMODV)
                  IF(IMOD.EQ.0.OR.IMOD.EQ.IMODV-1) THEN
                    IB=IB+1
                    ZPROD3(IB)=ZPROD1(JB)
                  ENDIF
                ENDDO
              ELSE
                !
                ! Variables ou tendances sur les niveaux;
                ! on effectue la somme verticale.
                !
                DO JB=1,ILONG
                  IMOD=MOD(JB-1,IMODV)
                  IF(IMOD.EQ.0) ZSOM=0.
                  ZSOM=ZSOM+ZPROD1(JB)
                  IF(IMOD.EQ.IMODV-1) THEN
                    IB=IB+1
                    ZPROD3(IB)=ZSOM
                  ENDIF
                ENDDO
              ENDIF
              !
              ! Ecriture du tableau resultat.
              !
              CALL LFAECRR(IUL3,CLADCOU,ZPROD3,IB)
            ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_HORIZ') THEN
              !
              ! Profil vertical.
              ! On va moyenner sur l'horizontale.
              !
              ! Ligne suivante: nombre de niveaux verticaux du champ courant.
              IMODV=ILONG/IDOM1
              ZNORM=1./FLOAT(IDOM1)
              DO JLEV=1,IMODV
                ZPROD3(JLEV)=0.
              ENDDO
              DO JB=1,ILONG
                ILEV=MOD(JB-1,IMODV)+1
                ZPROD3(ILEV)=ZPROD3(ILEV)+ZPROD1(JB)*ZNORM
              ENDDO
              !
              ! Ecriture du tableau resultat.
              !
              CALL LFAECRR(IUL3,CLADCOU,ZPROD3,IMODV)
            ELSEIF(CGCONF(1:ILCONF).EQ.'EXTRAIT_DOMAIN') THEN
              !
              ! Extraction de certains domaines du fichier lfa d'entree.
              !
              ! Ligne suivante: nombre de niveaux verticaux du champ courant.
              IMODV=ILONG/IDOM1
              ! Ligne suivante: longueur a ecrire en sortie.
              ILONES=IMODV*INDOMA
              DO JB=1,ILONG
                ! Ligne suivante: numero du domaine courant.
                IDOMCOU=(JB-1)/ILEV1+1
                DO JINDOMA=1,INDOMA
                  IF(IDOMCOU.EQ.IDOMA(JINDOMA)) THEN
                    !
                    ! Le domaine courant est a recopier dans le fichier de sortie.
                    !
                    ! Ligne suivante: niveau vertical du point courant.
                    ILEV=MOD(JB-1,IMODV)+1
                    ! Ligne suivante: abscisse du point courant dans le tableau de cumul unidimensionnel.
                    IPROD3=(JINDOMA-1)*ILEV1+ILEV
                    ZPROD3(IPROD3)=ZPROD1(JB)
                  ENDIF
                ENDDO
              ENDDO
              !
              ! Ecriture du tableau resultat.
              !
              CALL LFAECRR(IUL3,CLADCOU,ZPROD3,ILONES)
            ELSEIF(CGCONF(1:ILCONF).EQ.'EXTRAIT_NIVEAUX') THEN
              !
              ! Extraction de certains niveaux du fichier lfa d'entree.
              !
              ! Ligne suivante: nombre de niveaux verticaux du champ courant.
              IMODV=ILONG/IDOM1
              ! Ligne suivante: nombre de niveaux en sortie.
              INOMNS=INDOMA+INIVV
              ! Ligne suivante: longueur a ecrire en sortie.
              ILONES=IDOM1*INOMNS
              IPROD3=0
              DO J1=1,IDOM1
                DO J2=1,INOMNS
                  IPROD3=IPROD3+1
                  IF(J2.EQ.INOMNS.AND.INIVV.EQ.1) THEN
                    ILEVCOU=IDOMA(INDOMA)+1
                  ELSE
                    ILEVCOU=IDOMA(J2)
                  ENDIF
                  IB=(J1-1)*IMODV+ILEVCOU
                  ZPROD3(IPROD3)=ZPROD1(IB)
                ENDDO
              ENDDO
              !
              ! Ecriture du tableau resultat.
              !
              CALL LFAECRR(IUL3,CLADCOU,ZPROD3,ILONES)
            ENDIF
          ENDIF
        ENDIF
  755   CONTINUE
        CLVARP=CLLISCT(JLISCT)(2:3)
      ENDDO
      IF(CLCONVS.EQ.'OUI'.OR.LLTOUS) THEN
        !
        ! Traitement des champs sol.
        !
        IF(LGRENS) PRINT*,'CHAMPS SOL'
        CALL LFACAS(IUL1,'S01_0',CLTYPE,ILART,IERR1)
        IF(CGCONF(1:5).EQ.'SOMME'.OR.CGCONF(1:5).EQ.'DIFFE') THEN
          !
          ! Il faut lire le deuxieme fichier.
          !
          CALL LFACAS(IUL2,'S01_0',CLTYPE,ILART,IERR2)
        ELSE
          IERR2=0
        ENDIF
        IF(IERR1.EQ.0.AND.IERR2.EQ.0) THEN
          !
          ! Les champs sol sont présents dans les deux fichiers.
          !
          CALL TRACS(IUL1,IUL2,IUL3,IDOCFI1(12),IDOCFI1(14),ZECH1,ZECH2 &
          ,IDOM1)
        ELSE
          !
          ! Les champs sol sont absents d'au moins un des deux fichiers.
          !
          PRINT* &
 &
,'DDHT/ATTENTION: champs sol absents de l''un au moins des fichiers!...'
        ENDIF
      ENDIF
      !
      ! ** Fermeture du fichier d'entree.
      !
      CALL LFAFER(IUL1)
      !
      ! ** Fermeture du fichier de sortie.
      !
      CALL LFAFER(IUL3)
      END
      SUBROUTINE LONGA(CDCAR,KNIVV)
      ! --------------------------------------------------------------------------
      ! **** *LONGA  * Type d'article DDH > nombre de niveaux correspondant.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 92-12-07, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      !
      ! --------------------------------------------------------------------------
      CHARACTER*1 CDCAR
      ! Determination de la longueur de champ
      IF(CDCAR.EQ.'V') THEN
        ! Champ de type variable: N niveaux.
        KNIVV=0
      ELSEIF(CDCAR.EQ.'T') THEN
        ! Champ de type tendance: N niveaux.
        KNIVV=0
      ELSEIF(CDCAR.EQ.'F') THEN
        ! Champ de type flux    : N+1 niveaux.
        KNIVV=1
      ELSEIF(CDCAR.EQ.'P') THEN
        ! Champ de type cumul de masse: N niveaux.
        KNIVV=0
      ELSE
        ! Erreur: cas de champ non prevu.
        PRINT*,'cdcar=',CDCAR
        PRINT*,'Type de champ non prevu.'
        STOP 1
      ENDIF
      RETURN
      END
      SUBROUTINE SOMDD(PPROD1,PPROD2,KPROD,KLONG,KLEV1,KDOM1 &
      ,CDADCOU,CDCONF,KLCONF,PECH1,PECH2,KUL3)
      ! --------------------------------------------------------------------------
      ! **** *SOMDD* Somme ou difference de deux fichiers de DDH.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 92-03-01, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
      ! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
      !
      ! --------------------------------------------------------------------------
      ! En entree:
      ! pprod1, pprod2: champs scientifiques a additionner
      ! ou retrancher.
      ! kprod: taille physique de ces tableaux.
      ! klong: taille reelle de ces tableaux.
      ! klev1: nombre de niveaux.
      ! kdom1: nombre de domaines.
      ! cdadcou: nom de l'article.
      ! cdconf: configuration de travail a effectuer.
      ! klconf: nb de car. ecrits sur cdconf.
      ! pech1: echeance du fichier 1.
      ! pech2: echeance du fichier 2.
      ! kul3: unite logique de sortie.
      ! En sortie:
      ! ecriture d'un article sur l'unite logique kul3.
      ! --------------------------------------------------------------------------
      !
      ! Dimensions maximales des donnees de fichiers de DDH.
      !
      ! Ligne suivante: nombre maximal de niveaux de variables.
      PARAMETER(JPLEV=50)
      ! Ligne suivante: nombre maximal de niveaux de flux.
      PARAMETER(JPLEV2=JPLEV+1)
      ! Ligne suivante: nombre maximal de domaines.
      PARAMETER(JPDOM=420)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFP.
      PARAMETER(JPNOMCT=300)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFI.
      PARAMETER(JPNOMCL=JPDOM*JPNOMCT)
      ! Ligne suivante: nombre max. d'arguments sur la ligne de commande.
      PARAMETER(JPARG=80)
      ! Ligne suivante: dimension maxi du tableau unidim. total.
      PARAMETER(JPPROD=JPLEV2*JPDOM)
      ! Ligne suivante: longueur des articles de documentation des domaines.
      PARAMETER(JPDOC=11)
      ! Ligne suivante: longueur maxi d'un tableau de champs sol.
      PARAMETER(JPSOL=50)
      ! Ligne suivante: longueur maxi d'un tableau unidim. de champs so
      PARAMETER(JPSOLT=JPSOL*JPDOM)
      REAL PPROD1(KPROD)
      REAL PPROD2(KPROD)
      REAL ZPROD3(JPPROD)
      CHARACTER*(*) CDADCOU,CDCONF
      !
      ! Calcul des poids à appliquer lors de sommes ou différences.
      !
      CALL CALPASD(CDCONF,KLCONF,PECH1,PECH2,ZPOIV1,ZPOIV2,ZDENO,ZPOIE1 &
      ,ZPOIE2)
      IF(CDADCOU(1:1).EQ.'V') THEN
        !
        ! Article de type variable.
        !
        DO JPROD=1,KLONG
          ZPROD3(JPROD)=(PPROD1(JPROD)*ZPOIV1 &
          +PPROD2(JPROD)*ZPOIV2)/ZDENO
        ENDDO
      ELSE
        !
        ! Article de type extensif dans le temps.
        !
        DO JPROD=1,KLONG
          ZPROD3(JPROD)=PPROD1(JPROD)*ZPOIE1 &
          +PPROD2(JPROD)*ZPOIE2
        ENDDO
      ENDIF
      !
      ! Ecriture du champ combine sur le fichier de sortie.
      ! ---------------------------------------------------
      !
      IF(CDADCOU(1:3).EQ.'VPP'.OR.CDADCOU(1:3).EQ.'VEP') THEN
        !
        ! Variables de coordonnees instantanees.
        !
        IF(CDCONF(1:14).EQ.'DIFFE_COORD   ' &
        .OR.CDCONF(1:14).EQ.'SOMME_PONDEREE' &
        .OR.CDCONF(1:14).EQ.'DIFFE_PONDEREE') THEN
          CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'DIFFE_EC2_EC1 ' &
        .AND.CDADCOU(4:4).EQ.'1') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
          CDADCOU(4:4)='0'
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'DIFFE_EC2_EC1 ' &
        .AND.CDADCOU(4:4).EQ.'0') THEN
          !
          ! Rien a lfare: ce champ n'a pas sa place
          ! dans le fichier resultant.
          !
        ELSEIF(CDCONF(1:14).EQ.'DIFFE_EXP_REFE') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'SOMME_CONTIGUE' &
        .AND.CDADCOU(4:4).EQ.'0') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'SOMME_CONTIGUE' &
        .AND.CDADCOU(4:4).EQ.'1') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
        ELSE
          PRINT*,'DDHT/SOMDD/ERREUR: var. non coord.'
          STOP 1
        ENDIF
      ELSEIF(CDADCOU(1:1).EQ.'V') THEN
        !
        ! Variables non de coordonnees instantanees.
        !
        IF(CDCONF(1:14).EQ.'DIFFE_EXP_REFE' &
        .OR.CDCONF(1:14).EQ.'DIFFE_COORD   ' &
        .OR.CDCONF(1:14).EQ.'DIFFE_PONDEREE' &
        .OR.CDCONF(1:14).EQ.'SOMME_PONDEREE') THEN
          CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'DIFFE_EC2_EC1 ' &
        .AND.CDADCOU(4:4).EQ.'1') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
          CDADCOU(4:4)='0'
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'DIFFE_EC2_EC1 ' &
        .AND.CDADCOU(4:4).EQ.'0') THEN
          ! Rien a lfare: ce champ n'a pas sa place
          ! dans le fichier resultant.
        ELSEIF(CDCONF(1:14).EQ.'SOMME_CONTIGUE' &
        .AND.CDADCOU(4:4).EQ.'0') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSEIF(CDCONF(1:14).EQ.'SOMME_CONTIGUE' &
        .AND.CDADCOU(4:4).EQ.'1') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
        ELSE
          PRINT*,'DDHT/SOMDD/ERREUR: var. ccord.'
          STOP 1
        ENDIF
      ELSEIF(CDADCOU(1:1).EQ.'P') THEN
        !
        ! Masse cumulee.
        !
        IF(CDCONF(1:14).EQ.'DIFFE_EXP_REFE') THEN
          CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
        ELSE
          CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
        ENDIF
      ELSEIF(CDADCOU(1:1).EQ.'F'.OR.CDADCOU(1:1).EQ.'T') THEN
        !
        ! Flux ou tendance.
        !
        CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
      ELSE
        !
        ! Erreur: type de champ non prevu.
        !
        PRINT* &
        ,'DDHT/SOMDD/ERREUR: champ non prevu lors de somme/difference.'
        PRINT*,CDADCOU
        STOP 1
      ENDIF
      RETURN
      END
      SUBROUTINE TRACS(KUL1,KUL2,KUL3,KNOMVIF,KNOMF,PECH1,PECH2,KDOM)
      ! --------------------------------------------------------------------------
      ! **** *TRACS* Traitement des champs sol.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 94-11-16, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! 96-03-26, J.M. Piriou: autres options que DIFFE_EC2_EC1.
      ! --------------------------------------------------------------------------
      ! En entree:
      ! kul1     unite logique du fichier d'entree 1.
      ! kul2     unite logique du fichier d'entree 2.
      ! kul3     unite logique du fichier de sortie 3.
      ! knomvif  nombre de variables initiales ou finales.
      ! knomf    nombre de flux.
      ! pech1    échéance du fichier 1.
      ! pech2    échéance du fichier 2.
      ! En sortie:
      ! ecriture des champs sol modifies sur le fichier de sortie kul3.
      ! --------------------------------------------------------------------------
      !
      ! Dimensions maximales des donnees de fichiers de DDH.
      !
      ! Ligne suivante: nombre maximal de niveaux de variables.
      PARAMETER(JPLEV=50)
      ! Ligne suivante: nombre maximal de niveaux de flux.
      PARAMETER(JPLEV2=JPLEV+1)
      ! Ligne suivante: nombre maximal de domaines.
      PARAMETER(JPDOM=420)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFP.
      PARAMETER(JPNOMCT=300)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFI.
      PARAMETER(JPNOMCL=JPDOM*JPNOMCT)
      ! Ligne suivante: nombre max. d'arguments sur la ligne de commande.
      PARAMETER(JPARG=80)
      ! Ligne suivante: dimension maxi du tableau unidim. total.
      PARAMETER(JPPROD=JPLEV2*JPDOM)
      ! Ligne suivante: longueur des articles de documentation des domaines.
      PARAMETER(JPDOC=11)
      ! Ligne suivante: longueur maxi d'un tableau de champs sol.
      PARAMETER(JPSOL=50)
      ! Ligne suivante: longueur maxi d'un tableau unidim. de champs so
      PARAMETER(JPSOLT=JPSOL*JPDOM)
      IMPLICIT CHARACTER*240 (C)
      IMPLICIT LOGICAL (L)
      ! ----------------------------------------------------------------------
      ! cgconf: configuration de DDHT.
      ! lgrens: renseignements sur output standard.
      ! cgnfe1: nom du fichier d'entree 1.
      ! cgnfe2: nom du fichier d'entree 2.
      ! cgnfso: nom du fichier de sortie.
      ! cgnflc: nom du fichier-liste des champs a traiter.
      ! lgdebu: option debugging.
      ! lgfilaf: liste des articles ecrits sur le fichier de sortie.
      ! ----------------------------------------------------------------------
      COMMON/DDTENT/CGCONF,LGRENS,CGNFE1,CGNFSO,CGNFE2,CGNFLC, &
      LGDEBU,LGFILAF
      !
      ! Ligne suivante: tableau de donnees au sol.
      REAL ZSOLS1(JPDOM)
      ! Ligne suivante: tableau de donnees au sol.
      REAL ZSOLS2(JPDOM)
      ! Ligne suivante: tableau de donnees au sol.
      REAL ZSOLS3(JPDOM)
      !
      ! On rend fatale toute erreur de lecture du fichier.
      !
      CALL LFAERF(KUL1,.TRUE.)
      CALL LONC(CGCONF,ILCONF)
      IF(CGCONF(1:5).EQ.'SOMME'.OR.CGCONF(1:5).EQ.'DIFFE') THEN
        !
        ! Il faut lire le deuxieme champ.
        !
        CALL LFAERF(KUL2,.TRUE.)
        !
        ! Calcul des poids à appliquer lors de sommes ou différences.
        !
        CALL CALPASD(CGCONF,ILCONF,PECH1,PECH2,ZPOIV1,ZPOIV2,ZDENO, &
        ZPOIE1,ZPOIE2)
        !
        ! Traitement des variables.
        !
        ! Ligne suivante: nombre de variables initiales ou finales.
        INOMVS=KNOMVIF
        DO JVAR=0,1
          DO JCHAMP=1,INOMVS
            !
            ! Lecture des deux champs d'entrée.
            !
            WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
            CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
            CALL LFALECR(KUL2,CLSOL,JPDOM,ZSOLS2,ILONG,IREP)
            !
            ! On combine les deux champs d'entrée.
            !
            DO JDOM=1,KDOM
              ZSOLS3(JDOM)=(ZSOLS1(JDOM)*ZPOIV1+ZSOLS2(JDOM)*ZPOIV2)/ &
              ZDENO
            ENDDO
            IF(CGCONF(1:14).EQ.'DIFFE_EXP_REFE' &
            .OR.CGCONF(1:14).EQ.'DIFFE_COORD   ' &
            .OR.CGCONF(1:14).EQ.'DIFFE_PONDEREE' &
            .OR.CGCONF(1:14).EQ.'SOMME_PONDEREE') THEN
              WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
              CALL LFAECRR(KUL3,CLSOL,ZSOLS3,KDOM)
            ELSEIF(CGCONF(1:14).EQ.'DIFFE_EC2_EC1 '.AND.JVAR.EQ.1) THEN
              WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',1
              CALL LFAECRR(KUL3,CLSOL,ZSOLS2,KDOM)
              WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',0
              CALL LFAECRR(KUL3,CLSOL,ZSOLS1,KDOM)
            ELSEIF(CGCONF(1:14).EQ.'DIFFE_EC2_EC1 '.AND.JVAR.EQ.0) THEN
              ! Rien a lfare: ce champ n'a pas sa place
              ! dans le fichier resultant.
            ELSEIF(CGCONF(1:14).EQ.'SOMME_CONTIGUE'.AND.JVAR.EQ.0) THEN
              WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',0
              CALL LFAECRR(KUL3,CLSOL,ZSOLS1,KDOM)
            ELSEIF(CGCONF(1:14).EQ.'SOMME_CONTIGUE'.AND.JVAR.EQ.1) THEN
              WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',1
              CALL LFAECRR(KUL3,CLSOL,ZSOLS2,KDOM)
            ELSE
              !
              ! Autres cas; ils sont non prevus.
              !
              PRINT* &
 &
,'DDHT/ATTENTION: traitement des champs sol de l''option ', &
CGCONF(1:ILCONF),' non encore implemente.'
              RETURN
            ENDIF
          ENDDO
        ENDDO
        !
        ! Traitement des flux.
        !
        ! Ligne suivante: nombre de flux.
        INOMVS=KNOMF
        DO JCHAMP=1,INOMVS
          !
          ! Lecture des deux champs d'entrée.
          !
          WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
          CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
          CALL LFALECR(KUL2,CLSOL,JPDOM,ZSOLS2,ILONG,IREP)
          !
          ! On combine les deux champs d'entrée.
          !
          DO JDOM=1,KDOM
            ZSOLS3(JDOM)=ZSOLS1(JDOM)*ZPOIE1+ZSOLS2(JDOM)*ZPOIE2
          ENDDO
          CALL LFAECRR(KUL3,CLSOL,ZSOLS3,KDOM)
        ENDDO
      ELSEIF(CGCONF(1:ILCONF).EQ.'MOY_HORIZ') THEN
        !
        ! Traitement des variables.
        !
        ! Ligne suivante: nombre de variables initiales ou finales.
        INOMVS=KNOMVIF
        DO JVAR=0,1
          DO JCHAMP=1,INOMVS
            WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
            CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
            !
            ! Operation a effectuer sur le champ sol
            ! et reecriture d'icelui sur
            ! le fichier de sortie.
            !
            ! On va moyenner selon l'horizontale.
            !
            ZMOY=0.
            DO JDOM=1,ILONG
              ZMOY=ZMOY+ZSOLS1(JDOM)/FLOAT(ILONG)
            ENDDO
            CALL LFAECRR(KUL3,CLSOL,ZMOY,1)
          ENDDO
        ENDDO
        !
        ! Traitement des flux.
        !
        ! Ligne suivante: nombre de flux.
        INOMVS=KNOMF
        DO JCHAMP=1,INOMVS
          WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
          CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
          !
          ! Operation a effectuer sur le champ sol
          ! et reecriture d'icelui sur
          ! le fichier de sortie.
          !
          ! On va moyenner selon l'horizontale.
          !
          ZMOY=0.
          DO JDOM=1,ILONG
            ZMOY=ZMOY+ZSOLS1(JDOM)/FLOAT(ILONG)
          ENDDO
          CALL LFAECRR(KUL3,CLSOL,ZMOY,1)
        ENDDO
      ELSE
        !
        ! Autres cas; ils sont non prevus.
        !
        PRINT* &
        ,'DDHT/ATTENTION: traitement des champs sol de l''option ', &
        CGCONF(1:ILCONF),' non encore implemente.'
        RETURN
      ENDIF
      END
      SUBROUTINE INIDE(CDLISDE,KDOMA,KDOM,KNDOMA)
      ! --------------------------------------------------------------------------
      ! **** *INIDE* Initialisation des domaines a extraire.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 95-03-15, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! --------------------------------------------------------------------------
      ! En entree:
      ! cdlisde   chaine contenant les domaines a extraire.
      !
      ! En sortie:
      ! kdoma     tableau contenant les domaines a extraire.
      ! kdom      dimension physique de kdoma.
      ! kndoma    nombre d'entiers ecrits sur kdoma (i.e. nombre total de domaines a extraire).
      !
      ! Exemple:
      ! cdlisde='1,2,4' ==> kndoma=3, kdom(1)=1, kdom(2)=2, kdom(3)=4.
      ! cdlisde='7-9' ==> kndoma=3, kdom(1)=7, kdom(2)=8, kdom(3)=9.
      !
      ! Remarque:
      ! Les chiffres sont separes par l'algorithme par des caracteres "non chiffres", donc
      ! cdlisde='1,2,4' ou cdlisde='#1  2._004' conduisent au meme resultat.
      ! --------------------------------------------------------------------------
      CHARACTER*(*) CDLISDE
      CHARACTER*1 CL1
      INTEGER KDOMA(KDOM)
      LOGICAL LLCARCNC
      LOGICAL LLMOINS
      KNDOMA=0
      ! Ligne suivante: vrai si le caractere precedent est un non chiffre.
      LLCARCNC=.TRUE.
      !
      ! llmoins: vrai si l'utilisateur a fourni la liste des niveaux de la façon "7-9".
      ! llmoins: faux si l'utilisateur a fourni la liste des niveaux de la façon "7,8,9".
      !
      LLMOINS=.FALSE.
      DO JC=1,LEN(CDLISDE)
        CL1=CDLISDE(JC:JC)
        IF(CL1.GE.'0'.AND.CL1.LE.'9') THEN
          IF(LLCARCNC) THEN
            KNDOMA=KNDOMA+1
            KDOMA(KNDOMA)=ICHAR(CL1)-48
          ELSE
            KDOMA(KNDOMA)=KDOMA(KNDOMA)*10+ICHAR(CL1)-48
          ENDIF
          LLCARCNC=.FALSE.
        ELSEIF(CL1.EQ.',') THEN
          LLCARCNC=.TRUE.
          LLMOINS=.FALSE.
        ELSEIF(CL1.EQ.'-') THEN
          LLCARCNC=.TRUE.
          LLMOINS=.TRUE.
        ELSEIF(CL1.EQ.' ') THEN
        ELSE
          PRINT* &
 &
,'DDHT/INIDE/ERREUR: caractère non attendu dans la liste des niveaux/domaines.'
          PRINT*,CL1
          STOP 1
        ENDIF
      ENDDO
      !
      ! Tri de la liste.
      !
      DO J1=1,KNDOMA
        DO J2=J1,KNDOMA
          IF(KDOMA(J1).GT.KDOMA(J2)) THEN
            ITMP=KDOMA(J1)
            KDOMA(J1)=KDOMA(J2)
            KDOMA(J2)=ITMP
          ENDIF
        ENDDO
      ENDDO
      IF(LLMOINS) THEN
        !
        ! L'utilisateur a fourni une liste de type 27-34.
        ! Or à ce niveau on n'a que 2 valeurs dans kdoma,
        ! 27 et 34. On restaure ci-dessous la liste complète.
        !
        IF(KNDOMA.NE.2) THEN
          PRINT* &
          ,'DDHT/INIDE/ERREUR: fourniture de niveaux avec un moins,'
          PRINT* &
          ,'or le nombre de niveaux de part et d''autre de ce moins '
          PRINT*,'n''est pas égal à 2!...'
          STOP 1
        ENDIF
        KNDOMA=KDOMA(2)-KDOMA(1)+1
        IDOM1=KDOMA(1)
        DO JDOM=1,KNDOMA
          KDOMA(JDOM)=IDOM1+JDOM-1
        ENDDO
      ENDIF
      END
      SUBROUTINE CUMUL(CDC,KPROD,PPROD,KLONG,KDOM1,KLEV1,PCUMT)
      ! --------------------------------------------------------------------------
      ! **** *CUMUL* Cumul de tendances ou flux sur un tableau 2D.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 96-02-14, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! --------------------------------------------------------------------------
      ! En entree:
      ! cdc       nom de l'article à cumuler.
      ! kprod     dimension du tableau pprod.
      ! pprod     tableau des réels à cumuler.
      ! klong     nombre de réels à lire sur pprod.
      ! kdom1     nombre de domaines du champ à cumuler.
      ! klev1     nombre de niveaux du champ à cumuler.
      !
      ! En sortie:
      ! pcumt     tableau recevant le cumul.
      ! --------------------------------------------------------------------------
      REAL PPROD(KPROD)
      REAL PCUMT(KPROD)
      REAL ZINTERM(KDOM1,KLEV1+1)
      CHARACTER*(*) CDC
      IF(CDC(1:1).EQ.'F') THEN
        !
        ! Champ de flux.
        !
        ILEV=KLEV1+1
        IFLUX=1
      ELSE
        !
        ! Champ de tendance.
        !
        ILEV=KLEV1
        IFLUX=0
      ENDIF
      !
      ! On copie le tableau 1D lu sur le fichier
      ! sur un tableau 2D afin de faciliter la différenciation.
      !
      IPROD=0
      DO JDOM=1,KDOM1
        DO JLEV=1,ILEV
          IPROD=IPROD+1
          ZINTERM(JDOM,JLEV)=PPROD(IPROD)
        ENDDO
      ENDDO
      IF(IPROD.NE.KLONG) THEN
        PRINT*,'DDHT/CUMUL/ERREUR: longueurs fausses: ',IPROD,KLONG
        STOP 1
      ENDIF
      IF(IFLUX.EQ.1) THEN
        !
        ! Champ de flux.
        ! On opère la différenciation sur la verticale.
        !
        DO JDOM=1,KDOM1
          DO JLEV=1,KLEV1
            ZINTERM(JDOM,JLEV)=ZINTERM(JDOM,JLEV)-ZINTERM(JDOM,JLEV+1)
          ENDDO
        ENDDO
      ENDIF
      !
      ! Cumul sur le tableau de sortie.
      !
      IPROD=0
      DO JDOM=1,KDOM1
        DO JLEV=1,KLEV1
          IPROD=IPROD+1
          PCUMT(IPROD)=PCUMT(IPROD)+ZINTERM(JDOM,JLEV)
        ENDDO
      ENDDO
      END
      SUBROUTINE CALPASD(CGCONF,KLCONF,PECH1,PECH2,PPOIV1,PPOIV2,PDENO, &
      PPOIE1,PPOIE2)
      ! --------------------------------------------------------------
      ! **** *calpasd* Calcul des poids à appliquer lors de sommes ou différences.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   96-03, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! En entree:
      ! cgconf(1:klconf): ex: 'DIFFE_PONDEREE'
      ! pech1, pech2: échéances des fichiers d'entrée.
      ! En sortie:
      ! ppoiv1, ppoiv2: poids à appliquer aux variables des fichiers 1 et 2 pour les combiner.
      ! pdeno: dénominateur de normalisation.
      ! ppoie1, ppoie2: poids à appliquer aux champs extensifs dans le temps des fichiers 1 et 2 pour les combiner.
      ! --------------------------------------------------------------
      CHARACTER*(*) CGCONF
      IF(CGCONF(1:KLCONF).EQ.'DIFFE_PONDEREE') THEN
        !
        ! On effectue la difference ponderee entre les deux fichiers.
        !
        PPOIV1=-PECH1
        PPOIV2=PECH2
        PDENO=PPOIV1+PPOIV2
        PPOIE1=-1.
        PPOIE2= 1.
      ELSEIF(CGCONF(1:5).EQ.'DIFFE') THEN
        !
        ! On effectue la difference entre les deux fichiers.
        !
        PPOIV1=-1.
        PPOIV2= 1.
        PDENO= 1.
        PPOIE1=-1.
        PPOIE2= 1.
      ELSEIF(CGCONF(1:5).EQ.'SOMME') THEN
        PPOIV1=PECH1
        PPOIV2=PECH2
        PDENO=PPOIV1+PPOIV2
        PPOIE1= 1.
        PPOIE2= 1.
      ELSE
        PRINT*,'DDHT/ERREUR dans calpasd: options de combinee.'
        STOP 1
      ENDIF
      END
