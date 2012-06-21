      SUBROUTINE ACCOEFK ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                    PAPHI,PAPHIF,PAPRS,PLSCPE,PQ,PQSAT,PR,PT,PU,
     &                    PV,
! - INPUT  1D .
     &                    PGZ0,
! - OUTPUT 2D .
     &                    PKTROV,PKUROV,PNBVNO,PXTROV,PXUROV,
! - LOCK ARGUMENTS .
     &                    CDLOCK)

!**** *ACCOEFK* - COEFFICIENTS D'ECHANGE VERTICAL TURBULENT.

!     Sujet.
!     ------
!     - ROUTINE DE CALCUL ACTIF .
!       CALCUL DES COEFFICIENTS D'ECHANGE VERTICAL TURBULENT (DIMENSION
!       (DP/(G*DT)) ET DE LA STABILITE STATIQUE (DIMENSION (U/DP)**2),
!       AINSI QUE DES FACTEURS D'AMPLIFICATION "ANTI-FIBRILLATION" DES
!       PREMIERS .
!     - COMPUTATION OF VERTICAL TURBULENT EXCHANGE COEFFICIENTS
!       (DIMENSION (DP/(G*DT)) AND OF STATIC STABILITY (DIMENSION
!       (U/DP)**2), AS WELL AS OF THE "ANTI-FIBRILLATION" AMPLIFICATION
!       FACTORS OF THE FORMERS .

!**   Interface.
!     ----------
!        *CALL* *ACCOEFK*

!-----------------------------------------------------------------------
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!          "APLPAR" CODE.
!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
!     -------------------

! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA      : INDICE DE DEPART DES BOUCLES VERTICALES (1 EN GENERAL).
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIEL AUX DEMI-NIVEAUX.
! PAPRS      : PRESSION AUX DEMI-NIVEAUX.

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIEL AUX NIVEAUX DES COUCHES.
! PLSCPE     : RAPPORT EFECTIF DES L ET CP EN CONDENSATION/EVAPORATION.
! PQ         : HUMIDITE SPECIFIQUE DE LA VAPEUR D'EAU.
! PQSAT      : HUMIDITE SPECIFIQUE DE SATURATION.
! PR         : CONSTANTE DES GAZ POUR L'AIR.
! PT         : TEMPERATURE.
! PU         : COMPOSANTE EN X DU VENT.
! PV         : COMPOSANTE EN Y DU VENT.

! - 1D (DIAGNOSTIQUE) .

! PGZ0       : G FOIS LA LONGUEUR DE RUGOSITE COURANTE.

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PKTROV     : COEFFICIENT D'ECHANGE VERTICAL DE T ET Q EN KG/(M*M*S).
! PKUROV     : COEFFICIENT D'ECHANGE VERTICAL DE U ET V EN KG/(M*M*S).
! PNBVNO     : CARRE DE FR. BRUNT-VAISALA DIVISEE PAR G FOIS LA DENSITE.
! PXTROV     : MULTIPLICATEUR "ANTI-FIBRILLATION" DE PKTROV.
! PXUROV     : MULTIPLICATEUR "ANTI-FIBRILLATION" DE PKUROV.

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMCST /
! COMMON/YOMPHY0/
! COMMON/YOMPHY2/

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        92-02, decrease with height of mixing length - M. Deque.
!        92-04, chang. d'unite de l'output vers le g.w.d. - J.F. Geleyn.
!        95-04, int. de l'anti-fibrillation Girard-Delage - J.F. Geleyn.
!        95-03, limitation du nombre de Richardson  - M. Deque.
!        97-03, critere de stabilite de la convection peu profonde - J.F. Geleyn.
!        97-04, introduction de GCCSV (choix du critère de stabilité verticale) - J.M. Piriou.
!        97-08, PZx variables > Zx, introduce CDLOCK - J.M. Piriou.
!        98-03, Nouvelle anti-fibrillation (XMULAF<0) P. Benard + A. Marki
!        98-03, Coeff. reglable de CVPP (GRCVPP) - J.M. Piriou.
!        98-03, Coeff. reglable de CVPP pour anti-fibrillation (XMUCVPP)E. Bazile.

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LCVPP
      USE YOMCST   , ONLY : RG       ,RD       ,RKAPPA
      USE YOMPHY0  , ONLY : ALMAV    ,BEDIFV   ,EDB      ,EDC      ,
     &            EDD      ,GCCSV    ,UHDIFV   ,USURIC   ,VKARMN   ,
     &            GRCVPP
      USE YOMPHY2  , ONLY : TSPHY    ,XMUCVPP  ,XMULAF

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PAPRS(KLON,0:KLEV)
     &    ,PLSCPE(KLON,KLEV),PQ(KLON,KLEV),PQSAT(KLON,KLEV)
     &    ,PR(KLON,KLEV),PT(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV)
     &    ,PGZ0(KLON),PKTROV(KLON,0:KLEV),PKUROV(KLON,0:KLEV)
     &    ,PNBVNO(KLON,0:KLEV),PXTROV(KLON,0:KLEV),PXUROV(KLON,0:KLEV)

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'ACCOEFK') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!*
!     ------------------------------------------------------------------
!     I - CALCUL DES PARAMETRES DERIVES ET CONSTANTE DE SECURITE (POUR
!     LE CARRE DU CISAILLEMENT DE VENT).

!         COMPUTATION OF DERIVED PARAMETERS AND SECURITY CONSTANTS (FOR
!     THE SQUARE OF THE WIND SHEAR).


      Z2B=2.*EDB
      Z3B=3.*EDB
      Z3BCF=EDB*EDC*VKARMN**2/SQRT(3.)
      ZRLTLU=SQRT(1.5*EDD)
      ZDIFV=UHDIFV/(RG*VKARMN)
      ZRCVPP=1./GRCVPP

      LLAFGD=XMULAF.NE.0.

      ZEPS1=1.E-04

!*
!     ------------------------------------------------------------------
!     II - PASSAGE EN GEOPOTENTIEL POUR LES LONGUEURS DE MELANGE
!     ASYMPTOTIQUES.

!          GOING TO GEOPOTENTIAL FOR ASYMPTOTIC MIXING LENGTHS.


      ZGLU=RG*ALMAV
      ZGLT=ZGLU*ZRLTLU

!*
!     ------------------------------------------------------------------
!     III - BOUCLE PASSIVE SUR LES NIVEAUX VERTICAUX.

!           PASSIVE LOOP ON VERTICAL LEVELS.


      DO JLEV=KTDIA,KLEV-1

!*
!     ------------------------------------------------------------------
!     IV - CALCULS PROPREMENT DITS.

!          EFFECTIVE CALCULATIONS.


        DO JLON=KIDIA,KFDIA

!     CALCULS GEOMETRIQUES, LE COEFFICIENT MULTIPLICATEUR ZPFD
!     (EVENTUELLEMENT DIFFERENT DE 1) POUR LE PROFIL VERTICAL DE LA
!     DIFFUSION DEPEND DU CHOIX DE UHDIFV ET DE BEDIFV.
!     GEOMETRIC COMPUTATIONS, THE MULTIPLYING FACTOR ZPFD (POTENTIALLY
!     DIFFERENT OF 1) FOR THE DIFFUSION'S VERTICAL PROFILE DEPENDS UPON
!     THE CHOICE OF UHDIFV AND BEDIFV.

          ZZ=VKARMN*(0.5*(PAPHIF(JLON,JLEV)+PAPHIF(JLON,JLEV+1))
     &     -PAPHI(JLON,KLEV)+PGZ0(JLON))
          ZPFD=MAX(0.,BEDIFV+(1.-BEDIFV)/(1.+(ZDIFV*ZZ)**2))
          ZGLMU2=(ZZ*ZGLU*ZPFD/(ZGLU+ZZ))**2
          ZGLMT2=(ZZ*ZGLT*ZPFD/(ZGLT+ZZ))**2
          ZCK=Z3BCF*(ZGLT*ZPFD/(ZGLT+ZZ))**2
          ZDPHI=PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)

!     CISAILLEMENT DE VENT.
!     WIND SHEAR.

          ZCIS=MAX(ZEPS1,(PU(JLON,JLEV)-PU(JLON,JLEV+1))**2+(PV(JLON,
     &     JLEV)
     &     -PV(JLON,JLEV+1))**2)
          ZU=SQRT(ZCIS)

!     PRECALCUL DE STABILITE.
!     PRELIMINARY STABILITY COMPUTATION.

          ZDTETA=PR(JLON,JLEV)*PT(JLON,JLEV)-PR(JLON,JLEV+1)*
     &     PT(JLON,JLEV+1)+RKAPPA*ZDPHI

!     CORRECTION DE CONVECTION PEU PROFONDE (OPTIONNELLE).
!     CORRECTION FOR SHALLOW CONVECTION (OPTIONAL).

          IF (LCVPP) THEN
            ZAUX=ZRCVPP * 
     &       MIN(0.,PQ(JLON,JLEV)-PQSAT(JLON,JLEV)-PQ(JLON,JLEV+1)
     &       +PQSAT(JLON,JLEV+1))*(0.5*(PLSCPE(JLON,JLEV)
     &       +PLSCPE(JLON,JLEV+1)))*MAX(0.,SIGN(1.,RD
     &       *(PQ(JLON,JLEV+1)-PQ(JLON,JLEV)
     &       +GCCSV*(PQSAT(JLON,JLEV)-PQSAT(JLON,JLEV+1))
     &       *PAPRS(JLON,JLEV)/PAPRS(JLON,KLEV))
     &       *(0.5*(PLSCPE(JLON,JLEV)
     &       +PLSCPE(JLON,JLEV+1)))-ZDTETA))
          ELSE
            ZAUX=0.
          ENDIF

!     CALCUL DE STABILITE.
!     STABILITY COMPUTATION.

          ZRTI=2./(PR(JLON,JLEV)*PT(JLON,JLEV)+PR(JLON,JLEV+1)
     &     *PT(JLON,JLEV+1))
          ZSTA=ZDPHI*(ZDTETA+RD*ZAUX)*ZRTI
          ZSTAD=ZDPHI*(ZDTETA+XMUCVPP*RD*ZAUX)*ZRTI
          ZSTA=ZSTA/(1.+MAX(0.,ZSTA)*USURIC/ZCIS)
          ZSTAD=ZSTAD/(1.+MAX(0.,ZSTAD)*USURIC/ZCIS)
          ZIS=MAX(0.,SIGN(1.,ZSTA))
          ZISD=MAX(0.,SIGN(1.,ZSTAD))

!     CALCULS COMMUNS POUR QUANTITE DE MOUVEMENT ET ENERGIE.
!     COMMON COMPUTATIONS FOR MOMENTUM AND ENERGY.

          ZDS=SQRT(ZCIS+EDD*ABS(ZSTA))
          ZDI=1./(ZU+ZCK*SQRT(ABS(ZSTA)))

!     CALCULS POUR LES COMPOSANTES DU VENT.
!     COMPUTATIONS FOR THE WIND COMPONENTS.

          ZLOS=ZCIS*ZDS/(ZU*ZDS+Z2B*ABS(ZSTA))
          ZLOI=ZU-Z2B*ZSTA*ZDI
          PKUROV(JLON,JLEV)=(ZLOI+ZIS*(ZLOS-ZLOI))*ZGLMU2*
     &       PAPRS(JLON,JLEV)*ZRTI/ZDPHI**2

!     CALCULS POUR LA TEMPERATURE ET L'HUMIDITE.
!     COMPUTATIONS FOR TEMPERATURE AND HUMIDITY.

          ZLOS=ZCIS**2/(ZU*ZCIS+Z3B*ABS(ZSTA)*ZDS)
          ZLOI=ZU-Z3B*ZSTA*ZDI
          PKTROV(JLON,JLEV)=(ZLOI+ZIS*(ZLOS-ZLOI))*ZGLMT2*
     &       PAPRS(JLON,JLEV)*ZRTI/ZDPHI**2

!     CALCUL DE UN SUR G FOIS LA FREQUENCE DE BRUNT-VAISALA DIVISEE PAR
!     LA DENSITE LE TOUT AU CARRE.
!     COMPUTATION OF ONE OVER G TIME THE BRUNT-VAISALA FREQUENCY DIVIDED
!     BY DENSITY THE WHOLE BEING SQUARED.

          PNBVNO(JLON,JLEV)=ZSTA/(PAPRS(JLON,JLEV)*ZRTI*ZDPHI)**2

          PXUROV(JLON,JLEV)=1.
          PXTROV(JLON,JLEV)=1.

!     CALCUL ANTI-FIBRILLATION "GIRARD-DELAGE".
!     ANTI-FIBRILLATION "GIRARD-DELAGE" COMPUTATION.

          IF (LLAFGD) THEN
            ZRI=ABS(ZSTAD)/ZCIS
            ZST=-3.*EDB*ZRI*(1.+1.5*EDD*ZRI)/(SQRT(1.+EDD*ZRI)+3.*EDB*
     &       ZRI *(1.+EDD*ZRI))*(1.-ZRI*USURIC)
            ZSU=-2.*EDB*ZRI*(1.+0.5*EDD*ZRI)/((SQRT(1.+EDD*ZRI)+2.*EDB*
     &       ZRI)*(1.+EDD*ZRI))*(1.-ZRI*USURIC)
            ZIT=3.*EDB*ZRI*(1.+0.5*ZCK*SQRT(ZRI))/((1.+ZCK*
     &       SQRT(ZRI))*(1.+ZCK*SQRT(ZRI)+3.*EDB*ZRI))
            ZIU=2.*EDB*ZRI*(1.+0.5*ZCK*SQRT(ZRI))/((1.+ZCK*
     &       SQRT(ZRI))*(1.+ZCK*SQRT(ZRI)+2.*EDB*ZRI))
            ZAT=ZIT+ZISD*(ZST-ZIT)
            ZAU=ZIU+ZISD*(ZSU-ZIU)
            ZBE=3.+ZAT-2.*ZAU
            ZGA=2.+2.*ZAT-3.*ZAU
            IF(XMULAF.GT.0.0) THEN
              ZD1=0.5*ZBE+SQRT(ABS(0.25*ZBE*ZBE-ZGA))
              ZD2=2.*ZGA/ZBE
              ZDE=ZD2+(ZD1-ZD2)*MAX(0.,SIGN(1.,0.25*ZBE*ZBE-ZGA))
              PXUROV(JLON,JLEV)=MAX(PXUROV(JLON,JLEV),XMULAF*0.5*ZDE)
              PXTROV(JLON,JLEV)=MAX(PXTROV(JLON,JLEV),XMULAF*0.5*ZDE)
            ELSE
              ZGAMDZ=4.*TSPHY*(RG/ZDPHI)
              ZRHOH=PAPRS(JLON,JLEV)*ZRTI
              ZGKU=ZGAMDZ*PKUROV(JLON,JLEV)/ZRHOH
              ZGKT=ZGAMDZ*PKTROV(JLON,JLEV)/ZRHOH
              ZMULA2=XMULAF**2
              ZDENUM=ZGKU*ZGKT
              ZA1=(1.+ZGKU)*(1.+ZGKT)
              ZB1=(1.+ZGKU)*ZGKT*(1.+ZAT)+2.*(1.+ZGKT)*ZGKU*(1.-ZAU)
              ZC1=ZDENUM*ZGA
              ZDELTA1=ZB1**2-4.*ZA1*ZC1
              ZCRIT1=MAX(SIGN(1.,ZDELTA1),0.)
              ZTAU=-0.5 * ZCRIT1*(ZB1+SQRT(ABS(ZDELTA1)))/ZA1
              ZCRIT2=MAX(SIGN(1.,XMULAF-ZTAU),0.)
              ZAPRIM=ZMULA2*ZDENUM
              ZBPRIM=ZMULA2*(ZGKU+ZGKT)+XMULAF*ZDENUM*ZBE
              ZCPRIM=ZMULA2+XMULAF*(ZGKT*(1.+ZAT)+2.*ZGKU*(1.-ZAU))
     &          +ZDENUM*ZGA
              ZSDPRIM=SQRT(ABS(ZBPRIM**2-4.*ZAPRIM*ZCPRIM))
              ZBETAP= 0.5*(-ZBPRIM +ZSDPRIM)/ZAPRIM
              ZBETA=1.+ZCRIT2*(ZBETAP-1.)
              PXUROV(JLON,JLEV)=MAX(PXUROV(JLON,JLEV),ZBETA)
              PXTROV(JLON,JLEV)=MAX(PXTROV(JLON,JLEV),ZBETA)
            ENDIF
          ENDIF

        ENDDO

!*
!     ------------------------------------------------------------------
!     V - FIN DE LA BOUCLE VERTICALE.

!         END OF THE VERTICAL LOOP.


      ENDDO

      RETURN
      END SUBROUTINE ACCOEFK
