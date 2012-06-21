      SUBROUTINE ACVEG ( KIDIA,KFDIA,KLON,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                   PFRSO,PQ,PQSAT,PT,
! - INPUT  1D .
     &                   PD2,PITM,PIVEG,PLAI,PNEIJ,PVEG,PRSMIN,
     &                   PCHROV,PGWDCS,PWFC,PWL,PWWILT,PWP,PQSATS,
! - OUTPUT 1D .
     &                   PHQ,PHTR,PHU,PHV,PWLMX,
! - LOCK ARGUMENTS .
     &                   CDLOCK)
! PHU EST EGALEMENT EN INPUT 1D.

!**** *ACVEG   * - DETERMINATION DES CARACTERISTIQUES DE LA VEGETATION.

!     Sujet.
!     ------

!     - ROUTINE DE CALCUL ACTIF .
!       DETERMINATION DES CARACTERISTIQUES DE SURFACE CONCERNANT LA VEGE
!       CALCUL DE WLMX , HV , HTR , HU , HQ.
!     -  VERSION ANGLAISE.

!**   Interface.
!     ----------
!        *CALL* *ACVEG*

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
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PFRSO      : FLUX DE RAYONNEMENT SOLAIRE.

! - 2D (1:KLEV) .

! PQ         : HUMIDITE SPECIFIQUE DE LA VAPEUR D'EAU.
! PQSAT      : HUMIDITE SPECIFIQUE SATURANTE.
! PT         : TEMPERATURE.

! - 1D (PRONOSTIQUE) .

! PWL        : CONTENU EN EAU DU RESERVOIR D'INTERCEPTION.
! PWP        : CONTENU EN EAU DU RESERVOIR TOTAL (SOL).

! - 1D (GEOGRAPHIQUE) .

! PD2        : PROFONDEUR DU SOL.
! PITM       : INDICE TERRE/MER.
! PIVEG      : TABLEAU PERMETTANT D'IDENTIFIER LE TYPE DE VEGETATION DAN
!              CHAQUE MAILLE DU DOMAINE SIMULE.
! PLAI       : INDICE FOLIAIRE.
! PRSMIN     : RESISTANCE STOMATIQUE MINIMALE.

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 1D (DIAGNOSTIQUE) .

! PNEIJ      : PROPORTION DE SOL ENNEIGE.
! PVEG       : FRACTION DE VEGETATION APPARENTE.
! PCHROV     : COEFFICIENT D'ECHANGE EN SURFACE POUR T ET Q
!              RENORME EN DENSITE FOIS VITESSE.
! PGWDCS     : DENSITE EN SURFACE
! PWFC       : TENEUR EN EAU A LA CAPACITE AUX CHAMPS.
! PWWILT     : TENEUR EN EAU AU POINT DE FLETRISSEMENT.
! PQSATS     : HUMIDITE SPECIFIQUE DE SATURATION EN SURFACE.
!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 1D (DIAGNOSTIQUE) .

! PHQ        : POIDS DE L'HUMIDITE DE L'AIR DANS L'HUMIDITE DE SURFACE.
! PHU        : POIDS DE L'HUMIDITE SATURANTE DANS L'HUMIDITE DE SURFACE.
! PHV        : RESISTANCE A L'EVAPOTRANSPIRATION DU COUVERT VEGETAL.
! PHTR       : RESISTANCE A LA TRANSPIRATION DU COUVERT VEGETAL.
! PWLMX      : CONTENU EN EAU MAXIMAL DU RESERVOIR D'INTERCEPTION.
!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMPHY1 /
! COMMON/YOMCST /

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, J. Noilhan.

!     Modifications.
!     --------------
!        97-06, E. Bazile & D. Giard : Nettoyage 
!        97-08, PZx variables > Zx, introduce CDLOCK - J.M. Piriou.

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LNEIGE
      USE YOMPHY1  , ONLY : GF3      ,GF4      ,TREF4    ,RGL      ,
     &            GCONV    ,GF1      ,GWLEX    ,GWLMX    ,RSMAX

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PFRSO(KLON,0:KLEV)
     &    ,PQ(KLON,KLEV),PQSAT(KLON,KLEV),PT(KLON,KLEV)
     &    ,PD2(KLON),PITM(KLON),PIVEG(KLON),PLAI(KLON),PNEIJ(KLON)
     &    ,PVEG(KLON),PRSMIN(KLON),PCHROV(KLON),PGWDCS(KLON)
     &    ,PWFC(KLON),PWL(KLON),PWWILT(KLON),PWP(KLON),PQSATS(KLON)
     &    ,PHQ(KLON),PHTR(KLON),PHU(KLON),PHV(KLON),PWLMX(KLON)
     &    ,ZDELTA(KLON),ZRSTO(KLON)

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'ACVEG  ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

      ZEPS=1.E-5

!     ------------------------------------------------------------------
!     I - CALCUL DE WLMX.
!         ---------------


      DO JLON=KIDIA,KFDIA
        ZLAI=MAX(ZEPS,PLAI(JLON))
        IVEG=NINT(PIVEG(JLON))
        PWLMX(JLON)=GWLMX*ZLAI*PVEG(JLON)
        ZWL=MAX(0.,MIN(PWLMX(JLON),PWL(JLON)))
        ZDELTA(JLON)=0.
        IF (ZWL.GT.0.) THEN 
          ZDELTA(JLON)=(ZWL/PWLMX(JLON))**GWLEX
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
!     II- CALCUL DE LA RESISTANCE STOMATIQUE.
!         -----------------------------------


      DO JLON=KIDIA,KFDIA

        ZLAI=MAX(ZEPS,PLAI(JLON))
        IVEG=NINT(PIVEG(JLON))
        ZF=GF1*PFRSO(JLON,KLEV)/RGL(IVEG)*2./ZLAI
        ZF1=(1.+ZF)/(ZF+PRSMIN(JLON)/RSMAX)
        ZWP=PWP(JLON)/(PD2(JLON)*GCONV)
        ZF2=MIN(1.,MAX(ZEPS,(ZWP-PWWILT(JLON))/(PWFC(JLON)-
     &   PWWILT(JLON))))
        ZF3=MAX(ZEPS,(1.-GF3(IVEG)*(PQSAT(JLON,KLEV)-PQ(JLON,KLEV))))
        ZF4=MAX(ZEPS,(1.-GF4(IVEG)*(TREF4(IVEG)-PT(JLON,KLEV))**2))
        ZRSTO(JLON)=PRSMIN(JLON)/ZLAI * ZF1/(ZF2*ZF3*ZF4)

        ZRSTO(JLON)=MIN(ZRSTO(JLON),RSMAX)

      ENDDO


!     ------------------------------------------------------------------
!     III - CALCUL DES HUMIDITES HV ET HTR.
!           -------------------------------
!           COMPUTING OF HUMIDITY HV AND HTR.
!           ---------------------------------


      DO JLON=KIDIA,KFDIA
        PHV(JLON)=1.-MAX(0.,SIGN(1.,PQSATS(JLON)-PQ(JLON,KLEV)))
     &   *PITM(JLON)*ZRSTO(JLON)*PCHROV(JLON)*(1.-ZDELTA(JLON))
     &   /(PGWDCS(JLON)+ZRSTO(JLON)*PCHROV(JLON))

        PHTR(JLON)=(PHV(JLON)-ZDELTA(JLON))*PITM(JLON)
        IF (LNEIGE) THEN
          PHV(JLON)=(1.-PNEIJ(JLON))*PHV(JLON)+PNEIJ(JLON)
        ENDIF

        PHU(JLON)=PVEG(JLON)*PHV(JLON)+(1.-PVEG(JLON))*PHU(JLON)
        PHQ(JLON)=PVEG(JLON)*(1.-PHV(JLON))

      ENDDO
      RETURN
      END SUBROUTINE ACVEG
