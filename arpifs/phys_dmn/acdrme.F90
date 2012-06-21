!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACDRME ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PCP,PDELP,PT,PU,PV,&
! - OUTPUT 2D .
                   &PFRMH,PSTRMU,PSTRMV,&
! - CONSTANTES .
                   &PMESOT,PMESOU,PSTAT,&
! - LOCK ARGUMENTS .
                   &CDLOCK)

!**** *ACDRME* FLUX MESOSPHERIQUE DE QUANTITE DE MOUVEMENT ET ENTHALPIE

!     Sujet.
!     ------
!     - ROUTINE DE CALCUL ACTIF .
!       CALCUL DU FLUX DE QUANTITE DE MOUVEMENT LIE A LA PRESENCE
!       D'UN FREINAGE DANS LA MESOSPHERE, ET DU FLUX D'ENTHALPIE
!       CORRESPONDANT A UN RAPPEL VERS LA TEMPERATURE DE
!       L'ATMOSPHERE STANDARD.
!     - COMPUTES THE MOMENTUM FLUX DUE TO A MESOSPHERIC DRAG AND THE HEAT FLUX
!       CORRESPONDING TO A RELAXATION OF TEMPERATURE TOWARDS THE
!       STANDARD ATMOSPHERE.

!**   Interface.
!     ----------
!        *CALL* *ACDRME*

!-----------------------------------------------------------------------
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!          "APLPAR" CODE.
!-----------------------------------------------------------------------

! -   ARGUMENTS D ENTREE.
!     -------------------


! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.

!       KIDIA: INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
!       KFDIA: INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
!       KLON : DIMENSION HORIZONTALE
!       KTDIA: DEBUT BOUCLE VERTICALE
!       KLEV : FIN BOUCLE VERTICALE ET DIMENSION VERTICALE


! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (1:KLEV) .

!       PCP  : CHALEUR MASSIQUE A PRESSION CONSTANTE
!                   DE L'AIR
!       PDELP: EPAISSEUR EN PRESSION DE LA COUCHE
!       PT   : TEMPERATURE
!       PU   : VENT ZONAL
!       PV   : VENT MERIDIEN

! - CONSTANTES .

!      PMESOT: PROFIL VERTICAL DU DRAG MESO. EN T
!      PMESOU: PROFIL VERTICAL DU DRAG MESO. EN U
!      PSTAT : TEMPERATURE DE L'ATMOSPHERE STANDARD

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

!      PFRMH : FLUX D'ENTHALPIE DANS LA MESOSPHERE
!      PSTRMU: FLUX DE QUANTITE DE MVT EN U
!      PSTRMV: FLUX DE QUANTITE DE MVT EN V

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------
!      Pour les trois variables U, V et T nous avons la meme
!      formulation mathematique du probleme.
!      Elle se met sous la forme (pour un parametre a qq):

!     da/dt =  - drag / (1+alpha*drag*pdt) * (a(t-dt)-arel)


!        la valeur du parametre ZALPHA (alpha)

!               ZALPHA = 1     :   Implicite
!               ZALPHA = 0     :   Explicite

!     Method.
!     -------
!      The mathematical formulation for U, V and T is the same.
!      For a parameter "a", it reads:

!     da/dt =  - drag / (1+alpha*drag*pdt) * (a(t-dt)-arel)


!        The value of ZALPHA (alpha) corresponds to:

!               ZALPHA = 1     :   Implicit scheme
!               ZALPHA = 0     :   Explicit scheme

!     Reference.
!    -----------

!     Auteur.
!    --------
!         A. Lasserre-Bigorry
!         Original : 91-06.

!     Modifications :
!    ----------------
!        91-11, Mise a la norme.
!        97-08, PZx variables > Zx, introduce CDLOCK - J.M. Piriou.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG
USE YOMPHY2  , ONLY : TSPHY



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

CHARACTER*7 CDLOCK
REAL_B :: PU(KLON,KLEV),PV(KLON,KLEV)&
    &,PSTRMU(KLON,0:KLEV),PSTRMV(KLON,0:KLEV)&
    &,PCP(KLON,KLEV),PT(KLON,KLEV)&
    &,PFRMH(KLON,0:KLEV),PDELP(KLON,KLEV)&
    &,PMESOU(KLEV),PMESOT(KLEV),PSTAT(KLEV)
REAL_B :: ZTENU(KLON,KLEV),ZTENV(KLON,KLEV),ZTENT(KLON,KLEV)&
    &,ZUREL(KLEV),ZVREL(KLEV),ZTREL(KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZALPHA, ZEPS, ZRGI, ZUNMAL


!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ACDRME ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!*
!     ------------------------------------------------------------------
!     I - CALCULS PRELIMINAIRES ET DIVERSES INITIALISATIONS

!         PRELIMINARY COMPUTATIONS AND VARIOUS INITIALIZATIONS


!     1.1 CALCULS DE PARAMETRES DERIVES ET D'UNE CONSTANTE DE SECURITE
!         AUXILLARY PARAMETERS AND SECURITY CONSTANT


ZRGI=_ONE_/RG

!      POUR UN SCHEMA IMPLICITE ZALPHA = 1, EXPLICITE ZALPHA = 0
!      FOR AN IMPLICIT SCHEME ZALPHA = 1 , EXPLICIT SCHEME ZALPHA = 0

ZALPHA=_ONE_
ZUNMAL=_ONE_-ZALPHA

ZEPS=1.E-11_JPRB

!     1.2 INITIALISATION DES PROFIL VERTICAUX DE RAPPEL
!         DE VENT ET DE TEMPERATURE
!         INITIALIZATION OF VERTICAL RELAXATION PROFILES
!         FOR WIND AND TEMPERATURE


! - TEMPORAIRE(S) 2D (1:KLEV).

!       ZTENU    : TENDANCE DE U
!                   TREND FOR U
!       ZTENV    : TENDANCE DE V
!                   TREND FOR V
!       ZTENT    : TENDANCE DE T
!                   TREND FOR T

! - TEMPORAIRE(S) 1D (1:KLEV).

!       ZUREL    : PROFIL VERTICAL DE RAPPEL DE U
!                   RELAXATION PROFILE FOR U
!       ZVREL    : PROFIL VERTICAL DE RAPPEL DE V
!                   RELAXATION PROFILE FOR V
!       ZTREL    : PROFIL VERTICAL DE RAPPEL DE T
!                   RELAXATION PROFILE FOR T

DO JLEV=1,KLEV
  ZUREL(JLEV)=_ZERO_
  ZVREL(JLEV)=_ZERO_
  ZTREL(JLEV)=PSTAT(JLEV)
ENDDO

!     1.3 MISE A ZERO DES FLUX
!         FLUXES SET TO ZERO


DO JLEV=KTDIA-1,KLEV
  DO JLON=KIDIA,KFDIA
    PSTRMU(JLON,JLEV)=_ZERO_
    PSTRMV(JLON,JLEV)=_ZERO_
    PFRMH (JLON,JLEV)=_ZERO_
  ENDDO
ENDDO

!*
!     ------------------------------------------------------------------
!     II - CALCUL DE LA TENDANCE MESOSPHERIQUE DE U, V, ET T

!          MESOSPHERIC TREND FOR U, V, AND T


DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZTENU(JLON,JLEV)= - PMESOU(JLEV)/&
     &(_ONE_+PMESOU(JLEV)*ZALPHA*TSPHY) * (PU(JLON,JLEV)-ZUREL(JLEV) )
    ZTENV(JLON,JLEV)= - PMESOU(JLEV)/&
     &(_ONE_+PMESOU(JLEV)*ZALPHA*TSPHY) * (PV(JLON,JLEV)-ZVREL(JLEV) )
    ZTENT(JLON,JLEV)= - PMESOT(JLEV)/&
     &(_ONE_+PMESOT(JLEV)*ZALPHA*TSPHY) * (PT(JLON,JLEV)-ZTREL(JLEV) )
  ENDDO
ENDDO

!*
!     ------------------------------------------------------------------
!     III - CALCUL DU FLUX, PAR INTEGRATION DE LA TENDANCE DE BAS EN HAUT
!           LES FLUX SONT SUPPOSES NULS AU DERNIER NIVEAU (KLEV) DU MODELE

!           THE FLUXES ARE CALCULATED BY VERTICAL INTEGRATION (FROM THE BOTTOM)
!           OF THE TREND. THEY ARE ASSUMED TO BE ZERO AT THE LAST LEVEL (KLEV)


DO JLEV=KLEV,KTDIA,-1
  DO JLON=KIDIA,KFDIA
    PSTRMU(JLON,JLEV-1)=PSTRMU(JLON,JLEV)&
     &+ ZRGI*ZTENU(JLON,JLEV)*PDELP(JLON,JLEV)
    PSTRMV(JLON,JLEV-1)=PSTRMV(JLON,JLEV)&
     &+ ZRGI*ZTENV(JLON,JLEV)*PDELP(JLON,JLEV)
    PFRMH (JLON,JLEV-1)=PFRMH (JLON,JLEV)&
     &+ ZRGI*ZTENT(JLON,JLEV)*PDELP(JLON,JLEV)&
     &*PCP(JLON,JLEV)
  ENDDO
ENDDO

RETURN
END SUBROUTINE ACDRME
