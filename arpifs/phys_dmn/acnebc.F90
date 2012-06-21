!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACNEBC ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PFPLCL,PFPLCN,KNLAB,&
! - INPUT  1D .
                    &KNND,&
! - OUTPUT 1D .
                    &PNEBH,&
! - LOCK ARGUMENTS .
                    &CDLOCK)

!**** *ACNEBC * - CALCUL DE LA NEBULOSITE CONVECTIVE.

!     Sujet.
!     ------
!     - ROUTINE DE CALCUL ACTIF .
!       CALCUL DE LA NEBULOSITE CONVECTIVE A PARTIR DU FLUX DE
!       PRECIPITATION ET DE L'INDICE DE STABILITE VERTICALE .
!     - COMPUTATION OF THE CONVECTIVE CLOUDINESS AS A FUNCTION OF THE
!       PRECIPITATION FLUX AND OF THE VERTICAL STABILITY INDEX .

!**   Interface.
!     ----------
!        *CALL* *ACNEBC*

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
! KNEBH      : NOMBRE DE CHAMPS DE NEBULOSITE PSEUDO-HISTORIQUE.


! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PFPLCL     : PRECIPITATIONS CONVECTIVES SOUS FORME LIQUIDE.
! PFPLCN     : PRECIPITATIONS CONVECTIVES SOUS FORME NEIGE.

! - 2D (1:KLEV) .

! KNLAB      : INDICE D'INSTABILITE CONVECT. (1 DANS LE NUAGE, 0 SINON).

! - 1D (DIAGNOSTIQUE) .

! KNND       : OCCURRENCE DE PRECIPITATIONS CONVECTIVES.

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

! - 1D (PROGNOSTIQUE) .

! PNEBH(-,3) : NEBULOSITE PSEUDO-HISTORIQUE.
!                1. NEBULOSITE CONVECTIVE TOTALE.
!                2. SOMMET DU NUAGE CONVECTIF.
!                3. BASE DU NUAGE CONVECTIF.

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMCST /
! COMMON/YOMPHY0/

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-06, M. Deque.

!     Modifications.
!     --------------

!        97-08, PZx variables > Zx, introduce CDLOCK - J.M. Piriou.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY0  , ONLY : SNNBCO   ,SPNBCO   ,SXNBCO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNEBH
INTEGER_M :: KTDIA




CHARACTER*7 CDLOCK
REAL_B :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PNEBH(KLON,KNEBH)
INTEGER_M :: KNLAB(KLON,KLEV),KNND(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ACNEBC ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!*
!     ------------------------------------------------------------------
!     I - CALCUL DE LA NEBULOSITE TOTALE.

!         COMPUTATION OF THE TOTAL CLOUD COVER.


DO JLON=KIDIA,KFDIA
  PNEBH(JLON,1)=KNND(JLON)*MIN(SXNBCO,SNNBCO+SPNBCO &
   &*(PFPLCL(JLON,KLEV)+PFPLCN(JLON,KLEV)))
  PNEBH(JLON,2)=_ZERO_
  PNEBH(JLON,3)=_ZERO_
ENDDO
DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    PNEBH(JLON,2)=MAX(PNEBH(JLON,2),(_ONE_-PNEBH(JLON,2))&
     &*REAL(JLEV*KNLAB(JLON,JLEV),JPRB))
    PNEBH(JLON,3)=MAX(PNEBH(JLON,3),REAL(JLEV*KNLAB(JLON,JLEV),JPRB))
  ENDDO
ENDDO

RETURN
END SUBROUTINE ACNEBC
