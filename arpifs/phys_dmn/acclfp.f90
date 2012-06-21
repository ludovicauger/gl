      SUBROUTINE ACCLFP ( KIDIA,KFDIA,KLON,KLEV,
!  Variables 2D Input
     &                    PQ,PT,
!  Variables 1D Input
     &                    PQS,PTS,
!  Variables 2D Out
     &                    PLHL,PLHN,
! - LOCK ARGUMENTS .
     &                    CDLOCK)

!     ------------------------------------------------------------------
!     CALCUL DES CHALEURS LATENTES DES FLUX DE PRECIPITATIONS POUR LA
!     CONSERVATION D'ENTHALPIE
!     ------------------------------------------------------------------

!     ARGUMENTS D'ENTREE.
!     ------------------.
!       KIDIA : DEBUT DE LA BOUCLE HORIZONTALE.
!       KFDIA : BORNE HORIZONTALE DES CALCULS.
!       KLON  : DIMENSION HORIZONTALE.
!       KLEV  : DIMENSION ET BORNE VERTICALE.

! - 2D (1:KLEV).
!   -----------.
!       PT : TEMPERATURE.
!       PQ : HUMIDITE SPECIFIQUE DE LA VAPEUR D'EAU.

! - 1D.
!   --.
!       PTS : TEMPERATURE DE SURFACE.
!       PQS : HUMIDITE SPECIFIQUE DE SURFACE.

! - ARGUMENTS DE SORTIE (0:KLEV).
!   ----------------------------.
!       PLHL : CHALEUR LATENTE LIQUIDE DE CONSERVATION D'ENTHALPIE.
!       PLHN : CHALEUR LATENTE SOLIDE  DE CONSERVATION D'ENTHALPIE.

! - ARGUMENTS IMPLICITES.
!   --------------------.
!       COMMON YOMCST : RCPD,RCPV
!       COMMON YOMPHY : NDPSFI
!       COMMON FCTTRM : FOLH

!     Methode.
!     --------

!     Auteur.
!     -------
!        E. Bazile.

!     Modifications.
!     --------------
!        97-08, PZx variables > Zx, introduce CDLOCK - J.M. Piriou.

!-----------------------------------------------------------------------


      USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,
     &            RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,
     &            RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,
     &            RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMPHY   , ONLY : NDPSFI

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PT(KLON,KLEV),PQ(KLON,KLEV)
      REAL PTS(KLON),PQS(KLON)
      REAL PLHL(KLON,0:KLEV),PLHN(KLON,0:KLEV)

#include "fcttrm.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'ACCLFP ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

      ZDPSFI = REAL( NDPSFI )
      ZCVMCD = RCPV - RCPD

! --- LIMITE SUPERIEURE.
!     -----------------.
      DO JLON=KIDIA,KFDIA
        ZTQ = ZCVMCD * PT(JLON,1)*
     &   (1. - ZDPSFI * PQ(JLON,1))
        PLHL(JLON,0) = -(FOLH(PT(JLON,1),0.) - ZTQ)
        PLHN(JLON,0) = -(FOLH(PT(JLON,1),1.) - ZTQ)
      ENDDO

! --- CALCULS NIVEAUX FLUX.
!     --------------------.
      DO JLEV = 1 , KLEV-1
        DO JLON = KIDIA , KFDIA
          ZTI = 0.5 * ( PT(JLON,JLEV) + PT(JLON,JLEV+1) )
          ZQI = 0.5 * ( PQ(JLON,JLEV) + PQ(JLON,JLEV+1) )
          ZTQ= ZCVMCD * ZTI * (1. - ZDPSFI * ZQI)
          PLHL(JLON,JLEV) = -(FOLH(ZTI,0.) - ZTQ)
          PLHN(JLON,JLEV) = -(FOLH(ZTI,1.) - ZTQ)
        ENDDO
      ENDDO

! --- LIMITE INFERIEURE.
!     -----------------.
      DO JLON=KIDIA,KFDIA
        ZTQ= ZCVMCD * PTS(JLON) * (1. - ZDPSFI * PQS(JLON))
        PLHL(JLON,KLEV) = -(FOLH(PTS(JLON),0.) - ZTQ)
        PLHN(JLON,KLEV) = -(FOLH(PTS(JLON),1.) - ZTQ)
      ENDDO

      RETURN
      END SUBROUTINE ACCLFP
