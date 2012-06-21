!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACCLFP ( KIDIA,KFDIA,KLON,KLEV,PQ,PT,PQS,PTS,PLHL,PLHN,CDLOCK)
!  Variables 2D Input
!  Variables 1D Input
!  Variables 2D Out
! - LOCK ARGUMENTS .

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


#include "tsmbkind.h"

USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,&
            &RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
            &RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
            &RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : NDPSFI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON




CHARACTER*7 CDLOCK
REAL_B :: PT(KLON,KLEV),PQ(KLON,KLEV)
REAL_B :: PTS(KLON),PQS(KLON)
REAL_B :: PLHL(KLON,0:KLEV),PLHN(KLON,0:KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZCVMCD, ZDPSFI, ZQI, ZTI, ZTQ


#include "fcttrm.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ACCLFP ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

ZDPSFI = REAL( NDPSFI ,JPRB)
ZCVMCD = RCPV - RCPD

! --- LIMITE SUPERIEURE.
!     -----------------.
DO JLON=KIDIA,KFDIA
  ZTQ = ZCVMCD * PT(JLON,1)*(_ONE_ - ZDPSFI * PQ(JLON,1))
  PLHL(JLON,0) = -(FOLH(PT(JLON,1),_ZERO_) - ZTQ)
  PLHN(JLON,0) = -(FOLH(PT(JLON,1),_ONE_) - ZTQ)
ENDDO

! --- CALCULS NIVEAUX FLUX.
!     --------------------.
DO JLEV = 1 , KLEV-1
  DO JLON = KIDIA , KFDIA
    ZTI = _HALF_ * ( PT(JLON,JLEV) + PT(JLON,JLEV+1) )
    ZQI = _HALF_ * ( PQ(JLON,JLEV) + PQ(JLON,JLEV+1) )
    ZTQ= ZCVMCD * ZTI * (_ONE_ - ZDPSFI * ZQI)
    PLHL(JLON,JLEV) = -(FOLH(ZTI,_ZERO_) - ZTQ)
    PLHN(JLON,JLEV) = -(FOLH(ZTI,_ONE_) - ZTQ)
  ENDDO
ENDDO

! --- LIMITE INFERIEURE.
!     -----------------.
DO JLON=KIDIA,KFDIA
  ZTQ= ZCVMCD * PTS(JLON) * (_ONE_ - ZDPSFI * PQS(JLON))
  PLHL(JLON,KLEV) = -(FOLH(PTS(JLON),_ZERO_) - ZTQ)
  PLHN(JLON,KLEV) = -(FOLH(PTS(JLON),_ONE_) - ZTQ)
ENDDO

RETURN
END SUBROUTINE ACCLFP
