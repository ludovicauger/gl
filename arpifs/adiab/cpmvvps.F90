SUBROUTINE CPMVVPS (KPROMA, KSTART, KPROF, KFLEV, PDT,&
!  Variables 2D Input
 &PFP, PRDELP0, PALPH, PLNPR,&
!  Variables 1D Input
 &PRES, PFEVL, PFEVN,&
!  Variables 2D In/Out
 &PEVEL, PSDVBC, PSDFI, PVVEL, PSPT1 )

!     ------------------------------------------------------------------
!     MODIFICATION DE LA VITESSE VERTICALE ET DE LA PRESSION DE SURFACE
!     DANS LE CAS NDPSFI = 1.
!     ------------------------------------------------------------------


!      VOIR DOCUMENTATION, INTERFACE PHYSICO-DYNAMIQUE
!                            -----------------

!     ARGUMENTS D ENTREE.
!     ------------------.
!       KPROMA : DIMENSION HORIZONTALE.
!       KSTART : DEBUT DE LA BOUCLE HORIZONTALE.
!       KPROF : BORNE HORIZONTALE DES CALCULS.
!       KFLEV : DIMENSION ET BORNE VERTICALE.
!       PDT   : Delta t (SL2TL or first timestep) or 2 Delta t.

! --- INPUT 2D.
!     --------.
!       PFP : FLUX TOTAL DE PRECIPITATIONS LIQUIDES ET NEIGEUSES.
!       PRDELP0 (KPROMA,KFLEV) : 1/EPAISSEUR DES COUCHES POUR CALCUL DE W.
!       PALPH, PLNPR (IDEM) : FONCTIONS DE LA PRESSION VOIR CPG.

! --- INPUT 1D.
!     --------.
!       PRES : PRESSION DE SURFACE A L'INSTANT OU EST CALCULEE LA PHYSIQUE.
!              Surface pressure at the same instant as non lagged physics.
!       PFEVL, PFEVN ( IDEM) : FLUX D'EVAPORATION.

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTES UNIVERSELLES = COMMON /YOMCST/: RG
!       DECOUPAGE VERTICAL      = COMMON /YOMGEM/: VBH
!       YOMGEM UTILISE YOMDIM,PARDIM

!     SORTIES
!     -------
!       PEVEL (KPROMA,0:KFLEV) : VITESSE VERTICALE GENERALISEE.
!       PSDVBC (IDEM) : Integral of divergence term, including
!                       the "lrubc" and "delta m=1" contributions
!                       of (etadot DP/DETA), but not the
!                       "delta m=1" physics.
!       PSDFI (IDEM)  : Integral of divergence term, including
!                       the "lrubc" and "delta m=1" contributions
!                       of (etadot DP/DETA), and the
!                       "delta m=1" physics.
!       PVVEL ( IDEM ) : OMEGA/P.
!       PSPT1 (KPROMA) : surface pressure or log of pressure buffer.

!     AUTEUR : E.BAZILE  JUIN 93.
!     ------

!     INSPIRE DE CPATY ECRIT EN SON TEMPS PAR A.JOLY

!     Modifications:
!     --------------
!      Modified by K. YESSAD (Nov 1999): additional dummy arguments.
!       - "psdiv" replaced by the couple "(psdvbc,psdfi)".
!       - add physics to "pspt1" is done in this routine.

!    ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMGEM   , ONLY : VBH
USE YOMCST   , ONLY : RG
USE YOMDYN   , ONLY : NLOSP



IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN)  :: KPROMA
INTEGER_M,INTENT(IN)  :: KSTART
INTEGER_M,INTENT(IN)  :: KPROF
INTEGER_M,INTENT(IN)  :: KFLEV
REAL_B,INTENT(IN)     :: PDT
REAL_B,INTENT(IN)     :: PFP(KPROMA,0:KFLEV)
REAL_B,INTENT(IN)     :: PRDELP0(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PALPH(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PLNPR(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PRES(KPROMA)
REAL_B,INTENT(IN)     :: PFEVL(KPROMA)
REAL_B,INTENT(IN)     :: PFEVN(KPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT)  :: PSDVBC(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT)  :: PSDFI(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT)  :: PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT)  :: PSPT1(KPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL ARRAYS:
REAL_B :: ZLIMS(KPROMA)
REAL_B :: ZFE(KPROMA)


!     ------------------------------------------------------------------
!     1. - MODIFICATION DE LA VITESSE VERTICALE ET TENDANCE DE PS
!     ------------------------------------------------------------------
!        CONDITION A LA LIMITE INFERIEURE
DO JROF = KSTART, KPROF
! * ZFE : FLUX D EVAPORATION TOTAL
  ZFE(JROF) = PFEVL(JROF) + PFEVN(JROF)
  ZLIMS(JROF) =  ZFE(JROF) + PFP(JROF,KFLEV)
  PEVEL(JROF,KFLEV) = PEVEL(JROF,KFLEV) + RG*ZFE(JROF)
  PSDVBC(JROF,KFLEV) = PSDVBC(JROF,KFLEV) + RG*ZFE(JROF)
  PSDFI(JROF,KFLEV) = PSDFI(JROF,KFLEV) + RG*ZLIMS(JROF)
ENDDO
DO JLEV = 1, KFLEV-1
  DO JROF = KSTART, KPROF
    PEVEL(JROF,JLEV) = PEVEL(JROF,JLEV) + RG*( VBH(JLEV)*&
     &ZLIMS(JROF) - PFP(JROF,JLEV) )
    PSDVBC(JROF,JLEV)= PSDVBC(JROF,JLEV) + RG*VBH(JLEV)*ZFE(JROF)
    PSDFI(JROF,JLEV) = PSDFI(JROF,JLEV) + RG*VBH(JLEV)*ZLIMS(JROF)
  ENDDO
ENDDO

!    ------------------------------------------------------------------
!     2. - MODIFICATION DE (OMEGA/P)
!    ------------------------------------------------------------------
DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
    PVVEL(JROF,JLEV) = PVVEL(JROF,JLEV) - PRDELP0(JROF,JLEV)*&
     &RG*( PLNPR(JROF,JLEV)*PFP(JROF,JLEV-1) +&
     &PALPH(JROF,JLEV)*( PFP(JROF,JLEV)-PFP(JROF,JLEV-1) ) )
  ENDDO
ENDDO

!    ------------------------------------------------------------------
!     3. - AJOUT DE LA PHYSIQUE DANS PSPT1.
!          ADD PHYSICS TO PSPT1.
!    ------------------------------------------------------------------

IF (NLOSP == 0) THEN
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
   & -PDT*RG*PFP(KSTART:KPROF,KFLEV)/PRES(KSTART:KPROF)
ELSEIF (NLOSP == 1) THEN
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)-PDT*RG*PFP(KSTART:KPROF,KFLEV)
ENDIF

RETURN
END SUBROUTINE CPMVVPS
