      SUBROUTINE CPMVVPS (KPROMA, KSTART, KPROF, KFLEV,
!  Variables 2D Input
     & PFP, PRDELP0, PALPH, PLNPR,
!  Variables 1D Input
     & PFEVL, PFEVN,
!  Variables 2D In/Out
     & PEVEL, PSDIV,PVVEL )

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

! --- INPUT 2D.
!     --------.
!       PFP : FLUX TOTAL DE PRECIPITATIONS LIQUIDES ET NEIGEUSES.
!       PRDELP0 (KPROMA,KFLEV) : 1/EPAISSEUR DES COUCHES POUR CALCUL DE W.
!       PALPH, PLNPR (IDEM) : FONCTIONS DE LA PRESSION VOIR CPG.

! --- INPUT 1D.
!     --------.
!       PFEVL, PFEVN ( IDEM) : FLUX D'EVAPORATION.

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTES UNIVERSELLES = COMMON /YOMCST/: RG
!       DECOUPAGE VERTICAL      = COMMON /YOMGEM/: VBH
!       YOMGEM UTILISE YOMDIM,PARDIM

!     SORTIES
!     -------
!       PEVEL (KPROMA,0:KFLEV) : VITESSE VERTICALE GENERALISEE.
!       PSDIV (IDEM) : - TENDANCE DE PRESSION SOL.
!       PVVEL ( IDEM ) : OMEGA/P.

!     AUTEUR : E.BAZILE  JUIN 93.
!     ------

!     INSPIRE DE CPATY ECRIT EN SON TEMPS PAR A.JOLY



      USE YOMGEM   , ONLY : VBH
      USE YOMCST   , ONLY : RG


      REAL PFP(KPROMA,0:KFLEV),PRDELP0(KPROMA,KFLEV),
     & PALPH(KPROMA,KFLEV),PLNPR(KPROMA,KFLEV)
      REAL PFEVL(KPROMA), PFEVN(KPROMA)
      REAL PEVEL(KPROMA,0:KFLEV),PSDIV(KPROMA,0:KFLEV),
     & PVVEL(KPROMA,KFLEV)

      REAL ZLIMS(KPROMA)

!     ------------------------------------------------------------------
!     1. - MODIFICATION DE LA VITESSE VERTICALE ET TENDANCE DE PS
!     ------------------------------------------------------------------
!        CONDITION A LA LIMITE INFERIEURE
      DO JROF = KSTART, KPROF
!        ZFE : FLUX D EVAPORATION TOTAL
        ZFE = PFEVL(JROF) + PFEVN(JROF)
        ZLIMS(JROF) =  ZFE + PFP(JROF,KFLEV)
        PEVEL(JROF,KFLEV) = PEVEL(JROF,KFLEV) + RG*ZFE
        PSDIV(JROF,KFLEV) = PSDIV(JROF,KFLEV) + RG*ZLIMS(JROF)
      ENDDO
      DO JLEV = 1, KFLEV-1
        DO JROF = KSTART, KPROF
          PEVEL(JROF,JLEV) = PEVEL(JROF,JLEV) + RG*( VBH(JLEV)*
     &     ZLIMS(JROF) - PFP(JROF,JLEV) )
          PSDIV(JROF,JLEV) = PSDIV(JROF,JLEV) + RG*VBH(JLEV)*ZLIMS(JROF)
        ENDDO
      ENDDO

!    ------------------------------------------------------------------
!     2. - MODIFICATION DE (OMEGA/P)
!    ------------------------------------------------------------------
      DO JLEV = 1, KFLEV
        DO JROF = KSTART, KPROF
          PVVEL(JROF,JLEV) = PVVEL(JROF,JLEV) - PRDELP0(JROF,JLEV)*
     &     RG*( PLNPR(JROF,JLEV)*PFP(JROF,JLEV-1) +
     &     PALPH(JROF,JLEV)*( PFP(JROF,JLEV)-PFP(JROF,JLEV-1) ) )
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CPMVVPS
