      SUBROUTINE CPUTQYS ( KPROMA, KSTART, KPROF, KFLEV, PDT,
!  Variables 2D Input
     &           PTENDH, PTENDQ, PTENDU, PTENDV,
     &           PCP9, PDELP9, PTT9, PUT9, PVT9,
!  Variables 2D In/Out
     &           PFDIS,PTT1, PQT1, PUT1, PVT1 )

!     ------------------------------------
!**** *CPUTQYS*  EVOLUTION DE T, VENT , Q 
!     ------------------------------------

!     ARGUMENTS D'ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : DEBUT DE LA BOUCLE HORIZONTALE
!       KPROF : BORNE HORIZONTALE DES CALCULS
!       KFLEV : DIMENSION ET BORNE VERTICALE
!       PDT : PAS DE TEMPS EFFECTIF

!       PTENDH (KPROMA,KFLEV) : TENDANCE DE L'ENTHALPIE
!       PTENDQ ( IDEM ) : TENDANCE DE L'EAU VAPEUR
!       PTENDU, PTENDV (KPROMA,KFLEV) : TENDANCE DU VENT
!       PCP9 ( IDEM ) : CHALEUR SPECIFIQUE A T=9
!       PDELP9 ( IDEM ) : EPAISSEUR DE LA COUCHE A T=9
!       PTT9, PUT9, PVT9 (IDEM) : ETAT THERMODYNAMIQUE A T=9

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTS UNIVERSELLES  = COMMON /YOMCST/:  RG,RCPD,RCPV,RCS,RCW

!     SORTIES
!     -------
!       PTT1, PQT1 (KPROMA,KFLEV): VARIABLES A FAIRE EVOLUER
!       PUT1, PVT1 (IDEM)    : VENT A FAIRE EVOLUER
!       PFDIS(KPROMA,0:KFLEV): FLUX ENTHALPIE DU A LA DISSIPATION EC

!      02/01/92  Bonne Annee
!        Rediger par E.Bazile .
!      18/06/92 Modification par C.Dreveton (ajout PFDIS)
!      22/06/93 Modification par E.Bazile (ajout de l'eau liquide et solide )
!      07/03/95 Modification par E.Bazile (Optimisation des calculs)
!      04/12/95 M.Janiskova - simplification for simplified phys.par 
!                             (exclusion QI, QL)



      USE YOMCST   , ONLY : RG       ,RCPD     ,RCPV

      IMPLICIT LOGICAL (L)


      REAL PTENDH(KPROMA,KFLEV), PTENDQ(KPROMA,KFLEV),
     & PTENDU(KPROMA,KFLEV), PTENDV(KPROMA,KFLEV)
      REAL PCP9(KPROMA,KFLEV), PTT9(KPROMA,KFLEV),
     & PDELP9(KPROMA,KFLEV),
     & PUT9(KPROMA,KFLEV), PVT9(KPROMA,KFLEV)
      REAL PTT1(KPROMA,KFLEV), PQT1(KPROMA,KFLEV),
     & PUT1(KPROMA,KFLEV), PVT1(KPROMA,KFLEV)
      REAL PFDIS(KPROMA,0:KFLEV)

!  ------------------------------------------------------------
!   1. CALCUL DE L'EVOLUTION DU VENT , DE Q ET DE LA TEMPERATURE
!  ------------------------------------------------------------

      IF (PDT.LE.0.) THEN
        ZFLAG=0.
        ZRDT= 0.
      ELSE
        ZFLAG=1.
        ZRDT= 1./PDT
      ENDIF
      ZRRG   = 1./RG
      DO JROF=KSTART,KPROF
        PFDIS(JROF,0)=0.
      ENDDO
      DO JLEV = 1, KFLEV
        DO JROF = KSTART, KPROF

          PUT1(JROF,JLEV) = PUT1(JROF,JLEV) + PDT * PTENDU(JROF,JLEV)
          PVT1(JROF,JLEV) = PVT1(JROF,JLEV) + PDT * PTENDV(JROF,JLEV)
          PQT1(JROF,JLEV) = PQT1(JROF,JLEV) + PDT * PTENDQ(JROF,JLEV)

          ZTDCP = (RCPV - RCPD) * PTENDQ(JROF,JLEV)

          ZCPF = 1. / ( PCP9(JROF,JLEV) + PDT * ZTDCP )

          ZDEC = PDT * ( PUT9(JROF,JLEV)*PTENDU(JROF,JLEV) +
     &     PVT9(JROF,JLEV)*PTENDV(JROF,JLEV) + 0.5 * PDT * (
     &     (PTENDU(JROF,JLEV))**2 + (PTENDV(JROF,JLEV))**2 ))
          ZH9 = PCP9(JROF,JLEV) * PTT9(JROF,JLEV)

          PTT1(JROF,JLEV) = PTT1(JROF,JLEV) + ( ZCPF * ( ZH9 - ZDEC
     &     + PDT * PTENDH(JROF,JLEV) ) - PTT9(JROF,JLEV) ) * ZFLAG
          PFDIS(JROF,JLEV)= PFDIS(JROF,JLEV-1)
     &     + ZRDT*ZRRG*PDELP9(JROF,JLEV)*ZDEC
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CPUTQYS
