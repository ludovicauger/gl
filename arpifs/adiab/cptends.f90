      SUBROUTINE CPTENDS ( KPROMA, KSTART, KPROF, KFLEV, KCSS, PDT,
!-------------------------------------------------------------------------------
! - INPUT 2D .
     & PFPLCL, PFPLSL, PFPLCN, PFPLSN,
     & PFRSO, PFRTH,
! - INPUT 1D .
     & PALBNS1 ,PCT, PC1, PC2,
     & PFCHSP, PFCLL, PFCLN, PFCS, PFEVL, PFEVN, 
     & PFEVV , PFGEL, PFLWSP, PFONTE, PFTR,
     & PITM, PRHONS1, PRUISL, PRUISP, PRUISS, PSNS1, PVEG,
! - OUTPUT 1D .
     & PTDTS, PTDTP, PTDWS, PTDWP, PTDWPI, PTDWL, PTDSNS,
     & PTDALBNS, PTDRHONS )
!****
!     ------------------------------------------------------------------

!     ACTION DES PROCESSUS PHYSIQUES SUR LES CHAMPS AU SOL
!     INTERFACE AVEC LES PARAMETRISATIONS PHYSIQUES  (IALPP)
!     ------------------------------------------------------------------

!     BUT
!     ---
!      CALCUL DES TENDANCES PHYSIQUES
!      SUR - LA TEMPERATURE DU SOL
!          - LA TEMPERATURE PROFONDE
!          - LE RESERVOIR SUPERFICIEL
!          - LE RESERVOIR PROFOND
!          - LE RESERVOIR PROFOND DE GLACE
!          - LE RESERVOIR D'INTERCEPTION ( DANS LE CAS LSOLV )
!          - LE RESERVOIR DE NEIGE
!          - L'ALBEDO DE LA NEIGE
!          - LA DENSITE DE LA NEIGE


!     ARGUMENTS D ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : BORNE INITIALE HORIZONTALE DES CALCULS
!       KPROF : BORNE FINALE HORIZONTALE DES CALCULS
!       KFLEV : DIMENSION ET BORNE VERTICALE
!       KCSS  : NBRE DE COUCHES DANS LE SOL
!       PDT   : PAS DE TEMPS EFFECTIF

! --- INPUT 2D
!     --------
!       PFPLCL, PFPLSL, PFPLCN, PFPLSN (KPROMA,0:KFLEV): FLUX DE PRECIPITATIONS
!       PFRSO, PFRTH (IDEM): FLUX DE RAYONNEMENT

! --- INPUT 1D
!     --------
!       PALBNS1(KPROMA): ALBEDO DE LA NEIGE
!       PC1: COEFF. HYDRIQUE REPRESENTANT L'INTENSITE AVEC LAQUELLE
!               LES FLUX DE SURFACE PARTICIPENT A L'EVOLUTION DE WS (LSOLV).
!       PC2   : COEFF. HYDRIQUE TRADUISANT LA RAPIDITE DES TRANSFERTS D'EAU
!               ENTRE LES DEUX RESERVOIRS (LSOLV).
!       PCT   : COEFFICIENT THERMIQUE DU MILIEU SOL-VEGETATION.
!       PFCHSP (IDEM): FLUX DE CHALEUR DANS LE SOL
!       PFCLL, PFCLN (IDEM): FLUX DE CHALEUR LATENTE
!       PFCS  : FLUX DE CHALEUR SENSIBLE
!                     (DANS L HYPOTHSE OU PS NE VARIE PAS)
!       PFEVL,PFEVN : EVAPORATION DES RESERVOIRS EAU ET NEIGE
!       PFEVV  : FLUX D'EVAPOTRANSPIRATION (LSOLV).
!       PFGEL  : FLUX DE GEL DE L EAU DU SOL (LSOLV et LFGEL).
!       PFLWSP (IDEM): FLUX D EAU DANS LE SOL
!       PFONTE (KPROMA): FLUX DE FONTE DE NEIGE
!       PFTR   : FLUX DE TRANSPIRATION (LSOLV).
!       PITM (IDEM): INDICATEUR TERRE(1.)/MER(0.)
!       PRHONS1 (IDEM) : DENSITE DE LA NEIGE
!       PRUISL (IDEM):RUISSELLEMENT DU RESERVOIR D EAU SUPERFICIEL (LSOLV).
!       PRUISS, PRUISP (IDEM) : RUISSELLEMENT DES RESERVOIRS D EAU.
!       PSNS1  : RESERVOIR DE NEIGE.
!       PVEG   : PROPORTION DE SOL COUVERT PAR LA VEGETATION.

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTES UNIVERSELLES =  COMMON /YOMCST/ : RDAY,RLMLT
!       PROPRIETES DU SOL       =  COMMON /YOMPHY1/: RTINER
!       LOGIQUES DE LA PHYSIQUE =  COMMON /YOMPHY/ : LSOLV,LNEIGE,LFGEL

!     SORTIES
!     -------
!          PTDTS(KPROMA) : TENDANCE PHYSIQUE SUR LA TEMPERATURE DE SURFACE
!          PTDTP(IDEM,KCSS) :    "     "   SUR LA TEMPERATURE PROFONDE
!          PTDWS(IDEM) :    "     "   SUR LE RESERVOIR D'EAU SUPERFICIEL
!          PTDWP(IDEM) :    "     "   SUR LE RESERVOIR D'EAU PROFOND
!          PTDWPI(IDEM):    "     "   SUR LE RESERVOIR D'EAU PROFOND GELE
!          PTDWL(IDEM) :    "     "   SUR LE RESERVOIR D'EAU D'INTERCEPTION
!                                         SI LSOLV
!          PTDSNS(IDEM):    "     "   SUR LE RESERVOIR DE NEIGE (LNEIGE)
!          PTDALBNS(IDEM):  "     "   SUR L'ALBEDO DE LA NEIGE
!          PTDRHONS(IDEM):  "     "   SUR LA DENSITE DE LA NEIGE

!     AUTEUR:
!     ------- ERIC BAZILE  92/10 INSPIRE PAR J.NOILHAN ET A.JOLY
!             MODIFIE 94/10 PAR M. DEQUE (MODELE 4 TEMPERATURES SOL)

!     MODIFICATIONS:
!     --------------
!          95-01 Deux var. pronostiques supplementaires :
!                albedo et densite de la neige - H. Douville.
!          95-09 modif de l'interception foliaire - M. Deque 
!          95-12 modif de l'evolution albedo/densite neige - M. Deque 
!          97-02 soil inertia: PCT used also in .NOT.LSOLV case. - J.M. Piriou.
!          97-12 Gel de l'eau du sol. - E. Bazile


      USE YOMCST   , ONLY : RDAY     ,RLMLT
      USE YOMPHY   , ONLY : LNEIGE   ,LSNV     ,LSOLV    ,LFGEL
      USE YOMPHY1  , ONLY : SODELX   ,ALBMIN   ,RHOMAX   ,RHOMIN   ,
     &            RTINER   ,TOEXP    ,TOLIN    ,WNEW
      USE YOMPHY0  , ONLY : USUPRC

      IMPLICIT LOGICAL (L)


      REAL PFPLCL(KPROMA,0:KFLEV), PFPLCN(KPROMA,0:KFLEV),
     & PFPLSL(KPROMA,0:KFLEV), PFPLSN(KPROMA,0:KFLEV),
     & PFRSO (KPROMA,0:KFLEV), PFRTH (KPROMA,0:KFLEV)
      REAL PALBNS1(KPROMA),PCT(KPROMA),PC1(KPROMA),PC2(KPROMA),
     & PFCHSP(KPROMA,KCSS),
     & PFCLL(KPROMA),PFCLN(KPROMA),PFCS(KPROMA),PFGEL(KPROMA),
     & PFEVL(KPROMA),PFEVN(KPROMA),PFEVV(KPROMA),PFLWSP(KPROMA),
     & PFONTE(KPROMA),PFTR(KPROMA),PITM(KPROMA),
     & PRHONS1(KPROMA),PRUISL(KPROMA),
     & PRUISP(KPROMA),PRUISS(KPROMA),PSNS1(KPROMA),PVEG(KPROMA)
      REAL PTDTS(KPROMA),PTDTP(KPROMA,KCSS),
     & PTDWS(KPROMA),PTDWP(KPROMA),PTDWPI(KPROMA),
     & PTDWL(KPROMA),PTDSNS(KPROMA),
     & PTDALBNS(KPROMA),PTDRHONS(KPROMA)

!     ------------------------------------------------------------------
!     1.- CALCUL DES TENDANCES PHYSIQUES


      ZEPSN=1.E-3
      IF (LSOLV) THEN

!        CAS LSOLV ROUTINE ACDROV ACTIVE

!     ... DE LA TEMPERATURE PROFONDE :
!     -------------------------------

        DO JCSS=1,KCSS-1
          DO JROF = KSTART, KPROF
            PTDTP(JROF,JCSS) = PITM(JROF) * (SODELX(0)/SODELX(JCSS)) 
     &       *PCT(JROF)*(PFCHSP(JROF,JCSS)-PFCHSP(JROF,JCSS+1))
          ENDDO
        ENDDO
        DO JROF = KSTART, KPROF
          PTDTP(JROF,KCSS) = PITM(JROF) * (SODELX(0)/SODELX(KCSS))
     &     *PCT(JROF)*PFCHSP(JROF,KCSS)
        ENDDO
        DO JROF = KSTART, KPROF

          ZITS = PITM(JROF)/RDAY

!     ... DE LA TEMPERATURE DE SURFACE :
!     ---------------------------------

          PTDTS(JROF) = PITM(JROF) * PCT(JROF) * ( PFRSO(JROF,KFLEV) +
     &     PFRTH(JROF,KFLEV) + PFCS(JROF) + PFCLL(JROF) + PFCLN(JROF) -
     &     PFCHSP(JROF,1) - RLMLT * ( PFONTE(JROF)-PFGEL(JROF)) )

!     ... DU RESERVOIR D'INTERCEPTION:
!     --------------------------------

          ZVEG=PVEG(JROF)/(1.+USUPRC*PFPLCL(JROF,KFLEV))
          PTDWL(JROF) = PITM(JROF) * (
     &     ZVEG * (PFPLSL(JROF,KFLEV)+PFPLCL(JROF,KFLEV)) +
     &     PFEVV(JROF) - PFTR(JROF) - PRUISL(JROF) )

!     ... DU RESERVOIR SUPERFICIEL :
!     -----------------------------

          ZBFLO=(1.-ZVEG)*(PFPLSL(JROF,KFLEV)+PFPLCL(JROF,KFLEV))
     &     +PRUISL(JROF)+PFONTE(JROF)+PFEVL(JROF)-PFEVV(JROF)
          ZCI=PC2(JROF)*PDT*ZITS
          PTDWS(JROF) = PITM(JROF) * (
     &     (PC1(JROF)*ZBFLO-PFLWSP(JROF))/(1.+ZCI) - PRUISS(JROF) )

!     ... DU RESERVOIR PROFOND :
!     -------------------------

          PTDWP(JROF) = PITM(JROF) * 
     &     ( ZBFLO+PFTR(JROF)-PRUISP(JROF) - PFGEL(JROF) )

!     ... DU RESERVOIR PROFOND :
!     -------------------------

          IF (LFGEL) PTDWPI(JROF) = PITM(JROF) *  PFGEL(JROF)

        ENDDO
      ELSE

!        ROUTINE ACDRO ACTIVE

        DO JCSS=2,KCSS
          DO JROF = KSTART, KPROF
            PTDTP(JROF,JCSS) = 0
          ENDDO
        ENDDO

        DO JROF = KSTART, KPROF

!     ... DE LA TEMPERATURE DE SURFACE :
!     ---------------------------------

          PTDTS(JROF) = PITM(JROF) * PCT(JROF) * ( PFRSO(JROF,KFLEV) +
     &     PFRTH(JROF,KFLEV) + PFCS(JROF) + PFCLL(JROF) + PFCLN(JROF) -
     &     PFCHSP(JROF,1) - RLMLT * PFONTE(JROF) )

!     ... DE LA TEMPERATURE PROFONDE :
!     -------------------------------

          PTDTP(JROF,1) = PITM(JROF) * (PCT(JROF)/RTINER) *
     &     PFCHSP(JROF,1)

!     ... DU RESERVOIR SUPERFICIEL :
!     -----------------------------

          PTDWS(JROF) = PITM(JROF) * (
     &     PFPLSL(JROF,KFLEV) + PFPLCL(JROF,KFLEV) + PFONTE(JROF) -
     &     PRUISS(JROF) + PFEVL(JROF) - PFLWSP(JROF) )

!     ... DU RESERVOIR PROFOND :
!     -------------------------

          PTDWP(JROF) = PITM(JROF) * ( PFLWSP(JROF) - PRUISP(JROF) )

        ENDDO

      ENDIF

!     ... ET DES VARIABLES NEIGE EVENTUELLES:
!     --------------------------------------

      IF ( LNEIGE ) THEN
        DO JROF = KSTART, KPROF
          PTDSNS(JROF) = PITM(JROF) * ( PFPLCN(JROF,KFLEV) +
     &     PFPLSN(JROF,KFLEV) - PFONTE(JROF) + PFEVN(JROF) )
          IF (LSNV) THEN
            ZPRECN=PITM(JROF)*(PFPLCN(JROF,KFLEV)+PFPLSN(JROF,KFLEV))
            IF (PFONTE(JROF).GT.0.) THEN
              PTDALBNS(JROF) = -TOEXP*(PALBNS1(JROF)-ALBMIN)+ZPRECN
     &         /WNEW         
            ELSE
              PTDALBNS(JROF) = -TOLIN+ZPRECN/WNEW
            ENDIF
            ZTO3 = MIN(0.5/PDT,ZPRECN/MAX(PSNS1(JROF),ZEPSN))
            PTDRHONS(JROF)= -TOEXP*(PRHONS1(JROF)-RHOMAX)
     &         -ZTO3*(PRHONS1(JROF)-RHOMIN)
          ENDIF
        ENDDO
      ENDIF

!     ------------------------------------------------------------------
!     REMARQUE IMPORTANTE
!     -------------------
!      RESTE A TRAITER LA QUESTION DES CONDITIONS AUX LIMITES INFERIEURES
!      DE L ADVECTION VERTICALE
!      CE CALCUL DEPEND DES VARIABLES PHYSIQUES AU SOL
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPTENDS
