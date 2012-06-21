!----------------------------------------------------------------------
      SUBROUTINE CPWTS ( KPROMA, KSTART, KPROF, KCSS, PDT,
!----------------------------------------------------------------------
! - INPUT 1D
     &           PTDTS, PTDTP, PTDWS, PTDWP, PTDWPI, PTDWL, PTDSNS,
     &           PTDALBNS, PTDRHONS,
     &           PTPCLI, PWPCLI, PITM, PIVEG, 
! - IN/OUT 1D
     &           PTS1, PTP1, PWS1, PWP1, PWPI1, PWL1, PSNS1,
     &           PALBNS1, PRHONS1 )
!****
!     ------------------------------------------------------------------

!     EVOLUTION DES VARIABLES SOLS
!     ------------------------------------------------------------------

!     ARGUMENTS D ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : BORNE INITIALE HORIZONTALE DES CALCULS
!       KPROF  : BORNE FINALE HORIZONTALE DES CALCULS
!       KCSS   : NBRE DE COUCHES DANS LE SOL PROFOND
!       PDT    : PAS DE TEMPS EFFECTIF

! --- INPUT 1D
!     --------
!       PTDTS   (KPROMA): TENDANCE PHYSIQUE - TEMPERATURE DE SURFACE
!       PTDTP(KPROMA,KCSS):  "     "        - TEMPERATURE PROFONDE
!       PTDWS   (KPROMA):    "     "        - RESERVOIR D'EAU SUPERFICIEL
!       PTDWP   (KPROMA):    "     "        - RESERVOIR D'EAU PROFOND
!       PTDWPI  (KPROMA):    "     "        - RESERVOIR D'EAU PROFOND GELE
!                                       SI LSOLV ET LFGEL
!       PTDWL   (KPROMA):    "     "        - RESERVOIR D'EAU D'INTERCEPTION
!                                       SI LSOLV
!       PTDSNS  (KPROMA):    "     "        - RESERVOIR DE NEIGE
!                                       SI LNEIGE
!       PTDALBNS(KPROMA):    "     "        - ALBEDO DE LA NEIGE
!       PTDRHONS(KPROMA):    "     "        - DENSITE DE LA NEIGE
!                                       SI LSNV (ET LNEIGE)
!       PTPCLI  (KPROMA): TEMPERATURE CLIMATOLOGIQUE DU SOL PROFOND
!       PWPCLI  (KPROMA): RESERVOIR EAU CLIMATOLOGIQUE DU SOL PROFOND
!       PITM    (KPROMA): INDICATEUR TERRE (1.)/ MER (0.)
!       PIVEG   (KPROMA): INDICE DE VEGETATION DOMINANTE (LSOLV)

!     ARGUMENTS IMPLICITES
!     --------------------
!       INDICATEURS LOGIQUES    = COMMON /YOMPHY /: LSOLV,LNEIGE,LSNV,LFGEL
!       CONSTANTES UNIVERSELLES = COMMON /YOMCST /: RTT
!       PROPRIETES DU SOL       = COMMON /YOMPHY1/: OMTPRO,OMWPRO,TMERGL
!       CLIMAT                  = COMMON /YOMMCC/ : LMCCO2
!       NOMBRE DE CHAMPS 2D     = COMMON /YOMDPHY/: NVCLIP

!     SORTIES
!     -------
!       PTS1, PTP1, PWS1, PWP1, PWPI1, PWL1, PSNS1, PALBNS1, PRHONS1 :
!       CHAMPS DE SURFACE A FAIRE EVOLUER

!     IMPROVISE PAR
!     ------------- ERIC BAZILE 92/11 INSPIRE DE CPSP

!     AVEC LES MODIFS DE
!      Modified 91-02-28 by Michel Deque (Relaxation of deep soil values)
!      Modified 91-07-01 by Michel Deque (Limitation of sea-ice temperature)
!      Modified 94-10-17 by Michel Deque (4-layer soil temperature)
!      Modified 95-01-13 by H. Douville  (albedo et densite de la neige)
!      Modified 95-12-13 by Michel Deque (albedo et densite de la neige)
!      Modified 97-04-11 by Michel Deque (test de banquise)
!      Modified 97-06-06 by D. Giard     (correction du test sur NVCLIP)
!      Modified 97-12-08 by E. Bazile    (Gel de l'eau du sol)

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RTT
      USE YOMDPHY  , ONLY : NVCLIP
      USE YOMPHY   , ONLY : LNEIGE   ,LSNV     ,LSOLV    ,LFGEL
      USE YOMPHY1  , ONLY : ALBMAX   ,ALBMIN   ,OMTPRO   ,OMWPRO   ,
     &            RHOMAX   ,RHOMIN   ,NTVGLA
      USE YOMMCC   , ONLY : LMCC02

      IMPLICIT LOGICAL (L)


      REAL PTDTS(KPROMA), PTDTP(KPROMA,KCSS)
      REAL PTDWS(KPROMA), PTDWP(KPROMA), PTDWL(KPROMA)
      REAL PTDWPI(KPROMA)
      REAL PTDSNS(KPROMA), PTDALBNS(KPROMA), PTDRHONS(KPROMA)
      REAL PTPCLI(KPROMA), PWPCLI(KPROMA)
      REAL PITM(KPROMA), PIVEG(KPROMA) 
      REAL PTS1(KPROMA), PTP1(KPROMA,KCSS)
      REAL PWS1(KPROMA), PWP1(KPROMA), PWL1(KPROMA)
      REAL PWPI1(KPROMA)
      REAL PSNS1(KPROMA), PALBNS1(KPROMA), PRHONS1(KPROMA)

!*    ------------------------------------------------------------------
!     1.- CALCUL DES EVOLUTIONS


      ZEPSN=1.E-3
      DO JCSS = 1,KCSS
        DO JROF = KSTART,KPROF

!        TEMPERATURE PROFONDE
!        --------------------
          PTP1(JROF,JCSS) = PTP1(JROF,JCSS) + PDT * PTDTP(JROF,JCSS)
        ENDDO
      ENDDO

      DO JROF = KSTART,KPROF

!        TEMPERATURE DE SURFACE
!        ----------------------
        PTS1(JROF) = PTS1(JROF) + PDT * PTDTS(JROF)

!        TEMPERATURE PROFONDE
!        --------------------
        IF (NVCLIP .GE. 1) THEN
          PTP1(JROF,KCSS) = PTP1(JROF,KCSS) +
     &       PDT * PITM(JROF) * OMTPRO * (PTPCLI(JROF)-PTP1(JROF,KCSS))
        ENDIF

!        RESERVOIR SUPERFICIEL
!        ---------------------
        PWS1(JROF) = PWS1(JROF) + PDT * PTDWS(JROF)
        PWS1(JROF) = MAX(0.,PWS1(JROF))

      ENDDO

      IF (LSOLV) THEN
        DO JROF = KSTART,KPROF

!        RESERVOIR D'INTERCEPTION
!        ------------------------
          PWL1(JROF) = PWL1(JROF) + PDT * PTDWL(JROF)
          PWL1(JROF) = MAX(0.,PWL1(JROF))

!        RESERVOIR PROFOND
!        -----------------
          PWP1(JROF) = PWP1(JROF) + PDT * PTDWP(JROF)
          PWP1(JROF) = MAX(0.,PWP1(JROF))

!        RESERVOIR PROFOND GELE
!        ----------------------
          IF (LFGEL) THEN
            PWPI1(JROF) = PWPI1(JROF) + PDT * PTDWPI(JROF)
            PWPI1(JROF) = MAX(0.,PWPI1(JROF))
          ENDIF
        ENDDO
      ELSE
        DO JROF = KSTART,KPROF

!        RESERVOIR PROFOND
!        -----------------
          PWP1(JROF) = PWP1(JROF) + PDT * PTDWP(JROF)
          IF (NVCLIP .GE. 2) THEN
            PWP1(JROF) = PWP1(JROF) +
     &       PDT * PITM(JROF) * OMWPRO * (PWPCLI(JROF)-PWP1(JROF))
          ENDIF
        ENDDO
      ENDIF

!        VARIABLES NEIGE EVENTUELLES
!        ---------------------------
      IF ( LNEIGE ) THEN
        DO JROF = KSTART,KPROF
          PSNS1(JROF) = PSNS1(JROF) + PDT * PTDSNS(JROF)
          IF (LSOLV) THEN
            IF (NINT(PIVEG(JROF)).EQ.NTVGLA) THEN
              PSNS1(JROF) = MAX(ZEPSN,PSNS1(JROF))
            ENDIF
          ENDIF
          PSNS1(JROF) = MAX(0.,PSNS1(JROF))
          IF (LSNV) THEN
            IF (PSNS1(JROF).GT.0.) THEN
              PALBNS1(JROF) = PALBNS1(JROF)+PTDALBNS(JROF)*PDT
              PALBNS1(JROF) = MIN(MAX(PALBNS1(JROF),ALBMIN),ALBMAX)
            ELSE
              PALBNS1(JROF) = ALBMAX
            ENDIF
            IF (PSNS1(JROF).GT.0) THEN
              PRHONS1(JROF) = PRHONS1(JROF)+PTDRHONS(JROF)*PDT
              PRHONS1(JROF) = MIN(MAX(PRHONS1(JROF),RHOMIN),RHOMAX)
            ELSE
              PRHONS1(JROF) = RHOMIN
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!      PSEUDO FONTE BANQUISE

      IF (LMCC02 .AND. LSOLV) THEN
        ITVGLAM=10*NTVGLA+1
        DO JCSS = 1,KCSS
          DO JROF = KSTART,KPROF
            IF (NINT(10.*PIVEG(JROF)).EQ.ITVGLAM) THEN
!               ON SEA-ICE THE TEMPERATURE CANNOT EXCEED 273.16 K
!               OTHERWISE THE ICE MELTS TO MAINTAIN IT
              PTP1(JROF,JCSS) = MIN(PTP1(JROF,JCSS),RTT)
            ENDIF
          ENDDO
        ENDDO
        DO JROF = KSTART,KPROF
          IF (NINT(10.*PIVEG(JROF)).EQ.ITVGLAM) THEN
!               ON SEA-ICE THE TEMPERATURE CANNOT EXCEED 273.16 K
!               OTHERWISE THE ICE MELTS TO MAINTAIN IT
            PTS1(JROF) = MIN(PTS1(JROF),RTT)
          ENDIF
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE CPWTS
