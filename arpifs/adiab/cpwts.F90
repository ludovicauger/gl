!----------------------------------------------------------------------
SUBROUTINE CPWTS ( KPROMA, KSTART, KPROF, KCSS, PDT,&
!----------------------------------------------------------------------
! - INPUT 1D
           &PTDTS, PTDTP, PTDWS, PTDWSI,&
           &PTDWP, PTDWPI, PTDWL, PTDSNS,&
           &PTDALBNS, PTDRHONS,&
           &PTPCLI, PWPCLI, PITM, PIVEG,&
! - IN/OUT 1D
           &PTS1, PTP1, PWS1, PWSI1, PWP1, PWPI1, PWL1, PSNS1,&
           &PALBNS1, PRHONS1 )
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
!       PTDWSI  (KPROMA):    "     "        - RESERVOIR D'EAU SUPERFICIEL GELEE
!                                       SI LSOLV ET LFGELS
!       PTDWP   (KPROMA):    "     "        - RESERVOIR D'EAU PROFOND
!       PTDWPI  (KPROMA):    "     "        - RESERVOIR D'EAU PROFOND GELEE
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
!       INDICATEURS LOGIQUES    = COMMON /YOMPHY /: LSOLV,LNEIGE,LSNV,LFGEL,
!                                                   LFGELS
!       CONSTANTES UNIVERSELLES = COMMON /YOMCST /: RTT
!       PROPRIETES DU SOL       = COMMON /YOMPHY1/: OMTPRO,OMWPRO,TMERGL
!       CLIMAT                  = COMMON /YOMMCC/ : LMCCO2
!       NOMBRE DE CHAMPS 2D     = COMMON /YOMDPHY/: NVCLIP

!     SORTIES
!     -------
!       PTS1, PTP1, PWS1, PWSI1, PWP1, PWPI1, PWL1, PSNS1, PALBNS1, PRHONS1:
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
!      Modified 99-01-04 by E. Bazile    (Gel de l'eau de surface)
!        R. El Khatib : 01-08-07 Pruning options
!      Modified 02-09-03 by E. Bazile    Schema de neige LVGSN.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RTT
USE YOMDPHY  , ONLY : NVCLIP
USE YOMPHY   , ONLY : LNEIGE   ,LSNV     ,LSOLV    ,LFGEL    ,LVGSN   
USE YOMPHY1  , ONLY : ALBMAX   ,ALBMIN   ,OMTPRO   ,OMWPRO   ,&
            &RHOMAX   ,RHOMIN   ,NTVGLA
USE YOMMCC   , ONLY : LMCC02


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCSS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY REAL SCALARS
REAL_B :: PDT




REAL_B :: PTDTS(KPROMA), PTDTP(KPROMA,KCSS)
REAL_B :: PTDWS(KPROMA), PTDWP(KPROMA), PTDWL(KPROMA)
REAL_B :: PTDWPI(KPROMA), PTDWSI(KPROMA)
REAL_B :: PTDSNS(KPROMA), PTDALBNS(KPROMA), PTDRHONS(KPROMA)
REAL_B :: PTPCLI(KPROMA), PWPCLI(KPROMA)
REAL_B :: PITM(KPROMA), PIVEG(KPROMA)
REAL_B :: PTS1(KPROMA), PTP1(KPROMA,KCSS)
REAL_B :: PWS1(KPROMA), PWP1(KPROMA), PWL1(KPROMA)
REAL_B :: PWPI1(KPROMA), PWSI1(KPROMA)
REAL_B :: PSNS1(KPROMA), PALBNS1(KPROMA), PRHONS1(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ITVGLAM, JCSS, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZEPSN


!*    ------------------------------------------------------------------
!     1.- CALCUL DES EVOLUTIONS


ZEPSN=1.E-3_JPRB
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
  IF (NVCLIP  >=  1) THEN
    PTP1(JROF,KCSS) = PTP1(JROF,KCSS) +&
     &PDT * PITM(JROF) * OMTPRO * (PTPCLI(JROF)-PTP1(JROF,KCSS))
  ENDIF

!        RESERVOIR SUPERFICIEL
!        ---------------------
  PWS1(JROF) = PWS1(JROF) + PDT * PTDWS(JROF)
  PWS1(JROF) = MAX(_ZERO_,PWS1(JROF))

ENDDO

IF (LSOLV) THEN
  DO JROF = KSTART,KPROF

!        RESERVOIR D'INTERCEPTION
!        ------------------------
    PWL1(JROF) = PWL1(JROF) + PDT * PTDWL(JROF)
    PWL1(JROF) = MAX(_ZERO_,PWL1(JROF))

!        RESERVOIR PROFOND
!        -----------------
    PWP1(JROF) = PWP1(JROF) + PDT * PTDWP(JROF)
    PWP1(JROF) = MAX(_ZERO_,PWP1(JROF))

!        RESERVOIR PROFOND GELE
!        ----------------------
    IF (LFGEL) THEN
      PWPI1(JROF) = PWPI1(JROF) + PDT * PTDWPI(JROF)
      PWPI1(JROF) = MAX(_ZERO_,PWPI1(JROF))
      PWSI1(JROF) = PWSI1(JROF) + PDT * PTDWSI(JROF)
      PWSI1(JROF) = MAX(_ZERO_,PWSI1(JROF))
    ENDIF
  ENDDO
ELSE
  DO JROF = KSTART,KPROF

!        RESERVOIR PROFOND
!        -----------------
    PWP1(JROF) = PWP1(JROF) + PDT * PTDWP(JROF)
    IF (NVCLIP  >=  2) THEN
      PWP1(JROF) = PWP1(JROF) +&
       &PDT * PITM(JROF) * OMWPRO * (PWPCLI(JROF)-PWP1(JROF))
    ENDIF
  ENDDO
ENDIF

!        VARIABLES NEIGE EVENTUELLES
!        ---------------------------
IF ( LNEIGE ) THEN
  DO JROF = KSTART,KPROF
    PSNS1(JROF) = PSNS1(JROF) + PDT * PTDSNS(JROF)
    IF (LSOLV) THEN
      IF (NINT(PIVEG(JROF)) == NTVGLA) THEN
        PSNS1(JROF) = MAX(ZEPSN,PSNS1(JROF))
      ENDIF
    ENDIF
    PSNS1(JROF) = MAX(_ZERO_,PSNS1(JROF))
    IF (LSNV.OR.LVGSN) THEN
      IF (PSNS1(JROF) > _ZERO_) THEN
        PALBNS1(JROF) = PALBNS1(JROF)+PTDALBNS(JROF)*PDT
        PALBNS1(JROF) = MIN(MAX(PALBNS1(JROF),ALBMIN),ALBMAX)
      ELSE
        PALBNS1(JROF) = ALBMAX
      ENDIF
      IF (PSNS1(JROF) > 0) THEN
        PRHONS1(JROF) = PRHONS1(JROF)+PTDRHONS(JROF)*PDT
        PRHONS1(JROF) = MIN(MAX(PRHONS1(JROF),RHOMIN),RHOMAX)
      ELSE
        PRHONS1(JROF) = RHOMIN
      ENDIF
    ENDIF
  ENDDO
ENDIF

!      PSEUDO FONTE BANQUISE

IF (LMCC02.AND. LSOLV) THEN
  ITVGLAM=10*NTVGLA+1
  DO JCSS = 1,KCSS
    DO JROF = KSTART,KPROF
      IF (NINT(10._JPRB*PIVEG(JROF)) == ITVGLAM) THEN
!               ON SEA-ICE THE TEMPERATURE CANNOT EXCEED 273.16 K
!               OTHERWISE THE ICE MELTS TO MAINTAIN IT
        PTP1(JROF,JCSS) = MIN(PTP1(JROF,JCSS),RTT)
      ENDIF
    ENDDO
  ENDDO
  DO JROF = KSTART,KPROF
    IF (NINT(10._JPRB*PIVEG(JROF)) == ITVGLAM) THEN
!               ON SEA-ICE THE TEMPERATURE CANNOT EXCEED 273.16 K
!               OTHERWISE THE ICE MELTS TO MAINTAIN IT
      PTS1(JROF) = MIN(PTS1(JROF),RTT)
    ENDIF
  ENDDO
ENDIF

RETURN
END SUBROUTINE CPWTS
