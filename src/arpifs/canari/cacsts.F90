!option! -O nomove
SUBROUTINE CACSTS(KPROMA,KNBPT,KTASK,PT2INC,PH2INC,PGP,PGELAT,PGELAM,PGEMU)
!****---------------------------------------------------------------------------
!****   CACSTS : INITIALISE LES CHAMPS DE SURFACE
!****   ------
!****  Auteurs :   CB 01/91, BU 05/92, VC 05/93, DG 03/94, PA 09/95, DG 05/96
!****      Mod : E. Bazile 01/97 Soustraction du biais moyen de temperature
!****                            et/ou d'humidite pour les increments utilises
!****                            pour l'analyse de l'eau du sol
!****      Mod : D. Giard  03/99 ACSOL -> ACSOLW
!****            E. Bazile , F. Bouyssel : Remplacement du logique LLLACW par
!****                une fonction continue ZDACW (LSOLV).
!****      Mod : F. Taillefer 09/02 : mise a jour constantes surface selon SST
!****      Mod : F. Bouyssel 02/04 : Seuil utilisant l'angle zenithal solaire
!****---------------------------------------------------------------------------
!**  BUT : INITIALISE LES CHAMPS DE SURFACE PROGNOSTIQUES
!**  ---
!**  SEQUENCE D'APPEL :
!**  ----------------
!**        CALL CACSTS(KPROMA,KNBPT,KTASK,PT2INC,PH2INC,PGP,PGELAT,PGELAM,PGEMU)

!**  ARGUMENTS D'ENTREE :
!**  ------------------
!**        - IMPLICITE - COMMONS  YOMDPHY YOMCST YOMPHY YOMPHY1
!**                               QACLIM  QACTEX YOMDAG QACVEG
!**                               PTRGPD  PTRGP0 .
!**        - EXPLICITE - KPROMA : surdimensionnement horizontal
!**                      KNBPT  : nombre reel de points traites
!**                      KTASK  : numero de la tache (multitasking)
!**                      PT2INC : increment d'analyse de T2m
!**                      PH2INC : increment d'analyse de Hu2m
!**                      PGP    : buffer des champs pdg de l'analyse
!**                      PGELAM, PGELAT, PGEMU : coordonnees geographiques

!**  ARGUMENTS DE SORTIE : - IMPLICITE - COMMON PTRGP0.
!**  -------------------

!**  COMMONS UTILISES : - PTRGPD - CHAMPS GEOGRAPHIQUES DE LA PHYSIQUE.
!**  ----------------   - PTRGP0 - CHAMPS PHYSIQUES INITIALISES.
!**                     - YOMDPHY- DIMENSIONS DES TABLEAUX DE LA PHYSIQUE.
!**                     - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.
!**                     - YOMPHY - CLES DE LA PHYSIQUE.
!**                     - YOMDAG - DATE, ECHEANCE ET TYPE DE L'EBAUCHE.
!**                     - YOMPHY1- CONSTANTES PHYSIQUES DU SOL.
!**                     - QACLIM - CLEF D'EXISTENCE DES CHAMPS CLIM.
!**                     - QACTEX - CLES DE L'ANALYSE.
!**                     - QACVEG - CONTROLE DE L'ANALYSE DE SURFACE AVEC ISBA.

!**  EXTERNES : FCTVEG - ACSOLW - TSL
!**  --------

!**  ALGORITHME : - INITIALISE LA TEMPERATURE DE SURFACE.
!**  ----------   - INITIALISE LA TEMPERATURE PROFONDE.
!**               - INITIALISE LE RESERVOIR DE SURFACE.
!**               - INITIALISE LE RESERVOIR PROFOND.
!**               - CORRIGE LA QUANTITE DE NEIGE.
!***-----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDPHY  , ONLY : NGP      ,NCSS
USE YOMCST   , ONLY : RPI      ,RTT      ,RG
USE YOMPHY   , ONLY : LSOLV    ,LFGEL
USE YOMPHY1  , ONLY : SODELX   ,GCONV    ,RD1      ,RTINER   ,          &
 & WCRIN    ,WPMX     ,WSMX     ,NTVGLA   ,TMERGL   ,&
 & RZHZ0G
USE YOMDAG   , ONLY : NECHGU
USE YOMCLI   , ONLY : SALBB    ,SALBM    ,SEMIB    ,SEMIM    , &
 & SZZ0B
USE QACLIM   , ONLY : LCLIM
USE QACTEX   , ONLY : LAESNM   ,LAEICS   ,RCLIMCA  ,RCLISST
USE QACVEG   , ONLY : VGAT1    ,VGAT2    ,VGAT3    ,VGAH1    ,          &
 & VGAH2    ,VGAH3    ,VGBT1    ,VGBT2    ,VGBT3    ,&
 & VGBH1    ,VGBH2    ,VGBH3    ,VGCT1    ,VGCT2    ,&
 & VGCH1    ,VGCH2    ,SIGT2MP  ,SIGHP1   ,SIGHP2   ,&
 & SIGT2MR  ,SIGH2MR  ,                              &
 & ADWR     ,NLISSEW  ,LSGOBS   ,LIMVEG   ,MINDJ    ,&
 & V10MX    ,SPRECIP  ,SWFC     ,LHUMID   ,LISSEW   ,&
 & SIGT2MO  ,SIGH2MO  ,ANEBUL   ,NNEBUL   ,SNEIGT   ,&
 & NNEIGT   ,SNEIGW   ,NNEIGW   ,SCOEFT   ,SCOEFH   ,&
 & RCLIMTS  ,RCLIMTP  ,RCLIMWS  ,RCLIMWP  ,RCLIMN   ,&
 & RCLIMV   ,SEVAP    ,SICE     ,SMU0  
USE PTRGP0   , ONLY : MXTRP20  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,          &
 & MTRENU0  ,MWRENU0  ,MCANRI0  
USE PTRGPD   , ONLY :    MVFITM   ,MVFVEG   ,MVVIVEG  ,          &
 & MVVRSMIN ,MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,&
 & MVXTSC   ,MVXSNO   ,MVXPWS   ,MVXPWP   ,MVXTPC   ,&
 & MVFALBF  ,MVFEMISF ,MVFZ0F   ,MVVZ0H 

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT2INC(KNBPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PH2INC(KNBPT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP(KPROMA,NGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KNBPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KNBPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KNBPT)
REAL(KIND=JPRB) :: ZITS(KNBPT), ZITP(KNBPT), ZIWS(KNBPT), ZIWP(KNBPT)
REAL(KIND=JPRB) :: ZIVEG(KPROMA), ZWFC(KPROMA), ZWWILT(KPROMA)
REAL(KIND=JPRB) :: ZWSMX(KPROMA), ZWPMX(KPROMA), ZWPI(KPROMA), ZWSAT(KPROMA)

INTEGER(KIND=JPIM) :: IDJ, IH, JROF

LOGICAL :: LLDHMT

REAL(KIND=JPRB) :: ZCLIM, ZCLIMCA, ZCOEF, ZCWPH, ZCWPT, ZCWSH,&
 & ZCWST, ZDW, ZECHGU, ZEPS, ZEPW, ZEVAP, ZGEL, &
 & ZH2D, ZHEFF, ZHSA, ZHSP, ZLAISRS, ZMSN, ZNEIG, &
 & ZPDN, ZPDS, ZPDT, ZPRECIP, ZSNA, ZSNC, ZT2D, &
 & ZTEFF, ZTINER, ZTPC, ZTSC, ZV10M, ZVEG, ZWP, &
 & ZWPA, ZWPC, ZWPD, ZWPD1, ZWPD2, ZWPDX, ZWPMIN, &
 & ZWPR, ZWSA, ZWSC, ZWSD, ZWSD1, ZWSD2, ZWSMSPI, &
 & ZWSR, ZZH, ZZT, ZDACW, ZMU0, ZPDM, ZPDV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "acsolw.intfb.h"
#include "cacdgu.intfb.h"
#include "tsl.intfb.h"

#include "fctveg.h"

!**-----------------------------------------------------------------------
!**  - 1 - Initialisations, diagnostics.
!**        ----------------------------

!*   1.1  Constantes

IF (LHOOK) CALL DR_HOOK('CACSTS',0,ZHOOK_HANDLE)
ZEPS   = 1.E-13_JPRB
ZEPW   = 1.E-3_JPRB
ZECHGU = REAL(NECHGU,JPRB) * 3600._JPRB
!*    Seuil d'evaporation min. pour analyse de W (SEVAP en mm/jour)
ZEVAP  = -SEVAP / 86400._JPRB

!*   1.2  Initialisation des variables intermediaires

IF ( LSOLV ) THEN
  DO JROF = 1 , KNBPT
    ZIVEG(JROF) = ANINT(PGP(JROF,MVVIVEG))
    IF (LFGEL) THEN
      ZWPI(JROF) = PGP(JROF,MQLINU0+NCSS)
    ELSE
      ZWPI (JROF) = 0.0_JPRB
    ENDIF
  ENDDO
  LLDHMT = .FALSE.
  CALL ACSOLW (1,KNBPT,KPROMA,PGP(1,MVVARG),PGP(1,MVVD2), &
   & PGP(1,MVFITM),ZIVEG,PGP(1,MVVSAB),LLDHMT, &
   & ZWFC, ZWPMX, ZWSAT, ZWSMX, ZWWILT,'ACSOLW ')  
ENDIF

!*   1.3  Diagnostics sur les champs du guess

CALL CACDGU (KTASK, 'TS GUESS        ',38, PGP(1,MTRENU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'TP GUESS        ',41, PGP(1,MTSLNU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WS GUESS        ',44, PGP(1,MWRENU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WP GUESS        ',47, PGP(1,MQLINU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  

!**---------------------------------------------------------------------
!**  - 2 - Calcul des champs analyses.
!**        --------------------------

!ocl nopreex
DO JROF = 1 , KNBPT

! stockage des champs prevus
  ZITS(JROF) = PGP(JROF,MTRENU0)
  ZITP(JROF) = PGP(JROF,MTSLNU0)
  ZIWS(JROF) = PGP(JROF,MWRENU0)
  ZIWP(JROF) = PGP(JROF,MQLINU0)
  ZVEG       = PGP(JROF,MVFVEG)
  ZNEIG      = MAX(0.0_JPRB,PGP(JROF,MFSNNU0)/(PGP(JROF,MFSNNU0)+WCRIN))
  IH = 0
  IDJ= 0
  ZPRECIP= 0.0_JPRB
  ZV10M  = 0.0_JPRB

! analyse de surface ou rappel vers la climatologie, sur terre
  IF (PGP(JROF,MVFITM) > 0.5_JPRB.AND.(LAEICS.OR.RCLIMCA > 0.0_JPRB)) THEN
! analyse de surface
    IF ( LAEICS ) THEN

!*   2.O  Initialisations pour l'analyse de surface

! conditions locales d'analyse effective des champs de surface
! calcul du temps solaire local utile
      IF ( LSOLV ) THEN
        ZV10M=SQRT(PGP(JROF,MCANRI0+5)**2+PGP(JROF,MCANRI0+6)**2)
        ZPRECIP = PGP(JROF,MXTRP20  )+ PGP(JROF,MXTRP20+1) &
         & + PGP(JROF,MXTRP20+2)+ PGP(JROF,MXTRP20+3)  
        CALL TSL(IH,IDJ,ZMU0,PGELAT(JROF),PGELAM(JROF),PGEMU(JROF))
        ZDACW = MIN(1.0_JPRB,MAX(0.0_JPRB,ABS(REAL(NINT(ZIVEG(JROF))-NTVGLA,JPRB))))&
         & * MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(IH,JPRB)))&
         & * MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(IDJ,JPRB)/REAL(MINDJ,JPRB)))&
         & * MIN(1.0_JPRB,MAX(0.0_JPRB,1.0_JPRB-ZV10M/(V10MX+ZEPS)))&
         & * MIN(1.0_JPRB,MAX(0.0_JPRB,1.0_JPRB-ZPRECIP/(SPRECIP+ZEPS)))&
         & * MIN(1.0_JPRB,MAX(0.0_JPRB,1.0_JPRB-ZWPI(JROF)/SICE))  

! coefficients : dependance par rapport a l'angle zenithal solaire
        IF ( SMU0 > ZEPS ) THEN
          ZPDM=0.5_JPRB*(1.0_JPRB+TANH(SMU0*(ZMU0-0.5_JPRB)))
        ELSE
          ZPDM=1.0_JPRB
        ENDIF
        ZDACW = ZDACW * ZPDM

! coefficients : dependance par rapport a l'evaporation de surface
        IF ( SEVAP > ZEPS ) THEN
          ZPDV=MIN(1.0_JPRB,MAX(0.0_JPRB,PGP(JROF,MXTRP20+5)/ZEVAP))
        ELSE
          ZPDV=1.0_JPRB
        ENDIF
        ZDACW = ZDACW * ZPDV

! coefficients : dependance par rapport a la nebulosite
        IF ( ANEBUL > ZEPS ) THEN
          ZPDN=1.0_JPRB-ANEBUL*(PGP(JROF,MXTRP20+4)/ZECHGU)**NNEBUL
        ELSE
          ZPDN=1.0_JPRB
        ENDIF
        ZDACW = ZDACW * ZPDN
      ELSE
        ZDACW = 0.0_JPRB
      ENDIF

! increments de temperature et d'humidite relative a 2m utiles
      ZT2D = PT2INC(JROF)
      ZH2D = PH2INC(JROF)

!*   2.1  Analyse de temperature

! report de l'increment de temperature a 2m sur Ts et Tp avec amortissement
      IF ( LSOLV ) THEN
        ZTINER = SODELX(1)/SODELX(0)
        IF (NNEIGT <= 0.OR. ZNEIG < ZEPS) THEN
          ZPDT= 1.0_JPRB
        ELSEIF (SNEIGT < ZEPS) THEN
          ZPDT= 0.0_JPRB
        ELSE
          ZPDT= (1.0_JPRB- MIN(ZNEIG,SNEIGT)/SNEIGT)**NNEIGT
        ENDIF
      ELSE
        ZTINER = RTINER
        ZPDT = 1.0_JPRB
      ENDIF
      PGP(JROF,MTRENU0) = PGP(JROF,MTRENU0) + ZT2D*ZPDT
      PGP(JROF,MTSLNU0) = PGP(JROF,MTSLNU0) + ZT2D*ZPDT/ZTINER

!*   2.2  Analyse d'humidite par interpolation optimale pour ISBA

      IF ( LSOLV ) THEN

! coefficients : dependance principale par rapport a la vegetation
        ZLAISRS = PGP(JROF,MVVLAI)/MAX(1.0_JPRB,PGP(JROF,MVVRSMIN))
        ZCWST = VGST(IH,ZVEG)
        ZCWSH = VGSH(IH,ZVEG)
        ZCWPT = VGPT1(IH,ZVEG) + ZLAISRS*VGPT2(IH,ZVEG)
        ZCWPH = VGPH1(IH,ZVEG) + ZLAISRS*VGPH2(IH,ZVEG)

! coefficients : dependance par rapport a la texture
        ZDW = (ZWFC(JROF)-ZWWILT(JROF))/ADWR

! coefficients : dependance par rapport aux erreurs d'observation
        IF ( LSGOBS ) THEN
          ZZT = G(SIGH2MO/SIGH2MP(IH,ZVEG),SIGT2MO/SIGT2MP(IH)) &
           & / G(SIGH2MR/SIGH2MP(IH,ZVEG),SIGT2MR/SIGT2MP(IH))  
          ZZH = G(SIGT2MO/SIGT2MP(IH),SIGH2MO/SIGH2MP(IH,ZVEG)) &
           & / G(SIGT2MR/SIGT2MP(IH),SIGH2MR/SIGH2MP(IH,ZVEG))  
        ELSE
          ZZT=1.0_JPRB
          ZZH=1.0_JPRB
        ENDIF

! coefficients : dependance par rapport a la couverture neigeuse
        IF (NNEIGW <= 0.OR. ZNEIG < ZEPS) THEN
          ZPDS= 1.0_JPRB
        ELSEIF (SNEIGW < ZEPS) THEN
          ZPDS= 0.0_JPRB
        ELSE
          ZPDS= (1.0_JPRB- MIN(ZNEIG,SNEIGW)/SNEIGW)**NNEIGW
        ENDIF
        ZDACW = ZDACW * ZPDS

! calcul des increments bruts pour ws=Ws/ds/ro, wp=Wp/dp/ro
! coefficients finaux
        ZCWST = ZCWST * ZDW * ZZT * ZDACW
        ZCWSH = ZCWSH * ZDW * ZZH * ZDACW
        ZCWPT = ZCWPT * ZDW * ZZT * ZDACW
        ZCWPH = ZCWPH * ZDW * ZZH * ZDACW
! limitation eventuelle des increments de T2m et H2m
! limitation de la valeur absolue des increments
        IF (SIGT2MO < 0.0_JPRB) ZT2D=MAX(SIGT2MO,MIN(-SIGT2MO,ZT2D))
        IF (SIGH2MO < 0.0_JPRB) ZH2D=MAX(SIGH2MO,MIN(-SIGH2MO,ZH2D))
! retrait du biais moyen
! soustraction du biais moyen si SCOEF(T/H) <> 1
        PGP(JROF,MCANRI0+11)= &
         & PGP(JROF,MCANRI0+11)*(1.0_JPRB-SCOEFT)+ZT2D*SCOEFT  
        PGP(JROF,MCANRI0+12)= &
         & PGP(JROF,MCANRI0+12)*(1.0_JPRB-SCOEFH)+ZH2D*SCOEFH  
        ZTEFF = ZT2D - PGP(JROF,MCANRI0+11)
        ZHEFF = ZH2D - PGP(JROF,MCANRI0+12)
! si le biais courant est inferieur au biais moyen on le met a zero
!                IF (ABS(ZT2D).LT.ABS(PGP(JROF,MCANRI0+11))) ZTEFF = 0.
!                IF (ABS(ZH2D).LT.ABS(PGP(JROF,MCANRI0+12))) ZHEFF = 0.
! si le biais courant est inferieur au biais effectif on le garde
        IF ( (SCOEFT /= 0.0_JPRB) .OR. (SCOEFH /= 0.0_JPRB) ) THEN
        IF (ABS(ZT2D) < ABS(ZTEFF)) ZTEFF = ZT2D
        IF (ABS(ZH2D) < ABS(ZHEFF)) ZHEFF = ZH2D
        ZT2D = ZTEFF
        ZH2D = ZHEFF
        ENDIF

! increments bruts
        ZWSD = ZCWST*ZT2D + ZCWSH*ZH2D
        ZWPD = ZCWPT*ZT2D + ZCWPH*ZH2D

! limitations sur les corrections
! pas d'analyse de ws si pas d'evaporation sur sol nu
        IF (PGP(JROF,MXTRP20+5)-PGP(JROF,MXTRP20+6) >= 0.0_JPRB)THEN
          ZWSD = 0.0_JPRB
        ENDIF
! analyse de wp limitee pour assurer veg*wwilt <= wp <= SWFC*wfc
        IF ( LIMVEG ) THEN
          ZWPR = ZIWP(JROF)/(PGP(JROF,MVVD2)*GCONV)
          IF ( ZWPR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MIN(0.0_JPRB,ZWPD)
            ELSE
              ZWPD = 0.0_JPRB
            ENDIF
          ELSEIF ( ZWPR < ZWWILT(JROF)*ZVEG ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MAX(0.0_JPRB,ZWPD)
            ELSE
              ZWPD = 0.0_JPRB
            ENDIF
          ELSE
            ZWPD1 = ZWWILT(JROF)*ZVEG -ZWPR
            ZWPD2 = ZWFC(JROF)*SWFC   -ZWPR
            ZWPD = MAX(ZWPD1,MIN(ZWPD2,ZWPD))
          ENDIF
! analyse de ws limitee pour assurer veg*wwilt <= ws <= SWFC*wfc
          ZWSR = ZIWS(JROF)/(RD1*GCONV)
          IF ( ZWSR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWSD = MIN(0.0_JPRB,ZWSD)
            ELSE
              ZWSD = 0.0_JPRB
            ENDIF
          ELSEIF ( ZWSR < ZWWILT(JROF)*ZVEG) THEN
            IF (LHUMID) THEN
              ZWSD = MAX(0.0_JPRB,ZWSD)
            ELSE
              ZWSD = 0.0_JPRB
            ENDIF
          ELSE
            ZWSD1 = ZWWILT(JROF)*ZVEG -ZWSR
            ZWSD2 = ZWFC(JROF)*SWFC   -ZWSR
            ZWSD = MAX(ZWSD1,MIN(ZWSD2,ZWSD))
          ENDIF
        ENDIF

! lissage des increments d'analyse de wp
        IF ( LISSEW ) THEN
          ZWPDX = ZWPD
          IF ( NLISSEW >= 3 ) THEN
            ZWPD =.25_JPRB*(PGP(JROF,MCANRI0+10)+PGP(JROF,MCANRI0+9)+&
             & PGP(JROF,MCANRI0+8)+ZWPDX)  
          ELSE
            ZWPD = 0.0_JPRB
          ENDIF
          IF ( NLISSEW >= 2 ) THEN
            PGP(JROF,MCANRI0+10)=PGP(JROF,MCANRI0+9)
          ENDIF
          IF ( NLISSEW >= 1 ) THEN
            PGP(JROF,MCANRI0+9)=PGP(JROF,MCANRI0+8)
          ENDIF
          PGP(JROF,MCANRI0+8)=ZWPDX
        ENDIF

! report des increments sur Ws, Wp
        ZWSA = PGP(JROF,MWRENU0) + ZWSD*RD1*GCONV
        ZWPA = PGP(JROF,MQLINU0) + ZWPD*PGP(JROF,MVVD2)*GCONV
        PGP(JROF,MWRENU0) = MAX(0.0_JPRB,MIN(ZWSMX(JROF),ZWSA))
! contenu en eau total minimum
        ZWPMIN = MAX(PGP(JROF,MWRENU0),ZEPW*PGP(JROF,MVVD2)*GCONV)
        PGP(JROF,MQLINU0) = MAX(ZWPMIN,MIN(ZWPMX(JROF),ZWPA))

!*   2.3  Analyse d'humidite elementaire

      ELSE

        ZWSMSPI = WSMX/RPI

! report de l'increment d'humidite a 2m sur l'humidite de surface Hs
        ZHSP = 0.5_JPRB * (1.0_JPRB - COS(PGP(JROF,MWRENU0)/ZWSMSPI))
        ZHSA = MAX(0.0_JPRB,MIN(1.0_JPRB,ZHSP+ZH2D))
        PGP(JROF,MWRENU0) = ZWSMSPI * ACOS(1.0_JPRB-2.0_JPRB*ZHSA)

! report de l'increment de Ws sur Wp
        ZWSD = PGP(JROF,MWRENU0)-ZIWS(JROF)
        PGP(JROF,MQLINU0) = MAX(0.0_JPRB,MIN(WPMX,PGP(JROF,MQLINU0)+ZWSD))
      ENDIF

    ENDIF

!*   2.4  Rappel vers la climatologie

! mise a jour des champs climatologiques
    IF ( .NOT. LCLIM ) THEN
      ZTSC = ZITS(JROF)
      ZTPC = ZITP(JROF)
      ZWSC = ZIWS(JROF)
      ZWPC = ZIWP(JROF)
      ZSNC = PGP(JROF,MFSNNU0)
    ELSEIF ( LSOLV ) THEN
      ZTSC = PGP(JROF,MVXTSC)
      ZTPC = PGP(JROF,MVXTPC)
      ZWSC = PGP(JROF,MVXPWS) * ZWSMX(JROF)
      ZWPC = PGP(JROF,MVXPWP) * ZWPMX(JROF)
      ZSNC = PGP(JROF,MVXSNO)
    ELSE
      ZTSC = PGP(JROF,MVXTSC)
      ZTPC = PGP(JROF,MVXTPC)
      ZWSC = PGP(JROF,MVXPWS) * WSMX
      ZWPC = PGP(JROF,MVXPWP) * WPMX
      ZSNC = PGP(JROF,MVXSNO)
    ENDIF

    ZCLIM = RCLIMCA /(1.0_JPRB+RCLIMN*ZNEIG)
! Rappel de Ts
    ZCLIMCA = RCLIMTS * ZCLIM
    PGP(JROF,MTRENU0) = (1.0_JPRB-ZCLIMCA)*PGP(JROF,MTRENU0)+    ZCLIMCA  *ZTSC
! Rappel de Tp
    ZCLIMCA = RCLIMTP * RCLIMCA
    PGP(JROF,MTSLNU0) = (1.0_JPRB-ZCLIMCA)*PGP(JROF,MTSLNU0)+    ZCLIMCA  *ZTPC
! Rappel de Ws
    ZCLIMCA = RCLIMWS * ZCLIM
    ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0_JPRB,RCLIMV*ZCLIMCA)* (1.0_JPRB-ZVEG)
    PGP(JROF,MWRENU0) = (1.0_JPRB-ZCLIMCA)*PGP(JROF,MWRENU0)+    ZCLIMCA  *ZWSC
! Rappel de Wp
    ZCLIMCA = RCLIMWP * ZCLIM
    ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0_JPRB,RCLIMV*ZCLIMCA)* (1.0_JPRB-ZVEG)
    IF ( LSOLV .AND. LFGEL ) THEN
      ZWP = PGP(JROF,MQLINU0)
      ZGEL = ZWPI(JROF) / MAX(ZWP+ZWPI(JROF),ZEPS)
      ZWPC = ZWPC * (1.0_JPRB - MAX(0.0_JPRB,MIN(1.0_JPRB,ZGEL)))
      ZWPC=MAX(ZWPMIN,ZWPC)
    ENDIF
    PGP(JROF,MQLINU0) = (1.0_JPRB-ZCLIMCA)*PGP(JROF,MQLINU0)+    ZCLIMCA  *ZWPC

! rappel de Sn avec correction eventuelle pour fonte
    IF ( .NOT. LAESNM ) THEN
      ZSNA = (1.0_JPRB-RCLIMCA)*PGP(JROF,MFSNNU0)+RCLIMCA*ZSNC
      ZCOEF= 0.025_JPRB/21600._JPRB * ZECHGU
      ZMSN = MAX (0.0_JPRB, ZCOEF*(PGP(JROF,MCANRI0+3)-RTT))
      PGP(JROF,MFSNNU0) = MAX (ZSNA-ZMSN ,0.0_JPRB)
      IF (LFGEL) THEN
         PGP(JROF,MQLINU0+NCSS)=MAX (ZWPI(JROF)-ZMSN ,0.0_JPRB)
         PGP(JROF,MQLINU0)=PGP(JROF,MQLINU0)-PGP(JROF,MQLINU0+NCSS)+ZWPI(JROF)
      ENDIF
    ENDIF

!*   2.5  Rappel de SST, sur mer

  ELSEIF ( PGP(JROF,MVFITM) <= 0.5_JPRB .AND. &
     & RCLISST /= 0.0_JPRB          .AND. LCLIM ) THEN  
    PGP(JROF,MTRENU0) = (1.0_JPRB-RCLISST)*PGP(JROF,MTRENU0) &
     & +        RCLISST *PGP(JROF,MCANRI0+7)  
    PGP(JROF,MTSLNU0) = PGP(JROF,MTRENU0)
  ENDIF

!*   2.6  Mise a jour des constantes de surface sur mer,
!*        en fonction de la banquise

  IF ( PGP(JROF,MVFITM) <= 0.5_JPRB ) THEN
    IF ( PGP(JROF,MTRENU0) <= TMERGL ) THEN
      PGP(JROF,MVFALBF)  = SALBB
      PGP(JROF,MVFEMISF) = SEMIB
      PGP(JROF,MVFZ0F )  = SZZ0B*RG
      PGP(JROF,MVVZ0H )  = RZHZ0G*SZZ0B*RG
    ELSE
      PGP(JROF,MVFALBF)  = SALBM
      PGP(JROF,MVFEMISF) = SEMIM
    ENDIF
  ENDIF

!*   2.7  Calcul des increments d'analyse

  ZITS(JROF) = PGP(JROF,MTRENU0) - ZITS(JROF)
  ZITP(JROF) = PGP(JROF,MTSLNU0) - ZITP(JROF)
  ZIWS(JROF) = PGP(JROF,MWRENU0) - ZIWS(JROF)
  ZIWP(JROF) = PGP(JROF,MQLINU0) - ZIWP(JROF)

ENDDO

!**-----------------------------------------------------------------------
!**  - 3 - Impression statistiques champs analyses.
!**        ---------------------------------------

!*   3.1  Champs bruts

CALL CACDGU (KTASK, 'TS ANALYSE      ',39, PGP(1,MTRENU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'TP ANALYSE      ',42, PGP(1,MTSLNU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WS ANALYSE      ',45, PGP(1,MWRENU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WP ANALYSE      ',48, PGP(1,MQLINU0), &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  

!*   3.2  Increments

CALL CACDGU (KTASK, 'TS ANA-GUE      ',40, ZITS, &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'TP ANA-GUE      ',43, ZITP, &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WS ANA-GUE      ',46, ZIWS, &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  
CALL CACDGU (KTASK, 'WP ANA-GUE      ',49, ZIWP, &
 & KPROMA, KNBPT, 1, 1, PGELAM, PGELAT)  

!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CACSTS',1,ZHOOK_HANDLE)
END SUBROUTINE CACSTS
