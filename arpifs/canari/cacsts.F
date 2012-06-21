      SUBROUTINE CACSTS(KGL1,KGL2,KPROMA,PT2INC,PH2INC,PGP,KTASK)
!****-------------------------------------------------------------------
!**** DK CACSTS : INITIALISE LES CHAMPS DE SURFACE
!****    ------
!****  Auteurs :   CB 01/91, BU 05/92, VC 05/93, DG 03/94, PA 09/95, DG 05/96
!****      Mod : E. Bazile 01/97 Soustraction du biais moyen de temperature
!****                            et/ou d'humidite pour les increments utilises
!****                            pour l'analyse de l'eau du sol
!****-------------------------------------------------------------------
!*** BUT : INITIALISE LES CHAMPS DE SURFACE PROGNOSTIQUES
!*** ---
!*** SEQUENCE D'APPEL :
!*** ---------------- 
!***       CALL CACSTS(KGL1,KGL2,KPROMA,PT2INC,PH2INC,PSNINC,PGP,KTASK)
!***
!*** ARGUMENTS D'ENTREE :
!*** ------------------ 
!***       - IMPLICITE - COMMONS YOMDIM , YOMDPHY, YOMCST ,
!***                             YOMPHY , YOMPHY1, YOMSC2 , YOMGEM ,
!***                             QACLIM , QAGPSF , QACTEX , QACTAN ,
!***                             YOMDAG , QACVEG ,
!***                             PTRGPD , PTRGP0 .
!***        - EXPLICITE - KGL1   : INDICE DE LATITUDE
!***                      KGL2   : INDICE DE LATITUDE
!***                      KPROMA : PROFONDEUR DE TRAVAIL
!***                      PT2INC : INCR. D'ANALYSE DE T2M
!***                      PH2INC : INCR. D'ANALYSE DE HU2M
!***                      PGP    : "BUFFER" POINT DE GRILLE
!***                      KTASK  : POINTEUR MULTI-TACHES
!***
!*** ARGUMENTS DE SORTIE : - IMPLICITE - COMMON PTRGP0.
!*** -------------------
!***
!*** COMMONS UTILISES : - YOMDIM - DIMENSIONS DES TABLEAUX DE TRAVAIL.
!*** ----------------   - PTRGPD - CHAMPS GEOGRAPHIQUES DE LA PHYSIQUE.
!***                    - YOMGEM - DEFINIT LA GEOMETRIE DU MODELE.
!***                    - YOMDPHY- DIMENSIONS DES TABLEAUX DE LA PHYSIQUE.
!***                    - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.
!***                    - YOMPHY - CLES DE LA PHYSIQUE.
!***                    - YOMDAG - DATE, ECHEANCE ET TYPE DE L'EBAUCHE.
!***                    - YOMPHY1- CONSTANTES PHYSIQUES DU SOL.
!***                    - PTRGP0 - CHAMPS PHYSIQUES INITIALISES.
!***                    - QAGPSF - VARIABLES DIAGNOSTICS DE L'ANALYSE.
!***                    - QACTAN - DEFINITION DU DOMAINE D'ANALYSE.
!***                    - QACLIM - CLEF D'EXISTENCE DES CHAMPS CLIM.          
!***                    - QACTEX - CLES DE L'ANALYSE.
!***                    - QACVEG - CONTROLE DE L'ANALYSE DE SURFACE AVEC ISBA.
!***
!*** EXTERNES : FCTVEG - ACSOL - TSL
!*** --------
!***
!*** ALGORITHME : - INITIALISE LA TEMPERATURE DE SURFACE.
!*** ----------   - INITIALISE LA TEMPERATURE PROFONDE.
!***              - INITIALISE LE RESERVOIR DE SURFACE.
!***              - INITIALISE LE RESERVOIR PROFOND.
!***              - CORRIGE LA QUANTITE DE NEIGE.
!***-----------------------------------------------------------------

      USE YOMDIM   , ONLY : NDLUX    ,NPROMA
      USE YOMDPHY  , ONLY : NGP
      USE YOMCST   , ONLY : RPI      ,RTT
      USE YOMPHY   , ONLY : LSOLV    ,LSNV     ,LFGEL
      USE YOMPHY1  , ONLY : SODELX   ,GCONV    ,RD1      ,RTINER   ,
     &            WCRIN    ,WPMX     ,WSMX     ,NTVGLA
      USE YOMGEM   , ONLY : NLOEN
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE YOMDAG   , ONLY : NECHGU
      USE QAGPSF   , ONLY : RT2M5    ,RU10M5   ,RV10M5   ,RH2HIS
      USE QACLIM   , ONLY : LCLIM
      USE QACTEX   , ONLY : LAESNM   ,LAEICS   ,RCLIMCA  ,RCLISST  ,
     &            RLISWS
      USE QACVEG   , ONLY : RINCW    ,RBIAT    ,RBIAH    ,VGAT1    ,
     &            VGAT2    ,VGAT3    ,VGAH1    ,VGAH2    ,VGAH3    ,
     &            VGBT1    ,VGBT2    ,VGBT3    ,VGBH1    ,VGBH2    ,
     &            VGBH3    ,VGCT1    ,VGCT2    ,VGCH1    ,VGCH2    ,
     &            SIGT2MP  ,SIGHP1   ,SIGHP2   ,SIGT2MR  ,SIGH2MR  ,
     &            ADWR     ,NLISSEW  ,LSGOBS   ,LIMVEG   ,MINDJ    ,
     &            V10MX    ,SPRECIP  ,SWFC     ,LHUMID   ,LISSEW   ,
     &            SIGT2MO  ,SIGH2MO  ,ANEBUL   ,NNEBUL   ,SNEIGT   ,
     &            NNEIGT   ,SNEIGW   ,NNEIGW   ,SCOEFT   ,SCOEFH   ,
     &            RCLIMTS  ,RCLIMTP  ,RCLIMWS  ,RCLIMWP  ,RCLIMN   ,
     &            RCLIMV
      USE QACTAN   , ONLY : NCALOW   ,NCALOE
      USE PTRGP0   , ONLY : MXTRP20  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,
     &            MTRENU0  ,MWRENU0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFITM   ,MVFVEG   ,MVVIVEG  ,
     &            MVVRSMIN ,MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,
     &            MVXTSC   ,MVXSNO   ,MVXPWS   ,MVXPWP   ,MVXTPC

      IMPLICIT LOGICAL (L)


      REAL PGP (KPROMA,NGP)
      REAL PT2INC(KPROMA), PH2INC(KPROMA)
      REAL ZITS(KPROMA), ZITP(KPROMA), ZIWS(KPROMA), ZIWP(KPROMA)
      REAL ZIVEG(KPROMA), ZWFC(KPROMA), ZWWILT(KPROMA)
      REAL ZWSMX(KPROMA), ZWPMX(KPROMA), ZWPI(KPROMA)
      REAL ZC1(KPROMA), ZC2(KPROMA), ZC3(KPROMA)           
      REAL ZCG(KPROMA), ZCN(KPROMA), ZCT(KPROMA), ZGZ0R(KPROMA)
      REAL ZNEIJG(KPROMA), ZNEIJV(KPROMA), ZRHON(KPROMA), ZWSEQ(KPROMA)

#include "fctveg.h"

!**-----------------------------------------------------------------------
!**  - 1 - Initialisations, diagnostics.
!**        -----------------------------
!**

!*   1.1  Constantes

      ZEPS   = 1.E-13
      ZEPW   = 1.E-3
      ZECHGU = REAL(NECHGU) * 3600.

!*   1.2  Initialisation des variables intermediaires

      IF ( LSOLV ) THEN
        IST  = NDIST(KGL1)
        IEND = NDIEND(KGL2)
        DO JROF = IST , IEND
          ZIVEG(JROF) = ANINT(PGP(JROF,MVVIVEG))
        ENDDO
        LLDHMT = .FALSE.
        LLSNV  = LSNV
        LLFGEL = LFGEL
        LSNV   = .FALSE.
        LFGEL  = .FALSE.
        CALL ACSOL(IST,IEND,KPROMA,
     &             PGP(1,MVVARG),PGP(1,MVVD2),PGP(1,MVFZ0F),ZGZ0R,
     &             PGP(1,MVFITM),ZIVEG,ZRHON,PGP(1,MVVSAB),
     &             PGP(1,MFSNNU0),PGP(1,MTRENU0),PGP(1,MVFVEG),
     &             PGP(1,MQLINU0),ZWPI,PGP(1,MWRENU0),
     &             LLDHMT,
     &             ZC1, ZC2, ZC3, ZCG, ZCN, ZCT, ZNEIJG, ZNEIJV,
     &             ZWFC, ZWPMX, ZWSEQ, ZWSMX, ZWWILT,'ACSOL  ')
        LSNV  = LLSNV
        LFGEL = LLFGEL
      ENDIF

!*   1.3  Diagnostics sur les champs du guess

      CALL CACDGU(KTASK, 'TS GUESS        ',38, PGP(1,MTRENU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'TP GUESS        ',41, PGP(1,MTSLNU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WS GUESS        ',44, PGP(1,MWRENU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WP GUESS        ',47, PGP(1,MQLINU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)

!**---------------------------------------------------------------------
!**  - 2 - Calcul des champs analyses.
!**        ---------------------------


      DO JGL = KGL1 , KGL2
        ILONW = MIN(NCALOW,NLOEN(JGL)) - 1
        INBPH = MIN(NCALOE,NLOEN(JGL)) - ILONW
        ILONWB = 1     + ILONW
        INBPHB = INBPH + ILONW
        DO JLON = ILONWB , INBPHB
          IROF = NSTABUF(JGL) + JLON

! stockage des champs prevus
          ZITS(IROF) = PGP(IROF,MTRENU0)
          ZITP(IROF) = PGP(IROF,MTSLNU0)
          ZIWS(IROF) = PGP(IROF,MWRENU0)
          ZIWP(IROF) = PGP(IROF,MQLINU0)
          ZVEG       = PGP(IROF,MVFVEG)
          ZNEIG      = MAX(0.,PGP(IROF,MFSNNU0)
     &                      /(PGP(IROF,MFSNNU0)+WCRIN))
          IH = 0
          IDJ= 0
          ZPRECIP= 0.
          ZV10M  = 0.

! analyse de surface ou rappel vers la climatologie, sur terre
          IF (PGP(IROF,MVFITM).GT..5.AND.(LAEICS.OR.RCLIMCA.GT.0.)) THEN
! analyse de surface
            IF ( LAEICS ) THEN

!*   2.O  Initialisations pour l'analyse de surface

! conditions locales d'analyse effective des champs de surface
! calcul du temps solaire local utile
              IF ( LSOLV ) THEN
                ZV10M   = SQRT(RU10M5(JLON,JGL)**2+RV10M5(JLON,JGL)**2)
                ZPRECIP = PGP(IROF,MXTRP20  )+ PGP(IROF,MXTRP20+1)
     &                  + PGP(IROF,MXTRP20+2)+ PGP(IROF,MXTRP20+3)
                CALL TSL(IH,IDJ,JLON,JGL)
                LLLACW = NINT(ZIVEG(IROF)).NE.NTVGLA
     &             .AND. IH.GT.0 .AND. IDJ.GE.MINDJ 
     &             .AND. ZV10M.LT.V10MX .AND. ZPRECIP.LE.SPRECIP
     &             .AND. PGP(IROF,MXTRP20+5).LT.0.
              ELSE
                LLLACW = .TRUE.
              ENDIF

! increments de temperature et d'humidite relative a 2m utiles
              ZT2D = PT2INC(IROF)
              IF ( RLISWS.GT.0. .AND. RLISWS.LE.1. ) THEN
                ZH2D = (1.-RLISWS)*PH2INC(IROF) +RLISWS*RH2HIS(JLON,JGL)
              ELSE
                ZH2D = PH2INC(IROF)
              ENDIF
              RH2HIS(JLON,JGL) = ZH2D  

!*   2.1  Analyse de temperature

! report de l'increment de temperature a 2m sur Ts et Tp avec amortissement
              IF ( LSOLV ) THEN
                ZTINER = SODELX(1)/SODELX(0)
                IF (NNEIGT.LE.0 .OR. ZNEIG.LT.ZEPS) THEN
                  ZPDT= 1.
                ELSEIF (SNEIGT.LT.ZEPS) THEN
                  ZPDT= 0.
                ELSE
                  ZPDT= (1.- MIN(ZNEIG,SNEIGT)/SNEIGT)**NNEIGT
                ENDIF
              ELSE
                ZTINER = RTINER
                ZPDT = 1.
              ENDIF
              PGP(IROF,MTRENU0) = PGP(IROF,MTRENU0) + ZT2D*ZPDT
              PGP(IROF,MTSLNU0) = PGP(IROF,MTSLNU0) + ZT2D*ZPDT/ZTINER

!*   2.2  Analyse d'humidite par interpolation optimale pour ISBA

              IF ( LSOLV ) THEN
                IF ( LLLACW ) THEN

! coefficients : dependance principale par rapport a la vegetation
                  ZLAISRS = PGP(IROF,MVVLAI)/MAX(1.,PGP(IROF,MVVRSMIN))
                  ZCWST = VGST(IH,ZVEG)
                  ZCWSH = VGSH(IH,ZVEG)
                  ZCWPT = VGPT1(IH,ZVEG) + ZLAISRS*VGPT2(IH,ZVEG)
                  ZCWPH = VGPH1(IH,ZVEG) + ZLAISRS*VGPH2(IH,ZVEG)

! coefficients : dependance par rapport a la texture
                  ZDW = (ZWFC(IROF)-ZWWILT(IROF))/ADWR

! coefficients : dependance par rapport aux erreurs d'observation
                  IF ( LSGOBS ) THEN
                    ZZT=G(SIGH2MO/SIGH2MP(IH,ZVEG),SIGT2MO/SIGT2MP(IH))
     &                / G(SIGH2MR/SIGH2MP(IH,ZVEG),SIGT2MR/SIGT2MP(IH))
                    ZZH=G(SIGT2MO/SIGT2MP(IH),SIGH2MO/SIGH2MP(IH,ZVEG))
     &                / G(SIGT2MR/SIGT2MP(IH),SIGH2MR/SIGH2MP(IH,ZVEG))
                  ELSE
                    ZZT=1.
                    ZZH=1.
                  ENDIF

! coefficients : dependance par rapport a la nebulosite
                  IF ( ANEBUL.GT.ZEPS ) THEN
                    ZPDN=1.-ANEBUL*(PGP(IROF,MXTRP20+4)/ZECHGU)**NNEBUL
                  ELSE
                    ZPDN=1.
                  ENDIF

! coefficients : dependance par rapport a la couverture neigeuse
                  IF (NNEIGW.LE.0 .OR. ZNEIG.LT.ZEPS) THEN
                    ZPDS= 1.
                  ELSEIF (SNEIGW.LT.ZEPS) THEN
                    ZPDS= 0.
                  ELSE
                    ZPDS= (1.- MIN(ZNEIG,SNEIGW)/SNEIGW)**NNEIGW
                  ENDIF

! calcul des increments bruts pour ws=Ws/ds/ro, wp=Wp/dp/ro 
! coefficients finaux
                  ZCWST = ZCWST * ZDW * ZZT * ZPDN * ZPDS
                  ZCWSH = ZCWSH * ZDW * ZZH * ZPDN * ZPDS
                  ZCWPT = ZCWPT * ZDW * ZZT * ZPDN * ZPDS
                  ZCWPH = ZCWPH * ZDW * ZZH * ZPDN * ZPDS
! limitation eventuelle des increments de T2m et H2m
! limitation de la valeur absolue des increments 
                  IF (SIGT2MO.LT.0.)
     &              ZT2D = MAX(SIGT2MO,MIN(-SIGT2MO,ZT2D))
                  IF (SIGH2MO.LT.0.)
     &              ZH2D = MAX(SIGH2MO,MIN(-SIGH2MO,ZH2D))
! retrait du biais moyen
! soustraction du biais moyen si SCOEF(T/H) <> 1
                  RBIAT(JLON,JGL)= RBIAT(JLON,JGL)*(1.-SCOEFT)
     &                           +     ZT2D       *  SCOEFT
                  RBIAH(JLON,JGL)= RBIAH(JLON,JGL)*(1.-SCOEFH)
     &                           +     ZH2D       *  SCOEFH
                  ZTEFF = ZT2D -  RBIAT(JLON,JGL)
                  ZHEFF = ZH2D -  RBIAH(JLON,JGL)
! si le biais courant est inferieur au biais moyen on le met a zero
!             IF (ABS(ZT2D).LT.ABS(RBIAT(JLON,JGL))) ZTEFF = 0.
!             IF (ABS(ZH2D).LT.ABS(RBIAH(JLON,JGL))) ZHEFF = 0.
! si le biais courant est inferieur au biais effectif on le garde
                  IF (ABS(ZT2D).LT.ABS(ZTEFF)) ZTEFF = ZT2D
                  IF (ABS(ZH2D).LT.ABS(ZHEFF)) ZHEFF = ZH2D
                  ZT2D = ZTEFF
                  ZH2D = ZHEFF              

! increments bruts

                  ZWSD = ZCWST*ZT2D + ZCWSH*ZH2D
                  ZWPD = ZCWPT*ZT2D + ZCWPH*ZH2D

! limitations sur les corrections
! pas d'analyse de ws si pas d'evaporation sur sol nu
                  IF (PGP(IROF,MXTRP20+5)-PGP(IROF,MXTRP20+6).GE.0.)THEN
                    ZWSD = 0.
                  ENDIF
! analyse de wp limitee pour assurer veg*wwilt <= wp <= SWFC*wfc
                  IF ( LIMVEG ) THEN
                    ZWPR = ZIWP(IROF)/(PGP(IROF,MVVD2)*GCONV)
                    IF ( ZWPR.GT.ZWFC(IROF)*SWFC ) THEN
                      IF ( LHUMID ) THEN
                        ZWPD = MIN(0.,ZWPD)
                      ELSE
                        ZWPD = 0.
                      ENDIF
                    ELSEIF ( ZWPR.LT.ZWWILT(IROF)*ZVEG ) THEN
                      IF ( LHUMID ) THEN
                        ZWPD = MAX(0.,ZWPD)
                      ELSE
                        ZWPD = 0.
                      ENDIF
                    ELSE
                      ZWPD1 = ZWWILT(IROF)*ZVEG -ZWPR
                      ZWPD2 = ZWFC(IROF)*SWFC   -ZWPR
                      ZWPD = MAX(ZWPD1,MIN(ZWPD2,ZWPD))
                    ENDIF
! analyse de ws limitee pour assurer veg*wwilt <= ws <= SWFC*wfc
                    ZWSR = ZIWS(IROF)/(RD1*GCONV)
                    IF ( ZWSR.GT.ZWFC(IROF)*SWFC ) THEN
                      IF ( LHUMID ) THEN
                        ZWSD = MIN(0.,ZWSD)
                      ELSE
                        ZWSD = 0.
                      ENDIF
                    ELSEIF ( ZWSR.LT.ZWWILT(IROF)*ZVEG) THEN
                      IF (LHUMID) THEN
                        ZWSD = MAX(0.,ZWSD)
                      ELSE
                        ZWSD = 0.
                      ENDIF
                    ELSE
                      ZWSD1 = ZWWILT(IROF)*ZVEG -ZWSR
                      ZWSD2 = ZWFC(IROF)*SWFC   -ZWSR
                      ZWSD = MAX(ZWSD1,MIN(ZWSD2,ZWSD))
                    ENDIF
                  ENDIF
                ELSE
! conditions locales d'analyse de surface non satisfaites
                  ZWSD= 0.
                  ZWPD= 0.
                ENDIF

! lissage des increments d'analyse de wp
                IF ( LISSEW ) THEN
                  ZWPDX = ZWPD
                  IF ( NLISSEW.GE.3 ) THEN
                    ZWPD = .25*( RINCW(JLON,JGL,3) + RINCW(JLON,JGL,2)
     &                         + RINCW(JLON,JGL,1) + ZWPDX             )
                  ELSE
                    ZWPD = 0.
                  ENDIF   
                  IF ( NLISSEW.GE.2 ) THEN
                    RINCW(JLON,JGL,3) = RINCW(JLON,JGL,2)
                  ENDIF   
                  IF ( NLISSEW.GE.1 ) THEN
                    RINCW(JLON,JGL,2) = RINCW(JLON,JGL,1)
                  ENDIF   
                  RINCW(JLON,JGL,1) = ZWPDX
                ENDIF   

! report des increments sur Ws, Wp
                ZWSA = PGP(IROF,MWRENU0) + ZWSD*RD1*GCONV
                ZWPA = PGP(IROF,MQLINU0) + ZWPD*PGP(IROF,MVVD2)*GCONV
                PGP(IROF,MWRENU0) = MAX(0.,MIN(ZWSMX(IROF),ZWSA))
! contenu en eau total minimum
                ZWPMIN = ZEPW*PGP(IROF,MVVD2)*GCONV
                PGP(IROF,MQLINU0) = MAX(PGP(IROF,MWRENU0),ZWPMIN,
     &                                  MIN(ZWPMX(IROF),ZWPA))

!*   2.3  Analyse d'humidite elementaire

              ELSE

                ZWSMSPI = WSMX/RPI

! report de l'increment d'humidite a 2m sur l'humidite de surface Hs
                ZHSP = 0.5 * (1. - COS(PGP(IROF,MWRENU0)/ZWSMSPI))
                ZHSA = MAX(0.,MIN(1.,ZHSP+ZH2D))
                PGP(IROF,MWRENU0) = ZWSMSPI * ACOS(1.-2.*ZHSA)

! report de l'increment de Ws sur Wp
                ZWSD = PGP(IROF,MWRENU0)-ZIWS(IROF)
                PGP(IROF,MQLINU0) = MAX(0.,MIN(WPMX,PGP(IROF,MQLINU0)+
     &           ZWSD))
              ENDIF

            ENDIF

!*   2.4  Rappel vers la climatologie

! mise a jour des champs climatologiques
            IF ( .NOT. LCLIM ) THEN
              ZTSC = ZITS(IROF)
              ZTPC = ZITP(IROF)
              ZWSC = ZIWS(IROF)
              ZWPC = ZIWP(IROF)
              ZSNC = PGP(IROF,MFSNNU0)
            ELSEIF ( LSOLV ) THEN
              ZTSC = PGP(IROF,MVXTSC)
              ZTPC = PGP(IROF,MVXTPC)
              ZWSC = PGP(IROF,MVXPWS) * ZWSMX(IROF)
              ZWPC = PGP(IROF,MVXPWP) * ZWPMX(IROF)
              ZSNC = PGP(IROF,MVXSNO)
            ELSE
              ZTSC = PGP(IROF,MVXTSC)
              ZTPC = PGP(IROF,MVXTPC)
              ZWSC = PGP(IROF,MVXPWS) * WSMX
              ZWPC = PGP(IROF,MVXPWP) * WPMX
              ZSNC = PGP(IROF,MVXSNO)
            ENDIF

            ZCLIM = RCLIMCA /(1.+RCLIMN*ZNEIG)
! Rappel de Ts
            ZCLIMCA = RCLIMTS * ZCLIM
            PGP(IROF,MTRENU0) = (1.-ZCLIMCA)*PGP(IROF,MTRENU0)
     &                        +    ZCLIMCA  *ZTSC
! Rappel de Tp
            ZCLIMCA = RCLIMTP * RCLIMCA
            PGP(IROF,MTSLNU0) = (1.-ZCLIMCA)*PGP(IROF,MTSLNU0)
     &                        +    ZCLIMCA  *ZTPC
! Rappel de Ws
            ZCLIMCA = RCLIMWS * ZCLIM
            ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.,RCLIMV*ZCLIMCA)* (1.-ZVEG)
            PGP(IROF,MWRENU0) = (1.-ZCLIMCA)*PGP(IROF,MWRENU0)
     &                        +    ZCLIMCA  *ZWSC
! Rappel de Wp
            ZCLIMCA = RCLIMWP * ZCLIM
            ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.,RCLIMV*ZCLIMCA)* (1.-ZVEG)
            PGP(IROF,MQLINU0) = (1.-ZCLIMCA)*PGP(IROF,MQLINU0)
     &                        +    ZCLIMCA  *ZWPC

! rappel de Sn avec correction eventuelle pour fonte
            IF ( .NOT. LAESNM ) THEN
              ZSNA = (1.-RCLIMCA)*PGP(IROF,MFSNNU0)+RCLIMCA*ZSNC
              ZCOEF= 0.025/21600. * ZECHGU
              ZMSN = MAX (0., ZCOEF*(RT2M5(JLON,JGL)-RTT))
              PGP(IROF,MFSNNU0) = MAX (ZSNA-ZMSN ,0.)
            ENDIF

!*   2.5  Rappel de SST, sur mer

          ELSEIF ( PGP(IROF,MVFITM).LE.0.5
     &           .AND. RCLISST.NE.0. .AND. LCLIM ) THEN
            PGP(IROF,MTRENU0) = (1.-RCLISST)*PGP(IROF,MTRENU0)
     &                         +   RCLISST  *PGP(IROF,MVXTSC)
            PGP(IROF,MTSLNU0) = PGP(IROF,MTRENU0)
          ENDIF

!*   2.6  Calcul des increments d'analyse

          ZITS(IROF) = PGP(IROF,MTRENU0) - ZITS(IROF)
          ZITP(IROF) = PGP(IROF,MTSLNU0) - ZITP(IROF)
          ZIWS(IROF) = PGP(IROF,MWRENU0) - ZIWS(IROF)
          ZIWP(IROF) = PGP(IROF,MQLINU0) - ZIWP(IROF)

        ENDDO
      ENDDO

!**-----------------------------------------------------------------------
!**  - 3 - Impression statistiques champs analyses.
!**        ----------------------------------------


!*   3.1  Champs bruts

      CALL CACDGU(KTASK, 'TS ANALYSE      ',39, PGP(1,MTRENU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'TP ANALYSE      ',42, PGP(1,MTSLNU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WS ANALYSE      ',45, PGP(1,MWRENU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WP ANALYSE      ',48, PGP(1,MQLINU0),
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)

!*   3.2  Increments

      CALL CACDGU(KTASK, 'TS ANA-GUE      ',40, ZITS,
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'TP ANA-GUE      ',43, ZITP,
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WS ANA-GUE      ',46, ZIWS,
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)
      CALL CACDGU(KTASK, 'WP ANA-GUE      ',49, ZIWP,
     &            NPROMA, NSTABUF(1), 1, NDLUX, KGL1, KGL2, 1, 1)

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACSTS
