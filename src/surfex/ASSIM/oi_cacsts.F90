!option! -O nomove
!****---------------------------------------------------------------------------
!****   CACSTS : Initialization of soil fields for ISBA force-restore
!****   ------
!****  Authors :   CB 01/91, BU 05/92, VC 05/93, DG 03/94, PA 09/95, DG 05/96
!****      Mod : E. Bazile 01/97 Soustraction du biais moyen de temperature
!****                            et/ou d'humidite pour les increments utilises
!****                            pour l'analyse de l'eau du sol
!****      Mod : D. Giard  03/99 ACSOL -> ACSOLW
!****            E. Bazile , F. Bouyssel : logical LLLACW is replaced by a 
!****                       continuous function ZDACW (LSOLV).
!****      Mod : F. Taillefer 09/02 : update of surface constants according to SST
!****      Mod : F. Bouyssel 02/04 : threshold using the solar zenithal angle
!****      Mod : E. Bazile 01/2007 : Parameter for the correction PSNS and WPI
!        M.Hamrud      01-Jul-2006  Revised surface fields
!        A.Trojakova   27-Jun-2007 bugfixing ZV10M (surface pointers)
!        F. Bouyssel    27-Mar-2011  Use of REPS2 instead of REPS3 for ZNEI
!****---------------------------------------------------------------------------
!
SUBROUTINE OI_CACSTS(KNBPT,PT2INC,PH2INC,PWGINC,PWS_O,                      &
                     KDAT,KSSSSS,                                           &
                     PTP,PWP,PTL,PSNS,PTS,PWS,                              &
                     PTCLS,PHCLS,PUCLS,PVCLS,PSSTC,PWPINC1,PWPINC2,PWPINC3, &
                     PT2MBIAS,PH2MBIAS,                                     &
                     PRRCL,PRRSL,PRRCN,PRRSN,PATMNEB,PEVAP,PEVAPTR,         &
                     PITM,PVEG,PALBF,PEMISF,PZ0F,                           &
                     PIVEG,PARG,PD2,PSAB,PLAI,PRSMIN,PZ0H,                  &
                     PTSC,PTPC,PWSC,PWPC,PSNC,PGELAT,PGELAM,PGEMU)  
!
!****---------------------------------------------------------------------------
!**  Purpose : Initialization of soil fields for ISBA force-restore
!**  ---
!**  CALL :
!**  ----------------
!**        CALL OI_CACSTS(....)
!**
!**  ARGUMENTS :
!**  ------------------        
!**                               
!**                      KNBPT  : dimension size
!**                      PT2INC : T2m analysis increment
!**                      PH2INC : RH2M analysis increment
!**                      PWGINC : 
!**                       PWS_O : 
!**                        IDAT : 
!**                      NSSSSS : 
!**                         PTP : 
!**                         PWP : 
!**                         PTL : 
!**                        PSNS : 
!**                         PTS : 
!**                         PWS : 
!**                       PTCLS : 
!**                       PHCLS : 
!**                       PUCLS : 
!**                       PVCLS : 
!**                       PSSTC : 
!**                     PWPINC1 : 
!**                     PWPINC2 : 
!**                     PWPINC3 : 
!**                    PT2MBIAS : 
!**                    PH2MBIAS : 
!**                       PRRCL : 
!**                       PRRSL : 
!**                       PRRCN : 
!**                       PRRSN : 
!**                     PATMNEB : 
!**                       PEVAP : 
!**                     PEVAPTR : 
!**                        PITM : 
!**                        PVEG : 
!**                       PALBF : 
!**                      PEMISF : 
!**                        PZ0F : 
!**                       PIVEG : 
!**                        PARG : 
!**                         PD2 : 
!**                        PSAB : 
!**                        PLAI : 
!**                      PRSMIN : 
!**                        PZ0H : 
!**                        PTSC : 
!**                        PTPC : 
!**                        PWSC : 
!**                        PWPC : 
!**                        PSNC : 
!**                      PGELAM, PGELAT, PGEMU : geographic coordinates
!**
!**  -------------------
!**  EXTERNAL CALLS : OI_CAVEGI, OI_FCTVEG, OI_ACSOLW, OI_ TSL
!**  --------
!**
!**  ALGORITHM :  - Update soil temperature
!**  ----------   - Update soil water and ice
!**               - Possible climatological relaxation
!***-----------------------------------------------------------------
!
USE MODD_CSTS,       ONLY : XG, XTT, XRHOLW, XDAY
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_ASSIM
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
USE MODI_OI_CAVEGI
USE MODI_OI_ACSOLW
USE MODI_OI_JACOBIANS
USE MODI_OI_TSL
USE MODI_OI_FCTVEG
USE MODI_OI_KALMAN_GAIN
!
IMPLICIT NONE
!
INTEGER,INTENT(IN)    :: KNBPT, KDAT, KSSSSS
!
REAL   ,INTENT(IN)    :: PT2INC(KNBPT) 
REAL   ,INTENT(IN)    :: PH2INC(KNBPT) 
REAL   ,INTENT(IN)    :: PWGINC(KNBPT)
REAL   ,INTENT(IN)    :: PWS_O(KNBPT)
REAL   ,INTENT(INOUT) :: PTP(KNBPT)
REAL   ,INTENT(INOUT) :: PWP(KNBPT)
REAL   ,INTENT(INOUT) :: PTL(KNBPT)
!*mh REAL   ,INTENT(INOUT) :: PSNS(KNBPT)
REAL   ,INTENT(IN)    :: PSNS(KNBPT)
REAL   ,INTENT(INOUT) :: PTS(KNBPT)
REAL   ,INTENT(INOUT) :: PWS(KNBPT)
REAL   ,INTENT(INOUT) :: PTCLS(KNBPT) 
REAL   ,INTENT(INOUT) :: PHCLS(KNBPT) 
REAL   ,INTENT(INOUT) :: PUCLS(KNBPT)
REAL   ,INTENT(INOUT) :: PVCLS(KNBPT)
REAL   ,INTENT(INOUT) :: PSSTC(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC1(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC2(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC3(KNBPT)
REAL   ,INTENT(INOUT) :: PT2MBIAS(KNBPT)
REAL   ,INTENT(INOUT) :: PH2MBIAS(KNBPT)
REAL   ,INTENT(IN)    :: PRRCL(KNBPT)
REAL   ,INTENT(IN)    :: PRRSL(KNBPT)
REAL   ,INTENT(IN)    :: PRRCN(KNBPT)
REAL   ,INTENT(IN)    :: PRRSN(KNBPT)
REAL   ,INTENT(IN)    :: PATMNEB(KNBPT)
REAL   ,INTENT(IN)    :: PEVAP(KNBPT)
REAL   ,INTENT(IN)    :: PEVAPTR(KNBPT)
REAL   ,INTENT(IN)    :: PITM(KNBPT) 
REAL   ,INTENT(IN)    :: PVEG(KNBPT) 
REAL   ,INTENT(IN)    :: PALBF(KNBPT)
REAL   ,INTENT(IN)    :: PEMISF(KNBPT)
REAL   ,INTENT(IN)    :: PZ0F(KNBPT)
REAL   ,INTENT(IN)    :: PIVEG(KNBPT)
REAL   ,INTENT(IN)    :: PARG(KNBPT)
REAL   ,INTENT(IN)    :: PD2(KNBPT)
REAL   ,INTENT(IN)    :: PSAB(KNBPT) 
REAL   ,INTENT(IN)    :: PLAI(KNBPT)
REAL   ,INTENT(IN)    :: PRSMIN(KNBPT)
REAL   ,INTENT(IN)    :: PZ0H(KNBPT)
REAL   ,INTENT(IN)    :: PTSC(KNBPT)
REAL   ,INTENT(IN)    :: PTPC(KNBPT)
REAL   ,INTENT(IN)    :: PWSC(KNBPT)
REAL   ,INTENT(IN)    :: PWPC(KNBPT)
REAL   ,INTENT(IN)    :: PSNC(KNBPT) 
REAL   ,INTENT(IN)    :: PGELAT(KNBPT) 
REAL   ,INTENT(IN)    :: PGELAM(KNBPT) 
REAL   ,INTENT(IN)    :: PGEMU(KNBPT)
!
REAL  :: VGAT1(24),VGAT2(24),VGAT3(24)
REAL  :: VGBT1(24),VGBT2(24),VGBT3(24)
REAL  :: VGCT1(24),VGCT2(24)
REAL  :: VGAH1(24),VGAH2(24),VGAH3(24)
REAL  :: VGBH1(24),VGBH2(24),VGBH3(24)
REAL  :: VGCH1(24),VGCH2(24)
REAL  :: SIGT2MP(24),SIGHP2(24)
!
REAL  :: VGST,VGSH,VGPT1,VGPH1,VGPT2,VGPH2,G1,G2,G3,G4
!
REAL :: ZITS(KNBPT), ZITP(KNBPT), ZIWS(KNBPT), ZIWP(KNBPT)
REAL :: ZIVEG(KNBPT), ZWFC(KNBPT), ZWWILT(KNBPT)
REAL :: ZWSMX(KNBPT), ZWPMX(KNBPT), ZWPI(KNBPT), ZWSAT(KNBPT)
!*mh REAL :: ZISN(KNBPT)
REAL :: ZDWG_DWG(KNBPT), ZDWG_DW2(KNBPT)
!
REAL    :: ZCLIM, ZCLIMCA, ZCOEF, ZCWPH, ZCWPT, ZCWSH,     &
            ZCWST, ZDW, ZECHGU, ZEVAP, ZGEL,                &
            ZH2D, ZHEFF, ZHSA, ZHSP, ZLAISRS, ZMSN, ZNEIG,  &
!* mh            ZPDN, ZPDS, ZPDT, ZPRECIP, ZSNA, ZSNC, ZT2D,    &
            ZPDN, ZPDS, ZPDT, ZPRECIP, ZSNA, ZT2D,          &
            ZTEFF, ZTINER, ZTPC, ZTSC, ZV10M, ZVEG, ZWP,    &
            ZWPA, ZWPC, ZWPD, ZWPD1, ZWPD2, ZWPDX, ZWPMIN,  &
            ZWPR, ZWSA, ZWSC, ZWSD, ZWSD1, ZWSD2, ZWSMSPI,  &
            ZWSR, ZZH, ZZT, ZDACW, ZMU0, ZMU0M, ZPDM, ZPDV, &
            ZK1,  ZK2, ZDACW2, ZPR_EVA, ZWSMIN, ZZVEG
!
INTEGER :: IH, JROF
LOGICAL :: GSGOBS
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OI_CACSTS',0,ZHOOK_HANDLE)
!
ZECHGU = REAL(NECHGU) * 3600.
!
!**  1. Initialization of raw polynomials and reference fields.
!
 CALL OI_CAVEGI(ZVGAT1,ZVGAT2,ZVGAT3,ZVGBT1,ZVGBT2,ZVGBT3,ZVGCT1,ZVGCT2, &
                ZVGAH1,ZVGAH2,ZVGAH3,ZVGBH1,ZVGBH2,ZVGBH3,ZVGCH1,ZVGCH2, &
                ZSIGT2MP,ZSIGHP2,GSGOBS) 
!
!
!*    Seuil d'evaporation min. pour analyse de W (SEVAP en mm/jour)

ZEVAP  = -SEVAP / XDAY

!*   1.2  Initialization of intermidiate variables
!
DO JROF = 1,KNBPT
  ZIVEG(JROF) = ANINT(PIVEG(JROF))
ENDDO
!
 CALL OI_ACSOLW (1, KNBPT,                        &
                 PARG, PD2, PWS, ZIVEG, PSAB,     &
                 LLDHMT,                          &
                 ZWFC, ZWPMX, ZWSAT, ZWSMX, ZWWILT)  
!
!* 1.3. Analytical Jacobians for WG assimilation
!
 CALL OI_JACOBIANS (KNBPT,PWS_O,PSAB,PARG,PD2,PWP,ZDWG_DWG,ZDWG_DW2) 
!
!**---------------------------------------------------------------------
!**  - 2 - Calculation of the analyzed fields

DO JROF = 1 , KNBPT

    ! Storage of the prognostic fields

    ZITS(JROF) = PTS(JROF)
    ZITP(JROF) = PTP(JROF)
    ZIWS(JROF) = PWS(JROF)
    ZIWP(JROF) = PWP(JROF)
    ZVEG       = PVEG(JROF)
!*mh    ZISN(JROF) = PSNS(JROF)
    ZNEIG      = MAX(0.0,PSNS(JROF)/(PSNS(JROF)+WCRIN))

    ! Surface analysis or relaxation to climatology

    IF (PWS(JROF)/=XUNDEF) THEN

        !==============================================
        !*   2.O  Initialization for surface analysis
        !==============================================

        ! Wind speed and total precipitation
        ZV10M=SQRT(PUCLS(JROF)**2+PVCLS(JROF)**2)
        ZPRECIP = MAX(0.,PRRCL(JROF))+ MAX(0.,PRRSL(JROF)) &
                 + MAX(0.,PRRCN(JROF))+ MAX(0.,PRRSN(JROF))  
 
        ! Surface water forcing to the superficial reservoir 
        ZPR_EVA = ZPRECIP + ABS(PEVAP(JROF))  

        ! Calculate solar zenith angles
        CALL OI_TSL(IDAT,NSSSSS,PGELAT(JROF),PGELAM(JROF),ZMU0,ZMU0M,IH)
        ZMU0 = ZMU0M

        ZDACW = MIN(1.0,MAX(0.0,ABS(REAL(NINT(ZIVEG(JROF))-NTVGLA))))   &
               * MIN(1.0,MAX(0.0,REAL(IH)))                              &
               * MIN(1.0,MAX(0.0,REAL(IDJ)/REAL(MINDJ)))                 &
               * MIN(1.0,MAX(0.0,1.0-ZV10M/(V10MX+REPS3)))               &
               * MIN(1.0,MAX(0.0,1.0-ZPRECIP/(SPRECIP+REPS3)))           &
               * MIN(1.0,MAX(0.0,1.0-ZWPI(JROF)/SICE))  

        ZDACW2 = MIN(1.0,MAX(0.0,1.0-ZPR_EVA/(SPRECIP2+REPS3)))         &
                * MIN(1.0,MAX(0.0,1.0-ZWPI(JROF)/SICE))  
        
        ! Correction coefficient: dependency on the local solar zenith angle
        IF ( SMU0 > REPS3 ) THEN
          ZPDM=0.5*(1.0+TANH(SMU0*(ZMU0-0.5)))
        ELSE
          ZPDM=1.0
        ENDIF
        ZDACW = ZDACW * ZPDM

        ! Correction coefficient: dependency on surface evaporation
        IF ( SEVAP > REPS3 ) THEN
          ZPDV=MIN(1.0,MAX(0.0,PEVAP(JROF)/ZEVAP))
        ELSE
          ZPDV=1.0
        ENDIF
        ZDACW = ZDACW * ZPDV

        ! Correction coefficient: dependency on cloudiness
        IF ( ANEBUL > REPS3 ) THEN
          ZPDN=1.0-ANEBUL*(PATMNEB(JROF)/ZECHGU)**NNEBUL
        ELSE
          ZPDN=1.0
        ENDIF
        ZDACW = ZDACW * ZPDN

        ! Screen level temperature and humidity increments
        ZT2D = PT2INC(JROF)
        ZH2D = PH2INC(JROF)

        !==============================================
        !*   2.1  Temperature analysis
        !==============================================

        ! transfer of the temperature increment to 2m on Ts and Tp with damping
        ZTINER = SODELX(1)/SODELX(0)
        IF (NNEIGT <= 0.OR. ZNEIG < REPS2) THEN
          ZPDT= 1.0
        ELSEIF (SNEIGT < REPS3) THEN
          ZPDT= 0.0
        ELSE
          ZPDT= (1.0- MIN(ZNEIG,SNEIGT)/SNEIGT)**NNEIGT
        ENDIF


        !==============================================
        !*   2.2  OI humidity analysis for ISBA
        !==============================================


        ! Correction coefficient: vegetation dependency
        CALL OI_FCTVEG(IH,ZVEG,                                               &
                        VGAT1,VGAT2,VGAT3,VGBT1,VGBT2,VGBT3,VGCT1,VGCT2,      &
                        VGAH1,VGAH2,VGAH3,VGBH1,VGBH2,VGBH3,VGCH1,VGCH2,      &
                        SIGT2MP,SIGHP2,                                       &
                        G1,G2,G3,G4,                                          &
                        VGST,VGSH,VGPT1,VGPH1,VGPT2,VGPH2)  

        ZLAISRS = PLAI(JROF)/MAX(1.0,PRSMIN(JROF))
        ZCWST   = VGST
        ZCWSH   = VGSH
        ZCWPT   = VGPT1 + ZLAISRS*VGPT2
        ZCWPH   = VGPH1 + ZLAISRS*VGPH2

        ! Correction coefficient: dependency on texture
        ZDW = (ZWFC(JROF)-ZWWILT(JROF))/ADWR

        ! Correction coefficient: dependency on observation errors
        IF ( LSGOBS ) THEN
          ZZT = G1 / G2
          ZZH = G3 / G4 
        ELSE
          ZZT = 1.0
          ZZH = 1.0
        ENDIF

        ! Correction coefficient: dependency on snow cover
        IF (NNEIGW <= 0.OR. ZNEIG < REPS2) THEN
          ZPDS= 1.0
        ELSEIF (SNEIGW < REPS3) THEN
          ZPDS= 0.0
        ELSE
          ZPDS= (1.0- MIN(ZNEIG,SNEIGW)/SNEIGW)**NNEIGW
        ENDIF
        ZDACW = ZDACW * ZPDS

        ZDACW2 = ZDACW2 * ZPDS

        ! Calculate the gross increments for ws=Ws/ds/ro, wp=Wp/dp/ro
        ! Final corrections
        ZCWST = ZCWST * ZDW * ZZT * ZDACW
        ZCWSH = ZCWSH * ZDW * ZZH * ZDACW
        ZCWPT = ZCWPT * ZDW * ZZT * ZDACW
        ZCWPH = ZCWPH * ZDW * ZZH * ZDACW

        ! Possible limitation of T2m and H2m
        ! limitation of the absolute value of increments
        IF (SIGT2MO < 0.0) ZT2D=MAX(SIGT2MO,MIN(-SIGT2MO,ZT2D))
        IF (SIGH2MO < 0.0) ZH2D=MAX(SIGH2MO,MIN(-SIGH2MO,ZH2D))

        ! Bias correction
        ! subtraction of mean bias if SCOEF(T/H) <> 1
        PT2MBIAS(JROF)= PT2MBIAS(JROF)*(1.0-SCOEFT)+ZT2D*SCOEFT    
        PH2MBIAS(JROF)= PH2MBIAS(JROF)*(1.0-SCOEFH)+ZH2D*SCOEFH    
        ZTEFF = ZT2D - PT2MBIAS(JROF)
        ZHEFF = ZH2D - PH2MBIAS(JROF)

        ! if the current bias is lower than the actual bias
        IF ( (SCOEFT /= 0.0) .OR. (SCOEFH /= 0.0) ) THEN
          IF (ABS(ZT2D) < ABS(ZTEFF)) ZTEFF = ZT2D
          IF (ABS(ZH2D) < ABS(ZHEFF)) ZHEFF = ZH2D
          ZT2D = ZTEFF
          ZH2D = ZHEFF
        ENDIF

        ! Gross increments
        IF (LOBSWG) THEN
          CALL OI_KALMAN_GAIN(ZDWG_DWG(JROF),ZDWG_DW2(JROF),PD2(JROF),ZK1,ZK2)
          ZWSD = ZK1*ZDACW2*PWGINC(JROF)
          ZWPD = ZK2*ZDACW2*PWGINC(JROF)
          IF (LOBS2M) THEN
            IF (PWGINC(JROF) == 0.0) THEN
              ZWSD = RSCALDW*(ZCWST*ZT2D + ZCWSH*ZH2D)
              ZWPD = RSCALDW*(ZCWPT*ZT2D + ZCWPH*ZH2D)                    
            ENDIF
          ENDIF 
        ELSEIF (LOBS2M) THEN
          ZWSD = RSCALDW*(ZCWST*ZT2D + ZCWSH*ZH2D)
          ZWPD = RSCALDW*(ZCWPT*ZT2D + ZCWPH*ZH2D)        
        ELSE
          ZWSD = 0.0
          ZWPD = 0.0
        ENDIF

        ! Limitations on correctons
        ! no ws analysis if no evaporation on bare soil
        IF (PEVAP(JROF)-PEVAPTR(JROF) >= 0.0 .AND. .NOT.LOBSWG)THEN
          ZWSD = 0.0
        ENDIF

        ! Lower limit for Wp set to  Wwilt instead of veg*Wwilt
        ZZVEG = ZVEG


        ! Analysis of wp (WG2) limited to ensure veg*wwilt <= wp <= SWFC*wfc
        IF ( LIMVEG ) THEN

          ZWPR = ZIWP(JROF)/(PD2(JROF)*XRHOLW)
          IF ( ZWPR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MIN(0.0,ZWPD)
            ELSE
              ZWPD = 0.0
            ENDIF
          ELSEIF ( ZWPR < ZWWILT(JROF)*ZZVEG ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MAX(0.0,ZWPD)
            ELSE
              ZWPD = 0.0
            ENDIF
          ELSE
            ZWPD1 = ZWWILT(JROF)*ZZVEG -ZWPR
            ZWPD2 = ZWFC(JROF)*SWFC   -ZWPR
            ZWPD = MAX(ZWPD1,MIN(ZWPD2,ZWPD))
          ENDIF

          ! Analysis of ws (WG1) limited to ensure veg*wwilt <= ws <= SWFC*wfc
          ZWSR = ZIWS(JROF)/(RD1*XRHOLW)
          IF ( ZWSR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWSD = MIN(0.0,ZWSD)
            ELSE
              ZWSD = 0.0
            ENDIF
          ELSEIF ( ZWSR < ZWWILT(JROF)*ZVEG) THEN
            IF (LHUMID) THEN
              ZWSD = MAX(0.0,ZWSD)
            ELSE
              ZWSD = 0.0
            ENDIF
          ELSE
            ZWSD1 = ZWWILT(JROF)*ZVEG -ZWSR
            ZWSD2 = ZWFC(JROF)*SWFC   -ZWSR
            ZWSD = MAX(ZWSD1,MIN(ZWSD2,ZWSD))
          ENDIF
        ENDIF

        ! Smoothing analysis increments of wp (WG2)
        IF ( LISSEW ) THEN
          ZWPDX = ZWPD
          IF ( NLISSEW >= 3 ) THEN
            ZWPD =.25*(PWPINC3(JROF)+PWPINC2(JROF)+PWPINC1(JROF)+ZWPDX)    
          ELSE
            ZWPD = 0.0
          ENDIF
          IF ( NLISSEW >= 2 ) THEN
            PWPINC3(JROF)=PWPINC2(JROF)
          ENDIF
          IF ( NLISSEW >= 1 ) THEN
            PWPINC2(JROF)=PWPINC1(JROF)
          ENDIF
          PWPINC1(JROF)=ZWPDX
        ENDIF

        ! Report of increments for Ws, Wp
        ZWSA = PWS(JROF) + ZWSD*RD1*XRHOLW
        ZWPA = PWP(JROF) + ZWPD*PD2(JROF)*XRHOLW
        ZWSMIN = REPS1*RD1*XRHOLW
        PWS(JROF) = MAX(ZWSMIN,MIN(ZWSMX(JROF),ZWSA))

        ! Minimum total water content
        ZWPMIN = MAX(PWS(JROF),REPS1*PD2(JROF)*XRHOLW)
        PWP(JROF) = MAX(ZWPMIN,MIN(ZWPMX(JROF),ZWPA))

        !=================================================
        !*   2.3  Relaxation towards climatological values
        !=================================================

        ! Set the climatological fields
        IF ( .NOT. LCLIM ) THEN
          ZTSC = ZITS(JROF)
          ZTPC = ZITP(JROF)
          ZWSC = ZIWS(JROF)
          ZWPC = ZIWP(JROF)
!* mh          ZSNC = PSNS(JROF)
        ELSE
          ZTSC = PTSC(JROF)
          ZTPC = PTPC(JROF)
          ZWSC = PWSC(JROF) * ZWSMX(JROF)
          ZWPC = PWPC(JROF) * ZWPMX(JROF)
!* mh          ZSNC = PSNC(JROF)
        ENDIF

        ZCLIM = RCLIMCA /(1.0+RCLIMN*ZNEIG)

        ! Relaxation for Ts (TG1)
        ZCLIMCA = RCLIMTS * ZCLIM
        PTS(JROF) = (1.0-ZCLIMCA)*PTS(JROF)+    ZCLIMCA  *ZTSC
        ! Relaxation for Tp (TG2)
        ZCLIMCA = RCLIMTP * RCLIMCA
        PTP(JROF) = (1.0-ZCLIMCA)*PTP(JROF)+    ZCLIMCA  *ZTPC
        ! Relaxation for Ws (WG1)
        ZCLIMCA = RCLIMWS * ZCLIM
        ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0,RCLIMV*ZCLIMCA)* (1.0-ZVEG)
        PWS(JROF) = (1.0-ZCLIMCA)*PWS(JROF)+    ZCLIMCA  *ZWSC
        ! Relaxation for Wp (WG2)
        ZCLIMCA = RCLIMWP * ZCLIM
        ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0,RCLIMV*ZCLIMCA)* (1.0-ZVEG)
        IF ( LFGEL ) THEN
          ! LFGEL: KEY FOR SOIL FREEZING WITH ISBA (LSOLV)
          ZWP = PWP(JROF)
          ZGEL = ZWPI(JROF) / MAX(ZWP+ZWPI(JROF),REPS3)
          ZWPC = ZWPC * (1.0 - MAX(0.0,MIN(1.0,ZGEL)))
          ZWPC = MAX(ZWPMIN,ZWPC)
        ENDIF
        PWP(JROF) = (1.0-ZCLIMCA)*PWP(JROF) + ZCLIMCA*ZWPC

        ! Relaxation for snow
!* mh        IF ( LRELCLIMSNOW ) THEN
!* mh         ZSNA = (1.0-RCLIMCA)*PSNS(JROF) + RCLIMCA*ZSNC
!* mh         ZCOEF= RSNSA/21600. * ZECHGU
!* mh         ZMSN = MAX (0.0, ZCOEF*(PTCLS(JROF)-XTT))**RSNSB
!* mh         PSNS(JROF) = MAX (ZSNA-ZMSN ,0.0)
!* mh        ENDIF

        IF (LFGEL) THEN
          ! LFGEL: KEY FOR SOIL FREEZING WITH ISBA (LSOLV)
          ZCOEF= RWPIA/21600. * ZECHGU
          ZMSN = MAX (0.0, ZCOEF*(PTCLS(JROF)-XTT))**RWPIB
          PTL(JROF)=MAX (ZWPI(JROF)-ZMSN ,0.0)
          PWP(JROF)=PWP(JROF)-PTL(JROF)+ZWPI(JROF)
        ENDIF
    ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('OI_CACSTS',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE GET_ZW(PWD,PIW,PD)
!
REAL, INTENT(INOUT) :: PWD
REAL, INTENT(IN) :: PIW, PD
REAL :: ZWR, ZWD1, ZWD2
!
ZWR = PIW / (PD*XRHOLW)
!
IF ( ZWR > ZWFC(JROF)*XSWFC ) THEN
  IF ( LHUMID ) THEN
    PWD = MIN(0.0,PWD)
  ELSE
    PWD = 0.0
  ENDIF
ELSEIF ( ZWR < ZWWILT(JROF)*PVEG(JROF)) THEN
  IF (LHUMID) THEN
    PWD = MAX(0.0,PWD)
  ELSE
    PWD = 0.0
  ENDIF
ELSE
  ZWD1 = ZWWILT(JROF)*PVEG(JROF) - ZWR
  ZWD2 = ZWFC(JROF)*XSWFC   - ZWR
  PWD = MAX(ZWD1,MIN(ZWD2,PWD))
ENDIF

END SUBROUTINE
!
!**---------------------------------------------------------------------
END SUBROUTINE OI_CACSTS
