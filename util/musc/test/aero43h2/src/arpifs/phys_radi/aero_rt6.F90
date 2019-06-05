      SUBROUTINE AERO_RT6( KHOR, KLEV, KSTART, KSTOP,        &
     &                     KAERO, PSCOS, PAER, RH,           &
!    -- OUTPUT --
     &                     LWA, LWT, SWT, SWTAUA, SWTD, SWR, &
     &                     PAEROTAU, PAEROSSA, PAEROG    )

!     ==================================================================
!     Purpose:
!     --------
!     *AERO_RT6* : Calculate aerosol layer transmittances. Also, 
!                  calculate absorption aerosol optical thicknesses of 
!                  all model levels.
!
!                  Notice that this is a BETA-version and that the 
!                  optical properties are calculated specifically for 
!                  the radiation scheme HLRADIA used in HARMONIE. In 
!                  order to use this routine with other radiation 
!                  schemes the aerosol optical properties must be 
!                  re-calculated for the spectral bands of those 
!                  schemes. Also, this routine only works with the six 
!                  aerosol types in Harmonie >37h, i.e. KAERO must be 6!
!
!     Variable     Type         Content
!     ========     ====         =======
!
!     PAER         INPUT        Model level aerosol optical depths.
!     KAERO        INPUT        Number of aerosol types (6).
!     KHOR         INPUT        Number of horizontal grid points pro-
!                               cessed at a time.
!     KLEV         INPUT        Number of vertical levels.
!     KSTART       INPUT        Starting index for horizontal loops.
!     KSTOP        INPUT        Ending index for horizontal loops.
!     RH           INPUT        Relative humidity at model levels.
!     PSCOS        INPUT        Cosine of solar zenith angle.
!     LWA          OUTPUT       LW absorptance of aerosol layer.
!     LWT          OUTPUT       LW transmittance of aerosol layer.
!     SWR          OUTPUT       SW reflectance of aerosol layer.
!     SWTD         OUTPUT       SW diffuse transmittance of aerosol 
!                               layer.
!     SWT          OUTPUT       SW total transmittance of aerosol layer.
!     SWTAUA       OUTPUT       SW absorption optical thickness of 
!                               aerosol layer.
!     ------------------------------------------------------------------
!     PAEROTAU     OUTPUT       Optical thickness of aerosol layer.
!     PAEROG       OUTPUT       Asymmetry factor of aerosol layer.
!     PAEROSSA     OUTPUT       Single scattering albedo of aerosol 
!                               layer.
!
!     Author:   Kristian P. Nielsen                         2012-02-24
!     -------
!     Updates:  Laura Rontu, reorganisation of setup, input 2014-11-09
!
!     ==================================================================
!     1.    Declarations:
!     ==================================================================

USE PARKIND1  ,ONLY : JPIM , JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YHLRAD    ,ONLY : COSMIN
USE YOAERT6   ,ONLY : ZBETA,  ZSSA,  ZG,  Z550FACT, ZRH,      &
    &                 ZBETAB, ZSSAB, ZGB, Z550FACB
USE YOMLSFORC, ONLY : LMUSCLFA, NMUSCLFA


       IMPLICIT NONE
      
!     ------------------------------------------------------------------
!     1.1   INPUT VARIABLES:
!     ------------------------------------------------------------------

      INTEGER(KIND=JPIM),INTENT(IN)   :: KAERO
      INTEGER(KIND=JPIM),INTENT(IN)   :: KHOR 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KLEV 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KSTART 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KSTOP 
      REAL(KIND=JPRB),   INTENT(IN)   :: PSCOS(KHOR) 
      REAL(KIND=JPRB),   INTENT(IN)   :: RH(KHOR,KLEV) 
      REAL(KIND=JPRB),   INTENT(IN)   :: PAER(KHOR,KLEV,KAERO)

!     ------------------------------------------------------------------
!     1.2   OUTPUT VARIABLES:
!     ------------------------------------------------------------------

      REAL(KIND=JPRB),   INTENT(OUT)  :: LWA(KHOR)
      REAL(KIND=JPRB),   INTENT(OUT)  :: LWT(KHOR)
      REAL(KIND=JPRB),   INTENT(OUT)  :: SWR(KHOR)
      REAL(KIND=JPRB),   INTENT(OUT)  :: SWT(KHOR)
      REAL(KIND=JPRB),   INTENT(OUT)  :: SWTAUA(KHOR,KLEV) 
      REAL(KIND=JPRB),   INTENT(OUT)  :: SWTD(KHOR) 
      REAL(KIND=JPRB),   INTENT(OUT)  :: PAEROTAU(KHOR,2)
      REAL(KIND=JPRB),   INTENT(OUT)  :: PAEROG(KHOR,2)
      REAL(KIND=JPRB),   INTENT(OUT)  :: PAEROSSA(KHOR,2)

!     ------------------------------------------------------------------
!     1.3   LOCAL VARIABLES:
!     ------------------------------------------------------------------

      REAL(KIND=JPRB),   PARAMETER    :: ZEPS=1.E-9 ! kg/m^2 = 1 µg/m^2
      REAL(KIND=JPRB),   PARAMETER    :: ZPI=3.141592653589793238
      INTEGER(KIND=JPIM)              :: IZ
      INTEGER(KIND=JPIM)              :: JA
      INTEGER(KIND=JPIM)              :: JH
      INTEGER(KIND=JPIM)              :: JK
      INTEGER(KIND=JPIM)              :: JL
      INTEGER(KIND=JPIM)              :: JS
      REAL(KIND=JPRB)                 :: ZA
      REAL(KIND=JPRB)                 :: ZAL
      REAL(KIND=JPRB)                 :: ZD
      REAL(KIND=JPRB)                 :: ZDEE
      REAL(KIND=JPRB)                 :: ZDENOM1
      REAL(KIND=JPRB)                 :: ZDENOM
      REAL(KIND=JPRB)                 :: ZDIFF(8)
      REAL(KIND=JPRB)                 :: ZFACT
      REAL(KIND=JPRB)                 :: ZGAMMA
      REAL(KIND=JPRB)                 :: ZGTMP
      REAL(KIND=JPRB)                 :: ZH
      REAL(KIND=JPRB)                 :: ZMUAV
      REAL(KIND=JPRB)                 :: ZRHOINF
      REAL(KIND=JPRB)                 :: ZSCOS
      REAL(KIND=JPRB)                 :: ZSQRTA
      REAL(KIND=JPRB)                 :: ZSSASCALE
      REAL(KIND=JPRB)                 :: ZSSATMP
      REAL(KIND=JPRB)                 :: ZTAUAL
      REAL(KIND=JPRB)                 :: ZTAU
      REAL(KIND=JPRB)                 :: ZTAUTMP
      REAL(KIND=JPRB)                 :: ZTAUSCALE
      REAL(KIND=JPRB)                 :: ZTHERML
      REAL(KIND=JPRB)                 :: ZZG
      REAL(KIND=JPRB)                 :: ZZSSA

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AERO_RT6',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!     2. Definition of basic aerosol optical properties moved to the 
!        module YOAERT6, initialised by SUAERT6, called by SUPHMF
!     ------------------------------------------------------------------

!     3. Calculate absorptances, transmittances and reflectances:
!     ==================================================================
      
      ZMUAV = 1./SQRT(3.)
      DO JL=KSTART,KSTOP
         ZSCOS = PSCOS(JL)
         LWA(JL)  = 0.
         LWT(JL)  = 1.
         SWR(JL)  = 0.
         SWT(JL)  = 1.
         SWTD(JL) = 0.

         DO JS=1,2
            DO JA=4,6		!other  aerosol types from setup
               DO JK=1,KLEV
                  IF ( RH(JL,JK).GE.0.99 ) THEN
                     ZBETA(JA,JS) = ZBETAB(8,JA-3,JS)
                     ZSSA(JA,JS)  = ZSSAB(8,JA-3,JS)
                     ZG(JA,JS)    = ZGB(8,JA-3,JS)
                     Z550FACT(JA) = Z550FACB(8,JA-3)
                  ELSE
                     ZDIFF = RH(JL,JK) - ZRH
                     IZ = MINLOC(ZDIFF, 1, ZDIFF.GE.0.0) 
                     ZH = ZDIFF(IZ)/(ZRH(IZ+1)-ZRH(IZ))
                     ZBETA(JA,JS) = ZBETAB(IZ,JA-3,JS)*(1.-ZH) + &
     &                              ZBETAB(IZ+1,JA-3,JS)*ZH
                     ZSSA(JA,JS)  = ZSSAB(IZ,JA-3,JS)*(1.-ZH) + &
     &                              ZSSAB(IZ+1,JA-3,JS)*ZH
                     ZG(JA,JS)    = ZGB(IZ,JA-3,JS)*(1.-ZH) + &
     &                              ZGB(IZ+1,JA-3,JS)*ZH
                     IF(JS.EQ.1)Z550FACT(JA)=Z550FACB(IZ,JA-3)*(1.-ZH) &
     &                                       + Z550FACB(IZ+1,JA-3)*ZH
                  ENDIF
               ENDDO
            ENDDO

            IF (JS.EQ.1.AND.ZSCOS.LE.1.E-5) CYCLE ! no SW effects during night
            ZTAUTMP = 0.0
            ZSSATMP = 0.0
            ZGTMP   = 0.0

            DO JK=1,KLEV
               IF (JS.EQ.1) ZTAUAL = 0.0
! APL_AROME LAND AEROSOLS:
               ZTAU = PAER(JL,JK,1)*(.3175*Z550FACT(1) + &
     &                               .6659*Z550FACT(5) + &
     &                               .0166*Z550FACT(3))
               IF (JS.EQ.2) ZTAU = ZTAU * &
     &                      (ZBETA(1,2)*.3175 + ZBETA(5,2)*.6659 + &
     &                       ZBETA(3,2)*.0166) / &
     &                      (ZBETA(1,1)*.3175 + ZBETA(5,1)*.6659 + &
     &                       ZBETA(3,1)*.0166)
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZZSSA   = ZSSA(1,JS)*.3175 + ZSSA(5,JS)*.6659 + &
     &                      ZSSA(3,JS)*.0166
                  ZZG     = ZG(1,JS)*ZSSA(1,JS)*.3175 + &
     &                      ZG(5,JS)*ZSSA(5,JS)*.6659 + &
     &                      ZG(3,JS)*ZSSA(3,JS)*.0166
                  ZSSATMP = ZSSATMP + ZZSSA*ZTAU
                  IF (JS.EQ.1) THEN
                     IF (ZZSSA.LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZZSSA)
                     ENDIF
                  ENDIF
                  ZGTMP  = ZGTMP + ZZG*ZZSSA*ZTAU
               ENDIF
! APL_AROME SEA AEROSOLS:
               ZTAU = PAER(JL,JK,2)*(.0460*Z550FACT(5) + &
     &                               .9540*Z550FACT(4))
               IF (JS.EQ.2) ZTAU = ZTAU * &
     &                      (ZBETA(5,2)*.0460 + ZBETA(4,2)*.9540 ) / &
     &                      (ZBETA(5,1)*.0460 + ZBETA(4,1)*.9540 )
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZZSSA   = ZSSA(5,JS)*.0460 + ZSSA(4,JS)*.9540
                  ZZG     = ZG(5,JS)*ZSSA(5,JS)*.0460 + &
     &                      ZG(4,JS)*ZSSA(4,JS)*.9540
                  ZSSATMP = ZSSATMP + ZZSSA*ZTAU
                  IF (JS.EQ.1) THEN
                     IF (ZZSSA.LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZZSSA)
                     ENDIF
                  ENDIF
                  ZGTMP  = ZGTMP + ZZG*ZZSSA*ZTAU
               ENDIF
! APL_AROME DESERT AEROSOLS:
               ZTAU = PAER(JL,JK,3)*(.0177*Z550FACT(5) + &
     &                               .9823*Z550FACT(2))
               IF (JS.EQ.2) ZTAU = ZTAU * &
     &                      (ZBETA(5,2)*.0177 + ZBETA(2,2)*.9823 ) / &
     &                      (ZBETA(5,1)*.0177 + ZBETA(2,1)*.9823 )
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZZSSA   = ZSSA(5,JS)*.0177 + ZSSA(2,JS)*.9823
                  ZZG     = ZG(5,JS)*ZSSA(5,JS)*.0177 + &
     &                      ZG(2,JS)*ZSSA(2,JS)*.9823
                  ZSSATMP = ZSSATMP + ZZSSA*ZTAU
                  IF (JS.EQ.1) THEN
                     IF (ZZSSA.LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZZSSA)
                     ENDIF
                  ENDIF
                  ZGTMP  = ZGTMP + ZZG*ZZSSA*ZTAU
               ENDIF
! APL_AROME URBAN AEROSOLS:
               ZTAU = PAER(JL,JK,4)*(.2892*Z550FACT(1) + &
     &                               .6476*Z550FACT(5) + &
     &                               .0632*Z550FACT(3))
               IF (JS.EQ.2) ZTAU = ZTAU * &
     &                      (ZBETA(1,2)*.2892 + ZBETA(5,2)*.6476 + &
     &                       ZBETA(3,2)*.0632) / &
     &                      (ZBETA(1,1)*.2892 + ZBETA(5,1)*.6476 + &
     &                       ZBETA(3,1)*.0632)
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZZSSA   = ZSSA(1,JS)*.2892 + ZSSA(5,JS)*.6476 + &
    &                       ZSSA(3,JS)*.0632
                  ZZG     = ZG(1,JS)*ZSSA(1,JS)*.2892 + &
    &                       ZG(5,JS)*ZSSA(5,JS)*.6476 + &
    &                       ZG(3,JS)*ZSSA(3,JS)*.0632
                  ZSSATMP = ZSSATMP + ZZSSA*ZTAU
                  IF (JS.EQ.1) THEN
                     IF (ZZSSA.LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZZSSA)
                     ENDIF
                  ENDIF
                  ZGTMP = ZGTMP + ZZG*ZZSSA*ZTAU
               ENDIF
! APL_AROME VOLCANIC AEROSOLS:
               ZTAU = PAER(JL,JK,5)*Z550FACT(6)
               IF (JS.EQ.2) ZTAU = ZTAU*ZBETA(6,2)/ZBETA(6,1)
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZSSATMP = ZSSATMP + ZTAU*ZSSA(6,JS)
                  IF (JS.EQ.1) THEN
                     IF (ZSSA(6,JS).LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZSSA(6,JS))
                     ENDIF
                  ENDIF
                  ZGTMP  = ZGTMP + ZTAU*ZSSA(6,JS)*ZG(6,JS)
               ENDIF
! APL_AROME STRATOSPHERIC (SULPHATE) AEROSOLS:
               ZTAU = PAER(JL,JK,6)*Z550FACT(6)
               IF (JS.EQ.2) ZTAU = ZTAU*ZBETA(6,2)/ZBETA(6,1)
               IF (ZTAU.GT.ZEPS) THEN
                  ZTAUTMP = ZTAUTMP + ZTAU
                  ZSSATMP = ZSSATMP + ZTAU*ZSSA(6,JS)
                  IF (JS.EQ.1) THEN
                     IF (ZSSA(6,JS).LT.0.9999) THEN
                        ZTAUAL = ZTAUAL + ZTAU*(1.-ZSSA(6,JS))
                     ENDIF
                  ENDIF
                  ZGTMP  = ZGTMP + ZTAU*ZSSA(6,JS)*ZG(6,JS)
               ENDIF
               IF (JS.EQ.1) THEN
                  SWTAUA(JL,JK) = ZTAUAL
               ENDIF
            ENDDO
            PAEROTAU(JL,JS) = ZTAUTMP + ZEPS
            IF (ZTAUTMP.GT.ZEPS) THEN
               PAEROSSA(JL,JS) = ZSSATMP / ZTAUTMP
               PAEROG(JL,JS)   = ZGTMP / ZSSATMP
            ELSE
               PAEROSSA(JL,JS) = 1._JPRB ! DUMMY VALUE
               PAEROG(JL,JS)   = 0._JPRB ! DUMMY VALUE
            ENDIF
         ENDDO

         IF (PAEROTAU(JL,1).GT.0.0.AND.ZSCOS.GT.COSMIN) THEN
            ZFACT = 1.-PAEROG(JL,1)*PAEROSSA(JL,1)
            ZTAUSCALE = ZFACT*PAEROTAU(JL,1)
            ZSSASCALE = ((1.-PAEROG(JL,1))*PAEROSSA(JL,1))/ZFACT
            IF (PAEROSSA(JL,1).LT.0.9999) THEN
               ZSQRTA   = SQRT(MAX(1._JPRB-ZSSASCALE,0._JPRB))
               ZTHERML  = ZSQRTA/ZMUAV
               IF (ZTHERML**2._JPRB*ZSCOS**2._JPRB.EQ.1.0) THEN
                  ZDENOM1 = 2._JPRB * ZMUAV / ZSSASCALE * &
     &                    (1._JPRB-ZTHERML**2._JPRB*ZSCOS**2._JPRB+ZEPS)
               ELSE
                  ZDENOM1 = 2._JPRB * ZMUAV / ZSSASCALE * &
     &                    (1._JPRB-ZTHERML**2._JPRB*ZSCOS**2._JPRB)
               ENDIF
               ZRHOINF = (1-ZSQRTA)/(1+ZSQRTA)
               IF (ZTHERML*ZTAUSCALE.GT.5.) THEN
                  SWTD(JL) = ((ZMUAV+ZSCOS)*EXP(-ZTHERML*ZTAUSCALE) - &
     &                        (ZMUAV+ZSCOS)*EXP(-ZTAUSCALE/ZSCOS)) / &
     &                       ZDENOM1
                  SWR(JL)  = (ZRHOINF*(ZMUAV+ZSCOS)* &
     &                        EXP(-ZTHERML*ZTAUSCALE) + &
     &                        (ZMUAV-ZSCOS)*EXP(-ZTAUSCALE/ZSCOS)) / &
     &                       ZDENOM1
               ELSE
                  ZDEE     = EXP(ZTHERML*ZTAUSCALE) - &
     &                       ZRHOINF**2.*EXP(-ZTHERML*ZTAUSCALE)
                  ZA       = -(ZRHOINF*(ZMUAV+ZSCOS)* &
     &                                 EXP(-ZTHERML*ZTAUSCALE) + &
     &                         (ZMUAV-ZSCOS)*EXP(-ZTAUSCALE/ZSCOS)) &
     &                        /ZDEE/ZDENOM1
                  ZD       = ((ZMUAV+ZSCOS)*EXP(ZTHERML*ZTAUSCALE) + &
     &                     ZRHOINF*(ZMUAV-ZSCOS)*EXP(-ZTAUSCALE/ZSCOS))&
     &                       /ZDEE/ZDENOM1
                  SWTD(JL) = ZRHOINF*ZA*EXP(ZTHERML*ZTAUSCALE) + &
     &                       ZD*EXP(-ZTHERML*ZTAUSCALE) - &
     &                       (ZSCOS+ZMUAV)*EXP(-ZTAUSCALE/ZSCOS)/ZDENOM1
                  SWR(JL)  = ZA*EXP(ZTHERML*ZTAUSCALE) + &
     &                       ZRHOINF*ZD*EXP(-ZTHERML*ZTAUSCALE) - &
     &                       (ZSCOS+ZMUAV)*EXP(-ZTAUSCALE/ZSCOS)/ZDENOM1
               ENDIF
               SWT(JL)  = SWTD(JL) + EXP(-ZTAUSCALE/ZSCOS)
            ELSE
               SWT(JL)  = (ZMUAV + ZSCOS + (ZMUAV-ZSCOS) &
     &                     *EXP(-ZTAUSCALE/ZSCOS)) / &
     &                    (ZTAUSCALE + 2.*ZMUAV)
               SWR(JL)  = (ZTAUSCALE + (ZMUAV-ZSCOS) &
     &                     *(1.-EXP(-ZTAUSCALE/ZSCOS))) / &
     &                    (ZTAUSCALE + 2.*ZMUAV)
               SWTD(JL) = SWT(JL) - EXP(-ZTAUSCALE/ZSCOS)
            ENDIF
            SWR(JL)=MAX(SWR(JL),0.0_JPRB)
            SWT(JL)=MAX(SWT(JL),0.0_JPRB)
            SWTD(JL)=MAX(SWTD(JL),0.0_JPRB)
         ENDIF
         IF (PAEROTAU(JL,2).GT.0.0) THEN
            ZFACT     = 1.-PAEROG(JL,2)*PAEROSSA(JL,2)
            ZTAUSCALE = ZFACT*PAEROTAU(JL,2)
            ZSSASCALE = ((1.-PAEROG(JL,2))*PAEROSSA(JL,2))/ZFACT
            ZSQRTA    = SQRT(MAX(1._JPRB-ZSSASCALE,0._JPRB))
            ZRHOINF   = (1-ZSQRTA)/(1+ZSQRTA)
            ZGAMMA    = ZSQRTA/ZMUAV
            IF (ZGAMMA*ZTAUSCALE.LE.0.0001) THEN
               LWT(JL)= 1._JPRB
               LWA(JL)= 0._JPRB
            ELSE IF (ZGAMMA*ZTAUSCALE.LT.7.0) THEN
               ZDENOM = EXP(ZGAMMA*ZTAUSCALE) - &
     &                  ZRHOINF**2.*EXP(-ZGAMMA*ZTAUSCALE)
               LWT(JL)= (1-ZRHOINF**2.)/ZDENOM
               LWA(JL)= 1._JPRB - LWT(JL) - &
     &                  ZRHOINF/ZDENOM*(EXP(ZGAMMA*ZTAUSCALE) - &
     &                                  EXP(-ZGAMMA*ZTAUSCALE))
               IF (ABS(LWA(JL)).LT.0.0001) LWA(JL)= 0._JPRB
            ELSE
               LWT(JL)= 0._JPRB
               LWA(JL)= 1._JPRB - ZRHOINF
            ENDIF
         ENDIF
      ENDDO

    IF (LHOOK) CALL DR_HOOK('AERO_RT6', 1,ZHOOK_HANDLE)
    END SUBROUTINE AERO_RT6
