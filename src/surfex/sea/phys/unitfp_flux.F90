MODULE MODI_UNITFP_FLUX
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
  INTERFACE 
    SUBROUTINE UNITFP_FLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
         & PVMOD,PZREF,PUREF,PPS,PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,PCE,PRI,&
         & PRESA,PRAIN,PZ0HSEA)
!common with water flux
REAL, DIMENSION(:), INTENT(IN)       :: PTA   ! air temperature at atm. level (K)
REAL, DIMENSION(:), INTENT(IN)       :: PQA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNA ! Exner function at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PRHOA ! air density at atm. level (kg/m3)
REAL, DIMENSION(:), INTENT(IN)       :: PVMOD ! module of wind at atm. wind level (m/s)
REAL, DIMENSION(:), INTENT(IN)       :: PZREF ! atm. level for temp. and humidity (m)
REAL, DIMENSION(:), INTENT(IN)       :: PUREF ! atm. level for wind (m)
REAL, DIMENSION(:), INTENT(IN)       :: PSST  ! Sea Surface Temperature (K)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNS ! Exner function at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PPS   ! air pressure at sea surface (Pa)
REAL, DIMENSION(:), INTENT(IN)       :: PRAIN ! precipitation rate (kg/s/m2)
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0SEA! roughness length over the ocean
!                                         
!  surface fluxes : latent heat, sensible heat, friction fluxes
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTH ! heat flux (W/m2)
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTQ ! water flux (kg/m2/s)
REAL, DIMENSION(:), INTENT(OUT)      :: PUSTAR! friction velocity (m/s)
!
! diagnostics
REAL, DIMENSION(:), INTENT(OUT)      :: PQSAT ! humidity at saturation
REAL, DIMENSION(:), INTENT(OUT)      :: PCD   ! heat drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCDN  ! momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCH   ! neutral momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCE   !transfer coef. for latent heat flux
REAL, DIMENSION(:), INTENT(OUT)      :: PRI   ! Richardson number
REAL, DIMENSION(:), INTENT(OUT)      :: PRESA ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)      :: PZ0HSEA ! heat roughness length
!
!

    END SUBROUTINE UNITFP_FLUX
  END INTERFACE 
END MODULE MODI_UNITFP_FLUX
!############################################################################
    SUBROUTINE UNITFP_FLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
         & PVMOD,PZREF,PUREF,PPS,PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,PCE,PRI,&
         & PRESA,PRAIN,PZ0HSEA)
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################################
!
!
!!****  *UNITFP_FLUX*  
!!
!!    PURPOSE
!!    -------
!      Calculate the surface fluxes of heat, moisture, and momentum over
!      sea surface with bulk algorithm COARE2.5b. 
!      Calibration multi-campaign of neutral transfer coefficient from
!       ALBATROS dataset (exp. POMME, CATCH, FETCH, SEMAPHORE, EQUALANT99)
!     
!!**  METHOD
!!    ------
! NB: Le critere de convergence repose sur les valeurs de ZUSEUIL, 
! ZTSEUIL, et ZQSEUIL. La CONVERGENCE doit etre obtenue en minimum ITERMAX 
! itérations.
! gustiness factor  Cf Eq.1 in Dea70b, en remplacant le terme de flux de flottabilite +w'Tv'
! par sa formulation en terme de longueurs d'echelle -ustar*tetavstar
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    REFERENCE
!!    ---------
!!      Fairall et al (1996), JGR, 3747-3764
!!      Gosnell et al (1995), JGR, 437-442
!!      Fairall et al (1996), JGR, 1295-1308
!!      
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Météo-France* (adapted from S. Belamari's code)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     15/03/2005
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XKARMAN, XG, XSTEFAN, XRD, XRV, &
                            XLVTT, XCL, XCPD, XCPV, XRHOLW, XTT,XP00
USE MODD_SEAFLUX_n
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : XZ0SN, XZ0HSN
USE MODD_WATER_PAR
!
USE MODI_WIND_THRESHOLD
USE MODI_SURFACE_RI
USE MODI_SURFACE_CD
USE MODI_SURFACE_AERO_COND
!
USE MODE_THERMOS
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:), INTENT(IN)       :: PTA   ! air temperature at atm. level (K)
REAL, DIMENSION(:), INTENT(IN)       :: PQA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNA ! Exner function at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PRHOA ! air density at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PVMOD ! module of wind at atm. wind level (m/s)
REAL, DIMENSION(:), INTENT(IN)       :: PZREF ! atm. level for temp. and humidity (m)
REAL, DIMENSION(:), INTENT(IN)       :: PUREF ! atm. level for wind (m)
REAL, DIMENSION(:), INTENT(IN)       :: PSST  ! Sea Surface Temperature (K)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNS ! Exner function at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PPS   ! air pressure at sea surface (Pa)
REAL, DIMENSION(:), INTENT(IN)       :: PRAIN !precipitation rate (kg/s/m2)
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0SEA! roughness length over the ocean
!                                                                                 
!  surface fluxes : latent heat, sensible heat, friction fluxes
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTH ! heat flux (W/m2)
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTQ ! water flux (kg/m2/s)
REAL, DIMENSION(:), INTENT(OUT)      :: PUSTAR! friction velocity (m/s)
!
! diagnostics
REAL, DIMENSION(:), INTENT(OUT)      :: PQSAT ! humidity at saturation
REAL, DIMENSION(:), INTENT(OUT)      :: PCD   ! heat drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCDN  ! momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCH   ! neutral momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)     :: PCE  !transfer coef. for latent heat flux
REAL, DIMENSION(:), INTENT(OUT)      :: PRI   ! Richardson number
REAL, DIMENSION(:), INTENT(OUT)      :: PRESA ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)      :: PZ0HSEA ! heat roughness length

!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PTA))      :: ZTAU     !momentum flux (W/m2)
REAL, DIMENSION(SIZE(PTA))      :: ZHF      !sensible heat flux (W/m2)
REAL, DIMENSION(SIZE(PTA))      :: ZEF      !latent heat flux (W/m2)
REAL, DIMENSION(SIZE(PTA))      :: ZTAUR    !momentum flux due to rain (W/m2)
REAL, DIMENSION(SIZE(PTA))      :: ZRF      !sensible heat flux due to rain (W/m2)
REAL, DIMENSION(SIZE(PTA))      :: ZEFWEBB  !Webb correction on latent heat flux
!
REAL, DIMENSION(SIZE(PTA))      :: ZVMOD    ! wind intensity
REAL, DIMENSION(SIZE(PTA))      :: ZQASAT   ! specific humidity at saturation  at atm. level (kg/kg)
REAL, DIMENSION(SIZE(PTA))      :: ZPA      ! Pressure at atm. level
REAL, DIMENSION(SIZE(PTA))      :: ZUSTAR2  ! square of friction velocity
REAL, DIMENSION(SIZE(PTA))      :: ZAC      ! Aerodynamical conductance
REAL, DIMENSION(SIZE(PTA))      :: ZDIRCOSZW! orography slope cosine (=1 on water!)
REAL, DIMENSION(SIZE(PTA))      :: ZUSR     !velocity scaling parameter "ustar" (m/s)
                                            !=friction velocity
REAL, DIMENSION(SIZE(PTA))      :: ZTSR     !temperature sacling parameter "tstar" (degC)
REAL, DIMENSION(SIZE(PTA))      :: ZQSR     !humidity scaling parameter "qstar" (kg/kg)
REAL, DIMENSION(SIZE(PTA))      :: ZWG      !gustiness factor (m/s)
!
REAL, DIMENSION(SIZE(PTA))      :: ZLV !  and latent heat constants
REAL, DIMENSION(SIZE(PTA))      :: ZZS !parameters to compute
REAL, DIMENSION(SIZE(PTA))      :: ZDU,ZDT,ZDQ,ZDUWG !differences
REAL, DIMENSION(SIZE(PTA))      :: ZZL,ZZTL,ZZQL          !Obukhovs stability 
                                                               !param. z/l for u,T,q
REAL, DIMENSION(SIZE(PTA))      :: ZPUZ,ZPTZ,ZPQZ              !PHI funct. for u,T,q 
REAL, DIMENSION(SIZE(PTA))      :: ZDELTAU10N,ZDELTAT10N,ZDELTAQ10N !vertical profils (10-m height and neutral stratification
REAL, DIMENSION(SIZE(PTA))      :: ZCHN,ZCEN !neutral coef. for heat and vapor
REAL, DIMENSION(SIZE(PTA))      :: ZZUSR,ZZTSR,ZZQSR
REAL, DIMENSION(SIZE(PTA))      :: ZTVSR,ZBF ! constants to compute gustiness factor
!
REAL    :: ZCPLW   ! specific heat for water at a given temperature 
REAL    :: ZXLR    ! vaporisation  heat  at a given temperature
REAL    :: ZDQSDT,ZDWAT,ZDTMP,ZALFAC,ZTAC ! for precipitation impact
REAL    :: ZWRHOA  !
INTEGER :: ITERMAX       ! maximum number of iterations
REAL    :: ZZERO
REAL    :: ZUSEUIL,ZTSEUIL,ZQSEUIL
REAL    :: ZPINF
REAL    :: ZLMIN,ZLMAX
REAL    :: ZRVSRDM1,ZRDSRV ! thermodynamic constants
REAL    :: ZBETAGUST ! gustiness factor
REAL    :: ZZBL      !atm. boundary layer depth (m)
!
INTEGER, DIMENSION(SIZE(PTA))   :: IJSR         !counter
INTEGER, DIMENSION(SIZE(PTA))   :: IKCV         !counter for convergence cases
INTEGER                         :: J, JLOOP
INTEGER                         :: JCOUNTCVGA,JCOUNTCVGB, JCOUNTCVGC    !loop indice

!
!-------------------------------------------------------------------------------
!
!       1.     Initializations
!              ---------------
!
!       1.1   Constants and parameters
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX',0,ZHOOK_HANDLE)
ITERMAX=6
ZRVSRDM1  = XRV/XRD-1.
ZRDSRV    = XRD/XRV
ZZERO=0.
ZUSEUIL=2.E-4
ZTSEUIL=ZUSEUIL
ZQSEUIL=ZUSEUIL*1E-3
ZPINF=1.E-9
ZBETAGUST=1.2 ! value based on TOGA-COARE experiment
ZLMIN=-200.
ZLMAX=0.25
ZZBL=600. ! Set a default value for boundary layer depth
!
ZWG(:)=0. 
!
ZDIRCOSZW=1.
!
!       1.2   Array initialization by undefined values
!
!
PRI(:) = XUNDEF
PCH(:) = XUNDEF
PCD(:) = XUNDEF
PCDN(:) = XUNDEF
PCE(:) =XUNDEF
!
PSFTH (:)=XUNDEF
PSFTQ (:)=XUNDEF
PUSTAR(:)=XUNDEF
PRESA(:)=XUNDEF
!
ZTAU(:)=XUNDEF
ZHF(:) =XUNDEF
ZEF(:) =XUNDEF
!
IKCV(:)= 0
ZZL(:) = 0.0     
!
ZTAUR(:)=0.
ZRF(:) =0.
ZEFWEBB(:) =0.
!
JCOUNTCVGA=0
JCOUNTCVGB=0
JCOUNTCVGC=0
!
!-------------------------------------------------------------------------------
!       2. INITIAL GUESS FOR THE ITERATIVE METHOD 
!          -------------------------------------
!
!       2.1     Wind and humidity 
!              
!
! Set a minimum value to wind 
!
ZVMOD(:) = WIND_THRESHOLD(PVMOD(:),PUREF(:))
!
! Specific humidity at saturation at the atm. level 
!!!!!!!!!! VD : dans le code de SB c'est PA qui est utilisé et pas PS : j'ai donc corrigé 
!
ZPA(:)=XP00* (PEXNA(:)**(XCPD/XRD))
ZQASAT(:)=QSAT(PTA(:),ZPA(:)) 
!
! Sea surface specific humidity 
!!!!!!!!!VD : attention ici on utilise PS contrairement au code de SB qui utilise PA : a voir avec SB
!
PQSAT(:)=QSAT_SEAWATER(PSST(:),PPS(:))!           
!
ZLV(:)=XLVTT + (XCPV-XCL)*(PSST(:)-XTT)
!
!      2.2       initial guess
!    
ZDU(:)=ZVMOD(:)   !wind speed difference with surface current(=0) (m/s)
IF (LPWG) ZWG=  0.5         !initial guess for gustiness factor
ZDUWG(:)=(ZDU(:)*ZDU(:)+ZWG(:)*ZWG(:))**0.5  !wind speed difference including gustiness ZWG
ZDT(:)=(PTA(:)/PEXNA(:)) - (PSST(:)/PEXNS(:)) !potential temperature difference
ZDQ(:)=  PQA(:)-PQSAT(:)                          !specific humidity difference
!
ZDELTAU10N(:)=ZDUWG(:)
ZDELTAT10N(:)=ZDT(:)
ZDELTAQ10N(:)=ZDQ(:)
ZUSR(:)=0.04*ZDELTAU10N(:)
ZTSR(:)=0.04*ZDELTAT10N(:)
ZQSR(:)=0.04*ZDELTAQ10N(:)
!
!-------------------------------------------------------------------------------
!
!            3.  ITERATIVE LOOP TO COMPUTE USR, TSR, QSR
!                -------------------------------------- 
!
!
IJSR=0
!
DO JLOOP=1,ITERMAX ! begin of iterative loop 
  DO J=1,SIZE(PTA)
!cdir iexpand(PSIFUNCT)
    IJSR(J)=IJSR(J)+1
    ZZUSR(J)=ZUSR(J)
    ZZTSR(J)=ZTSR(J)
    ZZQSR(J)=ZQSR(J)
!              3.2  Obukhovs stability param. z/l following Liu et al (JAS, 1979)   
! for u                              !
    ZZL(J)=PUREF(J)*XG*XKARMAN*(ZTSR(J)*(1.0+ZRVSRDM1*PQA(J))+        &
         &ZRVSRDM1*PTA(J)*ZQSR(J))/(PTA(J)*           &
         &(1.0+ZRVSRDM1*PQA(J))*MAX(ZUSR(J),ZPINF)*MAX(ZUSR(J),ZPINF))   
    IF(ZZL(J)>=0.) THEN 
      ZZL(J)=MIN(ZZL(J),ZLMAX)
    ELSE
      ZZL(J)=MAX(ZZL(J),ZLMIN)
    ENDIF
! for T
    ZZTL(J)=ZZL(J)*PZREF(J)/PUREF(J)   
! for Q
    ZZQL(J)=ZZL(J)*PZREF(J)/PUREF(J)    
!
!              3.3  stability function psi 
!
    ZPUZ(J)=PSIFUNCT(1,ZZL(J))     
    ZPTZ(J)=PSIFUNCT(2,ZZTL(J))    
    ZPQZ(J)=PSIFUNCT(2,ZZQL(J))    
!
!              3.4  Neutral transfer coefficients
!
    PCDN(J)= CDNFCT(ZDELTAU10N(J))
    ZCHN(J)= CHNFCT(ZDELTAU10N(J))  
    ZCEN(J)= CENFCT(ZDELTAU10N(J))  
!     
!              3.5  ZUSR,ZTSR,ZQSR and roughness lenght
!
      ZUSR(J)=PCDN(J)/SQRT(MAX(PCDN(J),ZPINF))*ZDELTAU10N(J)  
      ZTSR(J)=ZCHN(J)/SQRT(MAX(PCDN(J),ZPINF))*ZDELTAT10N(J)  
      ZQSR(J)=ZCEN(J)/SQRT(MAX(PCDN(J),ZPINF))*ZDELTAQ10N(J)  
      PZ0SEA(J)=10./EXP(XKARMAN*ZDELTAU10N(J)/ZUSR(J))
!
!             3.6 Gustiness factor (ZWG)
!
    IF(LPWG) THEN
      ZTVSR(J)=ZTSR(J)*(1.0+ZRVSRDM1*PQA(J))+ZRVSRDM1*PTA(J)&
           &*ZQSR(J)
      ZBF(J)=MAX(ZZERO,-XG/PTA(J)*ZUSR(J)*ZTVSR(J))
      ZWG(J)=ZBETAGUST*(ZBF(J)*ZZBL)**(1./3.)
    ENDIF
!
!             3.7  Compute ZDELTAU10N, ZDELTAT10N and ZDELTAQ10N
!
! Expression from difference between 2 loglayer profils fot u,t,q
! obtained for : (1) z=10m and neutral atm. (->psi=0)
!                (2) z=ZU and any state of atm.
    ZDUWG(J)=(ZDU(J)**2+ZWG(J)**2)**0.5  !include gustiness in wind speed
!     
    ZDELTAU10N(J)=ZDUWG(J)-ZUSR(J)*(LOG(PUREF(J)/10.0)-ZPUZ(J))&
         &/XKARMAN  !Eq.1.67 p36 in Bru02
    ZDELTAT10N(J)=ZDT(J)-ZTSR(J)*(LOG(PZREF(J)/10.0)-ZPTZ(J))&
         &/XKARMAN  !Eq.1.68 p36 in Bru02
    ZDELTAQ10N(J)=ZDQ(J)-ZQSR(J)*(LOG(PZREF(J)/10.0)-ZPQZ(J))&
         &/XKARMAN  !Eq.1.69 p36 in Bru02
!
!             3.8 test for the convergence 
!
!
  END DO
ENDDO

!
!-------------------------------------------------------------------------------
!
!            4.  COMPUTE transfer coefficients PCD, PCH, ZCE and SURFACE FLUXES
!                -------------------------------------------------------------- 
!
!
DO J=1, SIZE(PTA) 
                                !
!            4. 1 transfert coefficients PCD, PCH and ZCE
                                !
    ZZS(J)= SQRT(ZVMOD(J)*ZVMOD(J)+ZWG(J)*ZWG(J))   !velocity incl. gustiness param.
    PCD(J)=(ZUSR(J)/ZZS(J))**2
! VD : A REMPLACER PAR FONCTION SIGN ET ABS
    IF(ZDT(J)>0.0) THEN
      PCH(J)=ZUSR(J)*ZTSR(J)/(ZZS(J)*MAX(ZDT(J),ZPINF))    
    ELSEIF(ZDT(J)<0.0) THEN
      PCH(J)=ZUSR(J)*ZTSR(J)/(ZZS(J)*MIN(ZDT(J),-ZPINF))  
    ELSE
      PCH(J)=0.0
    ENDIF
    IF(ZDQ(J)>0.0) THEN
      PCE(J)=ZUSR(J)*ZQSR(J)/(ZZS(J)*MAX(ZDQ(J),ZPINF)) 
    ELSEIF(ZDQ(J)<0.0) THEN
      PCE(J)=ZUSR(J)*ZQSR(J)/(ZZS(J)*MIN(ZDQ(J),-ZPINF)) 
    ELSE
      PCE(J)=0.0
    ENDIF
!
!            4. 2 surface fluxes 
!
    ZTAU(J)= -PRHOA(J)*PCD(J)*ZZS(J)*ZVMOD(J)
    ZHF(J)= PRHOA(J)*XCPD*PCH(J)*ZZS(J)*(PSST(J)-PTA(J)*PEXNS(J)&
         &/PEXNA(J))/PEXNS(J)
    ZEF(J)= PRHOA(J)*ZLV(J)*PCE(J)*ZZS(J)*(PQSAT(J)-PQA(J))
!    
!           4.3 Contributions to surface  fluxes due to rainfall
!
! SB: a priori, le facteur ZRDSRV=XRD/XRV est introduit pour
!     adapter la formule de Clausius-Clapeyron (pour l'air
!     sec) au cas humide.
    IF (LPRECIP) THEN
!
! Momentum flux due to rainfall  
!
      ZTAUR(J)=-0.85*(PRAIN(J) *ZVMOD(J)) !pp3752 in FBR96
! 
! heat surface  fluxes 
      ZTAC=PTA(J)-XTT
      ZCPLW=4224.8482 + ZTAC*(-4.707+ ZTAC * (0.08499 + ZTAC &
           & *(1.2826e-3 + ZTAC *(4.7884e-5-2.0027e-6* ZTAC)))) ! specific heat 
      ZXLR =XLVTT + (XCPV-XCL)* ZTAC  !latent heat of rain vaporization
      ZDQSDT=ZQASAT(J)*ZXLR/(XRD*PTA(J)**2)   !Clausius-Clapeyron relation
      ZDWAT=2.11e-5 * (XP00/ZPA(J)) * (PTA(J)/XTT)**1.94 !water vapour diffusivity from eq (13.3) 
! of Pruppacher and Klett (1978)
      ZDTMP=(1.0+3.309e-3* ZTAC -1.44e-6* ZTAC * &
           &  ZTAC ) * 0.02411/(PRHOA(J)*XCPD)  !heat diffusivity
      ZALFAC=1.0/(1.0+ZRDSRV*ZDQSDT*(ZXLR &  !Eq.11 in GoF95       
           &*ZDWAT)/(ZDTMP*XCPD))            !ZALFAC=wet-bulb factor (sans dim)
      
      ZRF(J)=PRAIN(J) * ZCPLW * ZALFAC *((PSST(J)-PTA(J))&
           &+(PQSAT(J)-PQA(J))*ZXLR/XCPD)        !Eq.12 in GoF95
    ENDIF
!
!             4.4   Webb correction to latent heat flux
! 
    IF (LPWEBB) THEN
      ZWRHOA=(1./ZRDSRV) * (ZEF(J)/ZLV(J)) + &     ! Eq.21*rhoa in FBR96
           & (1.0+ (1./ZRDSRV) * PQA(J))*(ZHF(J)/XCPD)/PTA(J)                             
      ZEFWEBB(J)=ZLV(J)*ZWRHOA*PQA(J)/(1.-PQA(J))  ! Eq.22 in FBR96Z
    END IF
  
END DO
!
!---------------------------------------------------------------------------
!
!       5.  FINAL STEP : TOTAL SURFACE FLUXES AND DERIVED DIAGNOSTICS 
!           ---------------------------------------------------------
!
!       5.1    Richardson number
!             
!
CALL SURFACE_RI(PSST,PQSAT,PEXNS,PEXNA,PTA,ZQASAT,  &
                PZREF, PUREF, ZDIRCOSZW,ZVMOD,PRI)
!
!       5.2   friction velocity which contains correction du to rain
!            
!
ZUSTAR2(:)=-(ZTAU(:)+ZTAUR(:))/PRHOA(:)
PUSTAR(:) = SQRT(ZUSTAR2(:))
!
!       5.3     Aerodynamical conductance and resistance
!             
!
ZAC(:)=PCH(:)*ZVMOD(:)
PRESA(:) = 1. / ZAC(:)
!
!       5.4.   Total surface fluxes
!           
PSFTH (:) =  ZHF(:)+ZRF(:)
PSFTQ (:) = (ZEF(:)+ZEFWEBB(:))/ZLV(:)
!
!       5.5.   Z0H over water
!           
PZ0HSEA(:) = PZ0SEA(:)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX',1,ZHOOK_HANDLE)
CONTAINS 
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!!              #########################################
             FUNCTION CDNFCT(PWIND) RESULT(PCALCDN)
!              #########################################
!
!
!!****  *CBDFCTX*
!!
!!    PURPOSE
!!    -------
!      Compute the Neutral momentum drag coefficient based on a multi-campaign calibration
!      e.g. based on ALBATROS dataset (POMME,FETCH,CATCH,SEMAPHORE,EQUALANT)
!      see  MERSEA report
!   
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!    
!!    REFERENCE
!!    ---------
!!   
!!    
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* (adapted from S. Belamari's code)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     15/03/2005
!!      Modified        01/2006  C. Lebeaupin (adapted from  A. Pirani's code)
!!
!-------------------------------------------------------------------------------
!
!
!*       0.     DECLARATIONS
!               ------------
!
!*       0.1 declaration of arguments and results
!
REAL ::  PWIND ! wind intensity
REAL ::  PCALCDN ! neutral momentum drag coefficient
!
!*       0.2 local variables
!
REAL ::  ZA0,ZA1,ZA2,ZA3,ZA4! coefficients of the polynomial function
!-------------------------------------------------------------------------------
!
!
!*       1.     COMPUTE CDN in FUNCTION of WIND INTENSITY
!               -----------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CDNFCT',0,ZHOOK_HANDLE)
IF (PWIND<=16.8) THEN
  ZA0=1.3013E-3
  ZA1=-1.2719E-4
  ZA2=1.3067E-5
  ZA3=-2.2261E-7
  ZA4=0.
ELSEIF (PWIND<=50.) THEN
  ZA0=1.3633E-3
  ZA1=-1.3056E-4
  ZA2=1.6212E-5
  ZA3=-4.8208E-7
  ZA4=4.2684E-9
ELSE
  ZA0=1.7828E-3
  ZA1=0.
  ZA2=0.
  ZA3=0.
  ZA4=0.
ENDIF

PCALCDN=ZA0 + ZA1*PWIND + ZA2*PWIND**2 + ZA3*PWIND**3 &
     &+ ZA4*PWIND**4
!
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CDNFCT',1,ZHOOK_HANDLE)
END FUNCTION CDNFCT
!-------------------------------------------------------------------------------
!!              #########################################
             FUNCTION CHNFCT(PWIND) RESULT(PCALCHN)
!              #########################################
!
!
!!****  *CHNFCT
!!
!!    PURPOSE
!!    -------
!      Compute the Neutral heat drag coefficient based on a multi-campaign calibration
!      e.g. based on ALBATROS dataset (POMME,FETCH,CATCH,SEMAPHORE,EQUALANT)
!      see  MERSEA report
!   
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!    
!!    REFERENCE
!!    ---------
!!   
!!    
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* (adapted from S. Belamari's code)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     15/03/2005
!!      Modified        01/2006  C. Lebeaupin (adapted from  A. Pirani's code)
!!
!-------------------------------------------------------------------------------
!
!
!*       0.     DECLARATIONS
!               ------------
!
!*       0.1 declaration of arguments and results
!
REAL ::  PWIND ! wind intensity
REAL ::  PCALCHN ! neutral heat drag coefficient
!
!*       0.2 local variables
!
REAL ::  ZB0,ZB1,ZB2,ZB3,ZB4,ZB5 ! coefficients of the polynomial function
!-------------------------------------------------------------------------------
!
!
!*       1.     COMPUTE CHN in FUNCTION of WIND INTENSITY
!               -----------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CHNFCT',0,ZHOOK_HANDLE)
IF (PWIND<=33.) THEN
  ZB0=1.2536E-3
  ZB1=-1.2455E-4
  ZB2=1.6038E-5
  ZB3=-4.3701E-7
  ZB4=3.4517E-9
  ZB5=3.5763E-12
ELSE
  ZB0=3.1374E-3
  ZB1=0.
  ZB2=0.
  ZB3=0.
  ZB4=0.
  ZB5=0.
ENDIF
!
PCALCHN=ZB0 + ZB1*PWIND + ZB2*PWIND**2 + ZB3*PWIND**3&
     & + ZB4*PWIND**4 + ZB5*PWIND**5
!
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CHNFCT',1,ZHOOK_HANDLE)
END FUNCTION CHNFCT
!-------------------------------------------------------------------------------
!!              #########################################
             FUNCTION CENFCT(PWIND) RESULT(PCALCEN)
!              #########################################
!
!
!!****  *CENFCT*
!!
!!    PURPOSE
!!    -------
!      Compute the Neutral humidity  drag coefficient based on a multi-campaign calibration
!      e.g. based on ALBATROS dataset (POMME,FETCH,CATCH,SEMAPHORE,EQUALANT)
!      see  MERSEA report
!   
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!    
!!    REFERENCE
!!    ---------
!!   
!!    
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* (adapted from S. Belamari's code)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     15/03/2005
!!      Modified        01/2006  C. Lebeaupin (adapted from  A. Pirani's code)
!!
!-------------------------------------------------------------------------------
!
!
!*       0.     DECLARATIONS
!               ------------
!
!*       0.1 declaration of arguments and results
!
REAL ::  PWIND ! wind intensity
REAL ::  PCALCEN ! neutral humidity drag coefficient
!
!*       0.2 local variables
!
REAL ::  ZC0,ZC1,ZC2,ZC3,ZC4 ! coefficients of the polynomial function
!-------------------------------------------------------------------------------
!
!
!*       1.     COMPUTE CEN in FUNCTION of WIND INTENSITY
!               -----------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CENFCT',0,ZHOOK_HANDLE)
IF (PWIND<=29.) THEN
  ZC0=1.2687E-3
  ZC1=-1.1384E-4
  ZC2=1.1467E-5
  ZC3=-3.9144E-7
  ZC4=5.0864E-9
ELSEIF (PWIND<=33.) THEN
  ZC0=-1.3526E-3
  ZC1=1.8229E-4
  ZC2=-2.6995E-6
  ZC3=0.
  ZC4=0.
ELSE
  ZC0=1.7232E-3
  ZC1=0.
  ZC2=0.
  ZC3=0.
  ZC4=0.
ENDIF
!
PCALCEN=ZC0 + ZC1*PWIND + ZC2*PWIND**2 + ZC3*PWIND**3&
    & + ZC4*PWIND**4
!
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:CENFCT',1,ZHOOK_HANDLE)
END FUNCTION CENFCT

!############################################################################
FUNCTION PSIFUNCT(KID,PZL) RESULT(PSIFCT)
!#######################################################################################
!
!****  *PSIFUNCT*
!
!       PURPOSE
!       -------
!       To evaluate the stability function psi for wind speed (if KID=1) or
!       for temperature or humidity profiles (if KID.ne.1) from stability parameter
!       z/L.
!
!       EXTERNAL
!       --------
!
!       IMPLICIT ARGUMENTS
!       ------------------
!
!       REFERENCE
!       ---------
!       Lik79 : Liu, W. T., K. B. Katsaros, and J. A. Businger, 1979:
!       Bulk parameterization of air-sea exchanges of heat and water vapor including
!       the molecular constraints at the interface. J. Atm. Sci., 36, 1722--1735.
!       DyH70 : Dyer, A. J., and B. B. Hicks, 1970: Flux-gradient relationship
!       in the constant flux layer. Quart. J. Roy. Meteor. Soc., 96, 715--721.
!
!       AUTHOR
!       ------
!
!       MODIFICATIONS
!       -------------
!-------------------------------------------------------------------------------IMPLICIT NONE
!
!        0.  Declaration
!
!        0.1 declaration of arguments
!
INTEGER             :: KID
REAL                :: PZL  !Obukhovs stability parameter
REAL                :: PSIFCT !function psi value
!        0.2 declaration of local variables
REAL :: ZCHIC,ZCHIK,ZPSIC,ZPSIK,ZF
REAL, PARAMETER :: XBTA=16.,XGMA=7.
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:PSIFUNCT',0,ZHOOK_HANDLE)
IF(PZL==0.) THEN
  PSIFCT=0.0
ELSEIF(PZL>0.) THEN
  PSIFCT=-XGMA*PZL
ELSE
  ZF=   1.0/(1.0+PZL*PZL)
  ZCHIK=(1.0-XBTA*PZL)**0.25
  IF(KID.eq.1) THEN
    ZPSIK=2.0*LOG((1.0+ZCHIK)/2.0)+LOG((1.0+ZCHIK*ZCHIK)/2.0)&
             -2.0*atan(ZCHIK)+2.0*atan(1.0)
  ELSE
    ZPSIK=2.0*LOG((1.0+ZCHIK*ZCHIK)/2.0)
  ENDIF
  ZCHIC=(1.0-12.87*PZL)**0.333
  ZPSIC=1.5*LOG((ZCHIC*ZCHIC+ZCHIC+1.0)/3.0)&
            -(3.0**0.5)*atan((2.0*ZCHIC+1.0)/   &
            (3.0**0.5))+4.0*atan(1.0)/(3.0**0.5)
  PSIFCT=ZF*ZPSIK+(1.0-ZF)*ZPSIC
ENDIF

IF (LHOOK) CALL DR_HOOK('UNITFP_FLUX:PSIFUNCT',1,ZHOOK_HANDLE)
END FUNCTION PSIFUNCT

END SUBROUTINE UNITFP_FLUX
