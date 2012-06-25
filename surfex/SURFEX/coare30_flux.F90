MODULE MODI_COARE30_FLUX
  INTERFACE 
    SUBROUTINE COARE30_FLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
           PVMOD,PZREF,PUREF,PPS,PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,PCE,PRI,&
           PRESA,PRAIN,PZ0HSEA) 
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
REAL, DIMENSION(:), INTENT(OUT)      :: PCE  !transfer coef. for latent heat flux
REAL, DIMENSION(:), INTENT(OUT)      :: PRI   ! Richardson number
REAL, DIMENSION(:), INTENT(OUT)      :: PRESA ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)      :: PZ0HSEA ! heat roughness length
!
!

    END SUBROUTINE COARE30_FLUX
  END INTERFACE 
END MODULE MODI_COARE30_FLUX
!############################################################################
    SUBROUTINE COARE30_FLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
           PVMOD,PZREF,PUREF,PPS,PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,PCE,PRI,&
           PRESA,PRAIN,PZ0HSEA) 
!     #######################################################################
!
!
!!****  *COARE25_FLUX*  
!!
!!    PURPOSE
!!    -------
!      Calculate the surface fluxes of heat, moisture, and momentum over
!      sea surface with bulk algorithm COARE3.0. 
!     
!!**  METHOD
!!    ------
!      transfer coefficients were obtained using a dataset which combined COARE
!      data with those from three other ETL field experiments, and reanalysis of
!      the HEXMAX data (DeCosmos et al. 1996). 
!      ITERMAX=3 
!      Take account of the surface gravity waves on the velocity roughness and 
!      hence the momentum transfer coefficient
!        NGRVWAVES=0 no gravity waves action (Charnock) !default value
!        NGRVWAVES=1 wave age parameterization of Oost et al. 2002
!        NGRVWAVES=2 model of Taylor and Yelland 2001
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    REFERENCE
!!    ---------
!!      Fairall et al (2003), J. of Climate, vol. 16, 571-591
!!      Fairall et al (1996), JGR, 3747-3764
!!      Gosnell et al (1995), JGR, 437-442
!!      Fairall et al (1996), JGR, 1295-1308
!!      
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Météo-France* (adapted from C. Fairall's code)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     1/06/2006
!!      B. Decharme    06/2009 limitation of Ri
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XKARMAN, XG, XSTEFAN, XRD, XRV, XPI, &
                             XLVTT, XCL, XCPD, XCPV, XRHOLW, XTT,XP00 
USE MODD_SEAFLUX_n
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_WATER_PAR
USE MODD_SURF_ATM, ONLY : XRIMAX
!
USE MODI_SURFACE_RI
USE MODI_WIND_THRESHOLD
USE MODE_COARE30_PSI
!
USE MODE_THERMOS
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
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
REAL, DIMENSION(:), INTENT(OUT)      :: PCE  !transfer coef. for latent heat flux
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
!
REAL, DIMENSION(SIZE(PTA))      :: ZVMOD    ! wind intensity
REAL, DIMENSION(SIZE(PTA))      :: ZQASAT   ! specific humidity at saturation  at atm. level (kg/kg)
REAL, DIMENSION(SIZE(PTA))      :: ZPA      ! Pressure at atm. level
REAL, DIMENSION(SIZE(PTA))      :: ZUSTAR2  ! square of friction velocity
REAL, DIMENSION(SIZE(PTA))      :: ZAC      ! Aerodynamical conductance
REAL, DIMENSION(SIZE(PTA))      :: ZDIRCOSZW! orography slope cosine (=1 on water!)
REAL, DIMENSION(SIZE(PTA))      :: ZUSR     !velocity scaling parameter "ustar" (m/s) = friction velocity
REAL, DIMENSION(SIZE(PTA))      :: ZTSR     !temperature sacling parameter "tstar" (degC)
REAL, DIMENSION(SIZE(PTA))      :: ZQSR     !humidity scaling parameter "qstar" (kg/kg)
REAL, DIMENSION(SIZE(PTA))      :: ZWG      !gustiness factor (m/s)
!
REAL, DIMENSION(SIZE(PTA))      :: ZLV      !latent heat constant
REAL, DIMENSION(SIZE(PTA))      :: ZDU,ZDT,ZDQ,ZDUWG !differences
REAL, DIMENSION(SIZE(PTA))      :: ZZL,ZZTL!,ZZQL    !Obukhovs stability 
                                                     !param. z/l for u,T,q
REAL, DIMENSION(SIZE(PTA))      :: ZPUZ,ZPTZ,ZPQZ    !PHI funct. for u,T,q 
REAL, DIMENSION(SIZE(PTA))      :: ZCHN,ZCEN         !neutral coef. for heat and vapor
REAL, DIMENSION(SIZE(PTA))      ::ZBF                !constants to compute gustiness factor
!
REAL    :: ZCPLW   ! specific heat for water at a given temperature 
REAL    :: ZXLR    ! vaporisation  heat  at a given temperature
REAL    :: ZDQSDT,ZDWAT,ZDTMP,ZALFAC,ZTAC ! for precipitation impact

INTEGER :: ITERMAX             ! maximum number of iterations
REAL    :: ZRVSRDM1,ZRDSRV,ZR2 ! thermodynamic constants
REAL    :: ZBETAGUST !gustiness factor
REAL    :: ZZBL      !atm. boundary layer depth (m)
REAL    :: ZVISW     !m2/s kinematic viscosity of water
REAL    :: ZS        !height of rougness length ref
REAL    :: ZETU,ZL10
REAL, DIMENSION(SIZE(PTA))      :: ZWBAR   !diag for webb correction but not used here after
REAL, DIMENSION(SIZE(PTA))      :: ZO      !rougness length ref 
REAL, DIMENSION(SIZE(PTA))      :: ZOT,ZOQ !rougness length ref
REAL, DIMENSION(SIZE(PTA))      :: ZRR
REAL, DIMENSION(SIZE(PTA))      :: ZCHARN  !Charnock number depends on wind module
REAL, DIMENSION(SIZE(PTA))      :: ZVISA   !kinematic viscosity of dry air
REAL, DIMENSION(SIZE(PTA))      :: ZCD10,ZCH10,ZCT10 !transfer coef. at 10m
REAL, DIMENSION(SIZE(PTA))      :: ZO10,ZOT10        !roughness length at 10m
REAL, DIMENSION(SIZE(PTA))      :: ZCD,ZCC,ZCT
REAL, DIMENSION(SIZE(PTA))      :: ZU10,ZT10         !vertical profils (10-m height) 
REAL, DIMENSION(SIZE(PTA))      :: ZRIBU,ZRIBCU
REAL, DIMENSION(SIZE(PTA))      :: ZTWAVE,ZHWAVE,ZCWAVE,ZLWAVE !to compute gravity waves' impact
!
INTEGER                         :: J, JLOOP    !loop indice
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!-------------------------------------------------------------------------------
!
!       1.     Initializations
!              ---------------
!
!       1.1   Constants and parameters
!
IF (LHOOK) CALL DR_HOOK('MODI_COARE30_FLUX:COARE30_FLUX',0,ZHOOK_HANDLE)
ZDIRCOSZW=1.
!
ZRVSRDM1  = XRV/XRD-1. ! 0.607766
ZRDSRV    = XRD/XRV    ! 0.62198
ZR2    = 1.-ZRDSRV     ! pas utilisé dans cette routine
ZBETAGUST=1.2          ! value based on TOGA-COARE experiment
ZZBL=600.              ! Set a default value for boundary layer depth
ZS=10.                 ! Standard heigth =10m
!
ZHWAVE(:)=0.018*PVMOD(:)*PVMOD(:)*(1.+0.015*PVMOD(:))
ZTWAVE(:)=0.729*PVMOD(:)
ZCWAVE(:)=XG*ZTWAVE(:)/(2.*XPI)
ZLWAVE(:)=ZTWAVE(:)*ZCWAVE(:)
!
!       1.2   Array initialization by undefined values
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
ZTAUR(:)=0.
ZRF(:) =0.
ZWBAR(:) =0.
!
ZZL(:) = 0.0     
!
!-------------------------------------------------------------------------------
!       2. INITIAL GUESS FOR THE ITERATIVE METHOD 
!          -------------------------------------
!
!       2.1     Wind and humidity 
!              
! Set a minimum value to wind 
!
ZVMOD(:) = WIND_THRESHOLD(PVMOD(:),PUREF(:))
!
! Specific humidity at saturation at the atm. level 
!
ZPA(:)=XP00* (PEXNA(:)**(XCPD/XRD))
ZQASAT(:)=QSAT(PTA(:),ZPA(:)) 
!
! Sea surface specific humidity 
!
PQSAT(:)=QSAT_SEAWATER(PSST(:),PPS(:))!           
!
ZLV(:)=XLVTT + (XCPV-XCL)*(PSST(:)-XTT)
!
!      2.2       initial guess
!    
ZDU(:)=ZVMOD(:)   !wind speed difference with surface current(=0) (m/s)
ZWG=0.
IF (LPWG) ZWG=  0.5                           !initial guess for gustiness factor
ZDUWG(:)=(ZDU(:)*ZDU(:)+ZWG(:)*ZWG(:))**0.5   !wind speed difference including gustiness ZWG
ZDT(:)=-(PTA(:)/PEXNA(:)) + (PSST(:)/PEXNS(:))!potential temperature difference
ZDQ(:)=PQSAT(:)-PQA(:)                       !specific humidity difference
!
!      2.3   initialization of neutral coefficients
!
ZO(:)=0.0001
ZVISW=1.E-6
ZVISA(:)=1.326E-5*(1.+6.542E-3*(PTA(:)-XTT)+&
      8.301E-6*(PTA(:)-XTT)**2.-4.84E-9*(PTA(:)-XTT)**3.) !Andrea (1989) CRREL Rep. 89-11 
ZU10(:)=ZDUWG(:)*LOG(ZS/ZO(:))/LOG(PUREF(:)/ZO(:))
ZUSR(:)=0.035*ZU10(:)
ZO10(:)=0.011*ZUSR(:)*ZUSR(:)/XG+0.11*ZVISA(:)/ZUSR(:)
ZCD10(:)=(XKARMAN/LOG(ZS/ZO10(:)))**2
ZCH10(:)=0.00115
ZCT10(:)=ZCH10(:)/SQRT(ZCD10(:))
ZOT10(:)=ZS/EXP(XKARMAN/ZCT10(:))
ZCD(:)=(XKARMAN/LOG(PUREF(:)/ZO10(:)))**2  !drag coefficient
!
!-------------------------------------------------------------------------------
!             Grachev and Fairall (JAM, 1997)
ZCT(:)=XKARMAN/LOG(PZREF(:)/ZOT10(:))      !temperature transfer coefficient
ZCC(:)=XKARMAN*ZCT(:)/ZCD(:)               !z/L vs Rib linear coef.
ZRIBCU(:)=-PUREF(:)/(ZZBL*0.004*ZBETAGUST**3) !saturation or plateau Rib
!ZRIBU(:) =-XG*PUREF(:)*(ZDT+ZRVSRDM1*(PTA(:)-XTT)*ZDQ)/&
!     &((PTA(:)-XTT)*ZDUWG(:)**2)
ZRIBU(:) =-XG*PUREF(:)*(ZDT+ZRVSRDM1*PTA(:)*ZDQ(:))/&
      (PTA(:)*ZDUWG(:)**2) 
!
!
DO J=1,SIZE(PTA)
  IF (ZRIBU(J)<0.) THEN
    ZETU=ZCC(J)*ZRIBU(J)/(1.+ZRIBU(J)/ZRIBCU(J))    !Unstable G and F
  ELSE
    ZETU=ZCC(J)*ZRIBU(J)/(1.+27./9.*ZRIBU(J)/ZCC(J))!Stable 
  ENDIF
  ZL10=PUREF(J)/ZETU !MO length
  IF (ZETU>50.) THEN
    ITERMAX=1
  ELSE
    ITERMAX=3 !number of iterations
  ENDIF
!  First guess M-O stability dependent scaling params. (u*,T*,q*) to estimate ZO and z/L (ZZL)
  ZUSR(J)=ZDUWG(J)*XKARMAN/(LOG(PUREF(J)/ZO10(J))-PSIFCTU(PUREF(J)/ZL10))
  ZTSR(J)=-ZDT(J)*XKARMAN/(LOG(PZREF(J)/ZOT10(J))-PSIFCTT(PZREF(J)/ZL10))
  ZQSR(J)=-ZDQ(J)*XKARMAN/(LOG(PZREF(J)/ZOT10(J))-PSIFCTT(PZREF(J)/ZL10))
!
!
  ZCHARN(J)=0.011  !then modify Charnork for high wind speeds Chris Fairall's data
  IF (ZDUWG(J)>10.) ZCHARN(J)=0.011+(0.018-0.011)*(ZDUWG(J)-10.)/(18-10)
  IF (ZDUWG(J)>18.) ZCHARN(J)=0.018
!
!                3.  ITERATIVE LOOP TO COMPUTE USR, TSR, QSR 
!                -------------------------------------------
  DO JLOOP=1,ITERMAX ! begin of iterative loop
    IF (NGRVWAVES==0) THEN
      ZO(J)=ZCHARN(J)*ZUSR(J)*ZUSR(J)/XG+0.11*ZVISA(J)/ZUSR(J) !Smith 1988
    ELSE IF (NGRVWAVES==1) THEN
      ZO(J)=(50./(2.*XPI))*ZLWAVE(J)*(ZUSR(J)/ZCWAVE(J))**4.5&
            +0.11*ZVISA(J)/ZUSR(J)                       !Oost et al. 2002 
    ELSE IF (NGRVWAVES==2) THEN
      ZO(J)=1200.*ZHWAVE(J)*(ZHWAVE(J)/ZLWAVE(J))**4.5&
            +0.11*ZVISA(J)/ZUSR(J)                       !Taulor and Yelland 2001 
    ENDIF
    ZRR(J)=ZO(J)*ZUSR(J)/ZVISA(J)
    ZOQ(J)=MIN(1.15E-4 , 5.5E-5/ZRR(J)**0.6)
    ZOT(J)=ZOQ(J)
!
    ZZL(J)=XKARMAN*XG*PUREF(J)*(ZTSR(J)*(1.+ZRVSRDM1*PQA(J))+ZRVSRDM1*&
          PTA(J)*ZQSR(J))/(PTA(J)*ZUSR(J)*ZUSR(J)*(1.+ZRVSRDM1*PQA(J))) 
    ZZTL(J)=ZZL(J)*PZREF(J)/PUREF(J)  ! for T 
!    ZZQL(J)=ZZL(J)*PZREF(J)/PUREF(J)  ! for Q
!
    ZPUZ(J)=PSIFCTU(ZZL(J))     
    ZPTZ(J)=PSIFCTT(ZZTL(J))
!    ZPQZ(J)=PSIFCTT(ZZQL(J))
    ZPQZ(J)=ZPTZ(J)
!
!             3.1 scale parameters
!
    ZUSR(J)= ZDUWG(J)*XKARMAN/(LOG(PUREF(J)/ZO(J))-ZPUZ(J))
    ZTSR(J)=-ZDT(J)  *XKARMAN/(LOG(PZREF(J)/ZOT(J))-ZPTZ(J))
    ZQSR(J)=-ZDQ(J)  *XKARMAN/(LOG(PZREF(J)/ZOQ(J))-ZPQZ(J))
!
!             3.2 Gustiness factor (ZWG)
!
    IF(LPWG) THEN
      ZBF(J)=-XG/PTA(J)*ZUSR(J)*(ZTSR(J)+ZRVSRDM1*PTA(J)*ZQSR(J))
      IF (ZBF(J)>0.) THEN
        ZWG(J)=ZBETAGUST*(ZBF(J)*ZZBL)**(1./3.)
      ELSE
        ZWG(J)=0.2
      ENDIF
    ENDIF  
    ZDUWG(J)=SQRT(ZVMOD(J)**2. + ZWG(J)**2.)
  ENDDO
!-------------------------------------------------------------------------------
!
!            4.  COMPUTE transfer coefficients PCD, PCH, ZCE and SURFACE FLUXES
!                --------------------------------------------------------------
!
!            4. 0  roughness length over the ocean PZOSEA
!
  IF(ZUSR(J)/=0.0) PZ0SEA(J)=10./EXP(XKARMAN*ZU10(J)/ZUSR(J))
!
!            4. 1 transfert coefficients PCD, PCH and PCE 
!                 and neutral PCDN, ZCHN, ZCEN 
!
  PCD(J)=(ZUSR(J)/ZDUWG(J))**2.
  PCH(J)=ZUSR(J)*ZTSR(J)/(ZDUWG(J)*(PTA(J)*PEXNS(J)/PEXNA(J)-PSST(J)))
  PCE(J)=ZUSR(J)*ZQSR(J)/(ZDUWG(J)*(PQA(J)-PQSAT(J)))
!
  PCDN(J)=(XKARMAN/LOG(ZS/ZO(J)))**2.
  ZCHN(J)=(XKARMAN/LOG(ZS/ZO(J)))*(XKARMAN/LOG(ZS/ZOT(J)))
  ZCEN(J)=(XKARMAN/LOG(ZS/ZO(J)))*(XKARMAN/LOG(ZS/ZOQ(J)))
!
!
!            4. 2 surface fluxes 
!
  IF (ABS(PCDN(J))<=1.E-2) THEN   !!!! secure COARE3.0 CODE 
    ZTSR(J)=-ZTSR(J)
    ZQSR(J)=-ZQSR(J)
    ZTAU(J)= -PRHOA(J)*ZUSR(J)*ZUSR(J)*ZVMOD(J)/ZDUWG(J)
    ZHF(J) =  PRHOA(J)*XCPD*ZUSR(J)*ZTSR(J)
    ZEF(J) =  PRHOA(J)*ZLV(J)*ZUSR(J)*ZQSR(J)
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
             *(1.2826e-3 + ZTAC *(4.7884e-5-2.0027e-6* ZTAC)))) ! specific heat  
      ZXLR =XLVTT + (XCPV-XCL)* ZTAC                            !latent heat of rain vaporization
      ZDQSDT=ZQASAT(J)*ZXLR/(XRD*PTA(J)**2)                     !Clausius-Clapeyron relation
      ZDWAT=2.11e-5 * (XP00/ZPA(J)) * (PTA(J)/XTT)**1.94        !water vapour diffusivity from eq (13.3)of Pruppacher and Klett (1978)
      ZDTMP=(1.0+3.309e-3* ZTAC -1.44e-6* ZTAC * &
              ZTAC ) * 0.02411/(PRHOA(J)*XCPD)             !heat diffusivity 
      ZALFAC=1.0/(1.0+ZRDSRV*ZDQSDT*(ZXLR                 &!Eq.11 in GoF95       
            *ZDWAT)/(ZDTMP*XCPD))                          !ZALFAC=wet-bulb factor (sans dim)     
      ZRF(J)= PRAIN(J) * ZCPLW * ZALFAC *((PSST(J)-PTA(J))&
            +(PQSAT(J)-PQA(J))*ZXLR/XCPD)                    !Eq.12 in GoF95 !SIGNE? 
    ENDIF
!
!             4.4   Webb correction to latent heat flux
! 
    ZWBAR(J)=-(1./ZRDSRV)*ZUSR(J)*ZQSR(J)/(1.0+(1./ZRDSRV)*PQA(J))&
            -ZUSR(J)*ZTSR(J)/PTA(J)                        ! Eq.21*rhoa in FBR96   
!
!             4.5   friction velocity which contains correction du to rain            
!
    ZUSTAR2(J)=-(ZTAU(J)+ZTAUR(J))/PRHOA(J)
    PUSTAR(J) = SQRT(ZUSTAR2(J))
!
!             4.6   Total surface fluxes
!           
    PSFTH (J) =  ZHF(J)+ZRF(J)
    PSFTQ (J) =  ZEF(J)/ZLV(J)
!
! 
  ENDIF
ENDDO                      
!-------------------------------------------------------------------------------
!
!       5.  FINAL STEP : TOTAL SURFACE FLUXES AND DERIVED DIAGNOSTICS 
!           -----------
!       5.1    Richardson number
!             
!
CALL SURFACE_RI(PSST,PQSAT,PEXNS,PEXNA,PTA,ZQASAT,  &
                 PZREF, PUREF, ZDIRCOSZW,ZVMOD,PRI) 
!
PRI(:) = MIN(PRI(:),XRIMAX)
!
!       5.2     Aerodynamical conductance and resistance
!             
ZAC(:)=PCH(:)*ZVMOD(:)
PRESA(:) = 1. / ZAC(:)
!
PZ0HSEA(:) = PZ0SEA(:)
IF (LHOOK) CALL DR_HOOK('MODI_COARE30_FLUX:COARE30_FLUX',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE COARE30_FLUX
