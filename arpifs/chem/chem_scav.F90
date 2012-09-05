SUBROUTINE CHEM_SCAV &
 & ( KIDIA , KFDIA  , KLON , KLEV , KCHEM , KCHEM_SCAV, KSTEP, PTSPHY, &
 &   PRSF1, PDP , PTP, PFLXR, PFLXS, PCLCOV, PCLWAT, PCLICE, PCEN, PTENC0, &
 &   PTENC1, PWLOSS, PPRCOV  )

!*** * CHEM_SCAV* - IN-CLOUD AND BELOW CLOUD SCAVENGING OF TRACERS
!      CALLED SEPARATELY FOR CONVECTIVE AND LARGE-SCALE PRECIP. 
! INPUTS:
! -------
! KSTEP :  Time step number
! KIDIA :  Start of Array
! KFDIA :  End  of Array
! KLON  :  Length of Arrays
! KLEV  :  Number of Levels
! KCHEM :  Number of chemistry tracers 
! KCHEM :  Number of chemistry tracers with wet depostion


! PTSPHY:  Time step lengthin seconds
! PDP(KLON,KLEV)              :  PRESSURE DELTA in PRESSURE UNITES      (Pa)
! PRSF1(KLON,KLEV)            :  Mid-level pressure           (Pa)
! PTP(KLON,KLEV)              :  Temperature in            (Pa)
! PCLWAT  (KLON,KLEV)         :  Cloud water content    (kg/kg) 
! PCLICE  (KLON,KLEV)         :  Cloud ice water content    (kg/kg) 
! PFLXR   (KLON,KLEV+1)       :  Precip rain       (kg/m2s)
! PFLXS   (KLON,KLEV+1)       :  Precip snow       (kg/m2s)
! PCLCOV  (KLON,KLEV)         :  cloud fraction   0..1
! PPRCOV  (KLON,KLEV)         :  precipitation fraction   0..1
! PCEN(KLON,KLEV,KCHEM)       :  CONCENTRATION OF TRACERS           (kg/kg)
! PTENC0(KLON,KLEV,KCHEM)     :  TOTAL TENDENCY OF CONCENTRATION OF TRACERS BEFORE(kg/kg s-1)
!
! NB: PCLWAT is the in-cloud water mixing ratio
! OUTPUTS:
! -------
! PTENC1 (KLON,KLEV,KCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS after (kg/kg s-1)
! PLOSS(KLON,KCHEM_SCAV)          : Total Mass Loss due to scavening     (kg/m2 s-1)!
!
!**   INTERFACE.
!     ----------
!          *CHEM_SCAV* IS CALLED FROM *CHEM_MAIN*.
!
!     AUTHOR.
!     -------
!        Johannes Flemming 
!        
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-11-09


!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST    ,ONLY : RG, RD
USE YOMLUN   , ONLY : NULOUT
USE YOEDBUG   ,ONLY : KSTPDBG, NSTPDBG
USE YOM_YGFL , ONLY : YCHEM

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV, KCHEM, KCHEM_SCAV, KSTEP

REAL(KIND=JPRB),INTENT(IN)    :: PDP(KLON,KLEV) , PRSF1(KLON,KLEV) , PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(IN)    :: PCLCOV(KLON,KLEV) , PCLWAT(KLON,KLEV),PCLICE(KLON,KLEV)  
REAL(KIND=JPRB),OPTIONAL, INTENT(IN)    ::  PPRCOV(KLON,KLEV)  
REAL(KIND=JPRB),INTENT(IN)    :: PFLXR(KLON,KLEV+1), PFLXS(KLON,KLEV+1)
REAL(KIND=JPRB),INTENT(IN)    :: PTENC0(KLON,KLEV,KCHEM), PCEN(KLON,KLEV,KCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY

REAL(KIND=JPRB),INTENT(OUT)   :: PWLOSS(KLON,KCHEM_SCAV), PTENC1(KLON,KLEV,KCHEM)

!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM), PARAMETER :: IMODE = 2 ! Choice of parameter scheme. Scheme 2 is optimized for TM5
INTEGER(KIND=JPIM) :: JK, JL, JT, IWETDEP

REAL(KIND=JPRB) :: ZSCAV
REAL(KIND=JPRB) :: ZBETA,  ZBETAR
REAL(KIND=JPRB) :: ZDP, ZDX, ZDZ, ZFRAC, ZFUNC, ZRHO
REAL(KIND=JPRB) :: ZEPSQLIQ, ZEPSFLX
REAL(KIND=JPRB) :: ZRD, ZLVMR2MMR, ZH2R, ZRET, ZHNRYEFT, ZHNRYEF    
REAL(KIND=JPRB) :: ZLIQ2TOT, ZICE2TOT, ZLIQ2GAS, ZICE2GAS, ZRAINW, ZFALLSP
REAL(KIND=JPRB) :: ZPRCOV, ZCLCOV, ZFLXR, ZFLXS,  ZCLWAT, ZCLICE,ZCLTOT, ZMINCLCOV, ZMINPRCOV 
 ! Interstitial Fraction: 30% of aerosol remains in atmosphere
REAL(KIND=JPRB),PARAMETER  ::  ZINTERST_FR = 0.3_JPRB 
REAL(KIND=JPRB),PARAMETER  :: ZDGHNO3 = 0.136      ! viscosity of HNO3 in [cm2/s] 
REAL(KIND=JPRB),PARAMETER  :: ZDGAIR  = 0.133      ! viscosity of air in [cm2/s] 
REAL(KIND=JPRB),PARAMETER  :: ZXMHNO3    =1.008_JPRB + 14.007_JPRB + 3*16.0_JPRB ! HNO3 tracer mass
REAL(KIND=JPRB),PARAMETER :: ZRDRAD2 = (1E-5)**2  ! square of raindroplet radius (20 microns)
REAL(KIND=JPRB),PARAMETER :: ZMAX_LWC   =2.e-3    ! kg/m3 
REAL(KIND=JPRB)  :: ZRLWC,ZRDRAD, ZRU, ZNRE,ZNSC,ZNSH,  ZKG
REAL(KIND=JPRB)            :: ZRL      ! composite factor of Rgas and liquid water content of raining cloud
                                       ! rgas (8.314 J/mol/K) ---> 0.08314 atm/(mol/l)/K
                                       ! 1e-6 corresponds to 1 g/m3 dimensionless 
LOGICAL :: LLWDAER 
LOGICAL :: LLPRINT, LLCHEM_WDFR

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHEM_SCAV',0,ZHOOK_HANDLE)


LLPRINT=.FALSE.
LLCHEM_WDFR=.TRUE.

DO JL=1,NSTPDBG
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO

ZEPSFLX =1.E-18_JPRB
ZEPSQLIQ=1.E-18_JPRB

!* mini cloud cover and precip cover
ZMINCLCOV=0.001_JPRB
ZMINPRCOV=0.001_JPRB

!* precip fall speed 
ZFALLSP = 5.0_JPRB

!* ideal gas constant in atm M-1
ZRD=1000.0_JPRB * RD * 9.8692_JPRB / 1000000.0_JPRB
ZRD=0.082_JPRB

ZRL=RG/1e2_JPRB*1e-6_JPRB 

!* initialisation    
!* re-evaporation fraction to account for drop shrinking without releasing species
ZFRAC=0.2_JPRB
!* update tendecies  

!* if not LLCHEM_WDFR  
ZPRCOV =  1.0_JPRB
ZCLCOV =  1.0_JPRB


PTENC1(KIDIA:KFDIA,1:KLEV,1:KCHEM) =PTENC0(KIDIA:KFDIA,1:KLEV,1:KCHEM)

IWETDEP=0

!* LOOP over species
DO JT=1,KCHEM

  IF ( YCHEM(JT)%HENRYA <=  0.0_JPRB ) CYCLE

! identify aerosols
  LLWDAER = (TRIM(YCHEM(JT)%CNAME) == "SO4" &
       & .OR. TRIM(YCHEM(JT)%CNAME) == "NH4" &
       & .OR. TRIM(YCHEM(JT)%CNAME) == "NO3_A") 

    IWETDEP=IWETDEP+1
    ZHNRYEF=YCHEM(JT)%HENRYA
    ZH2R  =YCHEM(JT)%HENRYB

!* set flux to zero 
    DO JL=KIDIA,KFDIA
      PWLOSS(JL,IWETDEP)=0._JPRB
    ENDDO
!* LOOP OVER LAYERS  
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA

        ZFLXR =  PFLXR(JL,JK)
        ZFLXS =  PFLXS(JL,JK)

!--  Precip flux change grid box average - indicator for rain/snow formation or evaporation
        ZBETA = (PFLXR(JL,JK+1) - PFLXR(JL,JK)) + ( PFLXS(JL,JK+1) - PFLXS(JL,JK) )  ! in kg m-2 s-1 
        ZCLWAT =  PCLWAT(JL,JK) 
        ZCLICE =  PCLICE(JL,JK) 

        IF (  ZBETA ==  0.0_JPRB .AND. ZFLXR < ZEPSFLX  )  CYCLE 

        IF ( LLCHEM_WDFR ) THEN 
!* use effective flux and cloud cover for liquid water content
          IF (PRESENT(PPRCOV) ) THEN
            ZPRCOV = MIN(MAX(0.0_JPRB,PPRCOV(JL,JK)),1.0_JPRB)  ! grid scale precip
          ELSE
            ZPRCOV = 0.05    ! convective precip  
          ENDIF  
          ZCLCOV = MIN(1.0_JPRB,MAX(0.0_JPRB,PCLCOV(JL,JK)))
          IF (ZPRCOV >= ZMINPRCOV) THEN
            ZFLXR =  ZFLXR / ZPRCOV 
            ZFLXS =  ZFLXS / ZPRCOV  
            ZBETA = ZBETA / ZPRCOV
          ELSE
            ZFLXR =  0.0_JPRB 
            ZFLXS =  0.0_JPRB  
            ZBETA =  0.0_JPRB
          ENDIF
          IF (ZCLCOV >= ZMINCLCOV ) THEN 
            ZCLWAT =  MAX(0.0_JPRB,PCLWAT(JL,JK) /  ZCLCOV)
            ZCLICE =  MAX(0.0_JPRB,PCLICE(JL,JK) /  ZCLCOV)
          ELSE
            ZCLWAT = 0.0_JPRB  
            ZCLICE = 0.0_JPRB  
          ENDIF 
        ENDIF


!* calculate air density, layer depth 
        ZRHO=PRSF1(JL,JK)/(RD*PTP(JL,JK))
        ZDZ= PDP(JL,JK) / (ZRHO*RG)
        ZDP =  PDP(JL,JK)
! clwc mass mixing ratio to volume mixing ratio : rho air / rho cloud water - note it is liquid water not vapor
        ZLVMR2MMR=ZRHO/1000.0_JPRB 
!* scvaning coefficient according to "Harvard wet deposition scheme for GMI" Jacobs, D.J. 2000
! zscav should be solved fration ->  henry 
!* Retention coefficient for mixed clouds
        IF (PTP(JL,JK) < 268.0_JPRB) THEN
          IF (TRIM(YCHEM(JT)%CNAME) == "H2O2") THEN
            !ZRET=0.05_JPRB   ! Special case for H2O2 Jacobs Table 1
             ZRET=0.6_JPRB   ! Use optimized retention, as H2O2 wet dep. appears too low 
                             ! compared to TM5. See also von Blohn et al., ACP 2011
          ELSEIF (TRIM(YCHEM(JT)%CNAME) == "HNO3" .OR. TRIM(YCHEM(JT)%CNAME) == "NH3" ) THEN
            ZRET=1.0_JPRB   ! Keep unity (Mari et al.)
          ELSE
            ZRET=0.02_JPRB   ! For others assume retention of 0.02
          ENDIF
        ELSE
!* otherwise 1.0  
          ZRET=1.0_JPRB
        ENDIF
! Temperature dependency of henry constant 
        ! Henrys are in M/atm = (mol/liter)/atm - RD has to be changed 
        ZHNRYEFT=ZHNRYEF*EXP(ZH2R * (1.0_JPRB/PTP(JL,JK)-1.0_JPRB/298.0_JPRB))  
!* liquid phase to gas phase fraction - henry's law
        IF (IMODE == 1_JPIM) THEN
        !* Standard - (this leads to too low scavenging rates in comparison to TM5)
          ZLIQ2GAS=ZHNRYEFT*ZCLWAT*ZRD*PTP(JL,JK)*ZLVMR2MMR 
        ELSEIF(IMODE == 2_JPIM) THEN
          !*VH - compute liq/gas fraction on old-fashioned TM5 way, 
          !*VH - using constant liquid water content, part of ZRL
          ZLIQ2GAS=ZHNRYEFT*PTP(JL,JK)*ZRL
        ENDIF
!* ice phase to gas phase fraction set to zero, to be improved later
        ZICE2GAS=0.0_JPRB 
        IF ((IMODE == 2_JPIM) .AND. &
&           (TRIM(YCHEM(JT)%CNAME) == "HNO3" .OR. TRIM(YCHEM(JT)%CNAME) == "H2O2" )) THEN
          ZICE2GAS=ZHNRYEFT*ZCLICE*ZRD*PTP(JL,JK)*ZLVMR2MMR 
        ENDIF
!* liquid phase to total fraction 
        ZLIQ2TOT=ZLIQ2GAS/(1.0_JPRB+ZLIQ2GAS+ZICE2GAS)  
!* ice phase to total fraction 
        ZICE2TOT=ZICE2GAS/(1.0_JPRB+ZLIQ2GAS+ZICE2GAS)  
!* rain out in clouds 
        ZCLTOT = ZCLWAT ! (kg water /kg air)
        IF((IMODE == 2_JPIM) .AND. & 
&           (TRIM(YCHEM(JT)%CNAME) == "HNO3" .OR. TRIM(YCHEM(JT)%CNAME) == "H2O2" )) THEN
          ! also include ice for HNO3
          ZCLTOT=ZCLWAT + ZCLICE 
        ENDIF
        IF (ZCLTOT > ZEPSQLIQ .AND. ZBETA > 0.0_JPRB ) THEN
!* relative water loss due to precip formation
!        ZBETAR=ZBETA / ( ZDP * ZCLWAT / RG ) ! in s-1
        ZBETAR=ZBETA / ( ZDP * ZCLTOT / RG ) ! in s-1
        IF (LLPRINT .AND. ZBETA /= 0._JPRB .AND. ZCLWAT > ZEPSQLIQ ) THEN
          WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV1'',5I3,(8E10.3))') KSTEP,JL,JK,&
&         ZBETAR,ZBETA,ZSCAV,ZDZ,ZRHO,PCLCOV(JL,JK),ZCLWAT
        ENDIF
        ZBETAR=MIN( 200._JPRB, MAX( ZBETAR, 0._JPRB ))
!* scavenging coefficient   
 !In-cloud scavenging is different for aerosol than for gas-phase 
        IF ( LLWDAER ) THEN
         ! aerosol: use interstitial fraction 
          ZSCAV=(1.0_JPRB-ZINTERST_FR)*ZBETAR
        ELSE
          ZSCAV=(ZRET*ZLIQ2TOT + ZICE2TOT)*ZBETAR
        ENDIF  
        ZFUNC=EXP(-ZSCAV*PTSPHY)                     ! N.D.       (N.D.)
        ZDX = PCEN(JL,JK,JT)*(ZFUNC - 1._JPRB) * (MIN(ZCLCOV,ZPRCOV))      ! in kg kg-1
        PTENC1 (JL,JK,JT) = PTENC1(JL,JK,JT) + ZDX/PTSPHY                ! in kg kg-1 s-1
        PWLOSS(JL,IWETDEP) = PWLOSS(JL,IWETDEP) - ZDX/PTSPHY * ZDP/RG             ! in kg m-2 s-1
        IF (LLPRINT .AND. ZBETA > 0._JPRB) THEN
          WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV2'',5I3,(9E10.3))')&
&         KSTEP,JL,JK,PCEN(JL,JK,JT),PTENC1(JL,JK,JT),PTENC0(JL,JK,JT),ZBETA,ZFUNC,ZDX,PWLOSS(JL,IWETDEP)
        ENDIF
      ENDIF

!-- reevaporation  
      IF (ZBETA < 0.0_JPRB ) THEN
!-- security on fluxes added
        IF (ZFLXR+ZFLXS > ZEPSFLX) THEN
          ZBETAR=ZBETA/(ZFLXR+ZFLXS)
        ELSE
          ZBETAR=ZBETA
        ENDIF
        IF ( ZFLXR+ZFLXS <= ZEPSFLX) THEN
!-- total reevaporation
         ZBETAR=MIN(MAX(0._JPRB, -ZBETAR), 1._JPRB)              ! N.D.
       ELSE
!-- non total reevaporation 
         ZBETAR=MIN(MAX(0._JPRB, -ZBETAR)*ZFRAC, 1._JPRB)        ! N.D.
       ENDIF
       ZDX = (ZBETAR*PWLOSS(JL,IWETDEP) * (RG/ZDP) *PTSPHY) * ZPRCOV 
       PTENC1(JL,JK,JT) = PTENC1(JL,JK,JT) + ZDX/PTSPHY
       PWLOSS(JL,IWETDEP) = PWLOSS(JL,IWETDEP) - ZDX/PTSPHY * ZDP/RG             ! in kg m-2 s-1
       IF (LLPRINT .AND. ZBETAR > 0._JPRB) THEN
         WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV3'',5I3,(11E10.3))') KSTEP,JL,JK,&
&        PTENC0(JL,JK,JT),PCEN(JL,JK,JT),PTENC1(JL,JK,JT),PWLOSS(JL,IWETDEP),ZBETAR,ZDX
       ENDIF
     ENDIF

!*  !*  wash-out with rain when flux is positive
    IF (ZFLXR > ZEPSFLX ) THEN    
!* rain water in box in kg/kg
        ZRAINW=(ZFLXR/ZFALLSP)/ZRHO
!* liquid phase to gas phase fraction - henry's law
        ZLIQ2GAS=ZHNRYEFT*ZRAINW*ZRD*PTP(JL,JK)*ZLVMR2MMR 
!* liquid phase to total fraction 
        ZLIQ2TOT=ZLIQ2GAS/(1.0_JPRB+ZLIQ2GAS)  
!*  relative loss per s   
!        ZBETAR=ZFALLSP/ZDZ     ! s-1
        IF (IMODE == 1 ) THEN
!         see eq. 14 Jacobs  
          ZBETAR = 0.1 * ZFLXR
        ELSEIF (IMODE ==2) THEN
          !Roelofs and Lelieveld, 1995
          ! vol mixing ratio
          ZRLWC  = 72._JPRB*((ZFLXR*3600)**0.88)*1.e-9_JPRB
          ! Droplet radius [cm]
          ZRDRAD = 0.1_JPRB*0.3659_JPRB*(((ZFLXR+ZFLXS)*3600)**0.21_JPRB)
          !*******************************************
          ! ZRU: Terminal velocity  in cm/s
          ! ZNRE: Reynolds number
          ! ZNSH: Sherwood number
          ! ZNSC: Schmidt number
          !*******************************************
          ZRU    = 100.*9.58*(1.-exp(-(ZRDRAD*10./0.885)**1.147))
          ! see Seinfeld (1986)
          ZNRE  = 2.*ZRDRAD*ZRU/ZDGAIR
          ZNSC  = (ZDGAIR/ZDGHNO3)**(1./3.)
          ZNSH  = 1.+0.3*(ZNRE**0.5)*ZNSC
          ZKG   = ZDGHNO3/ZRDRAD*ZNSH
          ! this loss rate corresponds to HNO3
          ZBETAR= 3.*ZKG*ZRLWC/ZRDRAD
          ! Adapt for any species
          ZBETAR = ZBETAR * SQRT(ZXMHNO3/YCHEM(JT)%RMOLMASS  )    
        ENDIF 
        IF (LLWDAER ) THEN
! Assume a wash-out coefficient of 0.05 mm^-1 (raindepth)
         ! (Dana and Hales, Atmos. Env. 1976, pp. 45-50)
! Note that units of ZFLXR (kg/m2/s) corresponds to mm / s 
          ZSCAV = 0.05 * ZFLXR
          ZSCAV = MAX(ZSCAV, 0._JPRB)
        ELSE 
!* scavenging rate 
          ZSCAV= ZLIQ2TOT*ZBETAR 
        ENDIF
    
        ZFUNC=EXP(-ZSCAV*PTSPHY)                     ! N.D.       (N.D.)
        ZDX = PCEN(JL,JK,JT)*(ZFUNC - 1._JPRB)*ZPRCOV   ! in kg kg-1
        PTENC1 (JL,JK,JT) = PTENC1(JL,JK,JT) + ZDX/PTSPHY                ! in kg kg-1 s-1
        PWLOSS(JL,IWETDEP) = PWLOSS(JL,IWETDEP) - ZDX/PTSPHY * ZDP/RG             ! in kg m-2 s-1

     ENDIF
   
    ENDDO
  ENDDO
ENDDO

!! debug undo anything  
!! PTENC1(KIDIA:KFDIA,1:KLEV,1:KCHEM) =PTENC0(KIDIA:KFDIA,1:KLEV,1:KCHEM)
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHEM_SCAV',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_SCAV 
