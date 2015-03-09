SUBROUTINE TM5_CALRATES(KIDIA, KFDIA, KLON, KL, KLEV, KAEROC, PTP, PRSF1, &
     & PQP, PAP, PIP, PLP, PRJ, PCLOUD_REFF, PO3, PHO2, &
     & PNH4,PNO3_A, PSO4, &
     & PAEROP,PSAD_AER,PSAD_CLD,PSAD_ICE, &
     & PRR)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   evaluation of reaction rates (and photolysis rates)
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_calrates* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KL    :  Current level
! KLEV  :  Number of Levels
! KAEROC : dimension of aerosol field
! PQP     (KLON,KLEV)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON,KLEV)         :  TEMPERATURE                  (K)
! PAP     (KLON,KLEV)         :  CLOUD FRACTION               0..1  
! PIP     (KLON,KLEV)         :  ICWC                         (kg/kg)
! PLP     (KLON,KLEV)         :  LCWC                         (kg/kg)
! PRSF1(KLON,KLEV)             : FULL-LEVEL PRESSURE          (Pa)
! PO3, PHO2, PNH4,PNO3_A, PSO4: concentrations of ozone, HO2, and ammonium, nitrate and sulphate chem. aerosol

! PRJ  (KLON,NPHOTO)     : photolysis rates
! PAEROP(KLON,KLEV,KAEROC)  : Aerosol concentrations  (kg/kg)
!
!
! OUTPUTS:
! -------
! PRR  (KLON,NREAC)      : reaction rates
! PRJ  (KLON,NPHOTO)     : photolysis rates
! PSAD_AER,PSAD_CLD,PSAD_ICE: surface area density for aerosol, cloud and ice, for diagnostics purposes
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOMCST   , ONLY : RPI  , RMD , RD, RNAVO
USE TM5_CHEM_MODULE , ONLY : IO3, IHO2, &
 & KNOO3,   KHO2NO,  KMO2NO,  KNO2OH,  KOHHNO3, KNO2O3,  KNONO3,  KNO2NO3, &
 & KN2O5,   KHNO4OH, KNO2HO2, KHNO4M,  KODM,    KH2OOD,  KO3HO2,  KCOOH,   &
 & KO3OH,   KHPOH,   KFRMOH,  KCH4OH,  KOHMPER, KOHROOH, KMO2HO2, KMO2MO2, &
 & KHO2OH,  KHO2HO2, KN2O5AQ, KN2O5L,  KH2OH,   KC41,     &
 & KC43,    KC44,    KC46,    KC47,    KC48,    KC49,    KC50,    KC52, &    
 & KC53,    KC54,    KC57,     KC58,   KC59,     KC61,   KC62,     KC73, &    
 & KC76,     KC77,   KC78,     KC79,   KC80,     KC81,   KC82,     KC83,  &   
 & KC84,     KC85,   Kdmsoha,  Kdmsohb,  Kdmsno3,  Kso2oh, Knh3so4,  Knh3oh, &   
 & Knh2no,   Knh2no2,Knh2ho2,  Knh2o2,    Knh2o3,   krn222,    KO3PO3,KO3PO2, KNO2OHA, &    
 & KNO2OHB,   KOHHNO3A,KOHHNO3B,  KOHHNO3C, KNO2NO3A,   KNO2NO3B, KNO2HO2A,   KNO2HO2B, &   
 & KHO2HO2A,   KHO2HO2B, KHO2HO2C,   KC47A,   KC47B,      KC48A,    KC48B,      KC61A,   &   
 & KC61B,      kso2oha,    kso2ohb,    kdmsohc, kcooha,     kcoohb,     kcoohc,     kcoohd,&     
 & kohmcho,   kohmch2cho,  kno3mcho,   kno3mch2cho, kohmvk, &    
 & kohole,     kohmacr,    ko3mvk,     ko3ole,     ko3macr,    kno3ole, &
 & kohc3h8,  ko3c3h6,  kno3c3h6,  kohethoh,   &
 & kohterp,  ko3terp,  kno3terp,  kohhcooh,  kohch3oh,  &
 & kno3ho2,  kohc3h6a,  kohc3h6b,  kohc3h6, kno3mo2,  kohc2h6,  &
 & kno3c2o3,  kno3xo2, kohmcooh, kohispd, ko3ispd,kno3ispd, &
 & kohacet,kohaceta,kohacetb,kaco2ho2,kaco2mo2,kaco2no,kaco2xo2, &
 & kxo2xo2n,kxo2n, & 
 & KNOIC3H7O2,KHO2IC3H7O2,KNOHYPROPO2,KHO2HYPROPO2, &
 & KHO2L, KHO2_AER , KN2O5_AER, KNO3_AER, &
 & RATES_LUT, NTLOW, NTEMP, &
 & XMH2O, XMAIR, NREAC
USE TM5_PHOTOLYSIS_NEW, ONLY : NPHOTO, JO2, JO3D

USE YOEAERSRC, ONLY : YREAERSRC
USE YOEAERSNK ,ONLY : YREAERSNK

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KL, KLEV, KAEROC  
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(IN)    :: PQP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PIP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PLP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCLOUD_REFF(KLON,KLEV)    
REAL(KIND=JPRB),INTENT(IN)    :: PO3(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PHO2(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PNH4(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PNO3_A(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PSO4(KLON)

REAL(KIND=JPRB),INTENT(INOUT)   :: PRJ(KLON,NPHOTO)    
REAL(KIND=JPRB),INTENT(IN)      :: PAEROP(KLON,KLEV,KAEROC)
REAL(KIND=JPRB),INTENT(INOUT)   ::   PSAD_AER(KLON,KLEV),PSAD_CLD(KLON,KLEV),PSAD_ICE(KLON,KLEV)

REAL(KIND=JPRB),INTENT(OUT)     :: PRR(KLON,NREAC)    

! * LOCAL 

INTEGER(KIND=JPIM)            :: IAER,IAERH,ISSO4,INBSS,INBDU, INBBC, INBSU, INBST, INBOM
INTEGER(KIND=JPIM)            :: IRH, JTAB

! * cloud and aerosol chemistry of n2o5, ho2 and no3
REAL(KIND=JPRB)               :: ZKT_LIQ_N2O5, ZKT_ICE_N2O5, ZKT_AER_N2O5, ZM_AER, ZRHO_P, ZVFRAC
REAL(KIND=JPRB)               :: ZKT_LIQ_HO2,ZKT_ICE_HO2, ZKT_AER_HO2
REAL(KIND=JPRB)               :: ZRH,ZWV, ZTR, ZR_EFF, ZKTNO3_AER
REAL(KIND=JPRB), PARAMETER    :: ZRHO_SS=2.2 ! gr/cm^3 ! mean density sea salt. Is this correct?
REAL(KIND=JPRB), PARAMETER    :: ZRHO_DD=2.5 ! gr/cm^3 ! mean density dessert dust. Is this correct?
REAL(KIND=JPRB), PARAMETER    :: ZRHO_OM=1.8  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_BC=1.0  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_SO4=1.7  ! gr/cm^3
REAL(KIND=JPRB), PARAMETER    :: ZRHO_H2O=1.0  ! gr/cm^3 (water)

!* tentative sea salt effective radii (cm).
REAL(KIND=JPRB), DIMENSION(3), PARAMETER    :: ZR_SS=(/0.1e-4,0.7e-4,8.e-4/)
!* Taken from J.J.Morcrette
REAL(KIND=JPRB), DIMENSION(3), PARAMETER    :: ZR_DD=(/0.051e-4,0.81e-4,18.e-4/)
REAL(KIND=JPRB), PARAMETER    :: ZR_OM = 0.13e-4 !cm
REAL(KIND=JPRB), PARAMETER    :: ZR_BC = 0.04e-4 !cm
!REAL(KIND=JPRB), PARAMETER    :: ZR_SO4 = 0.355e-4 !cm SO4 dry particle radius, email Morcrette 
REAL(KIND=JPRB), PARAMETER    :: ZR_SO4 = 0.18e-4   !cm SO4 dry particle radius, Martin et al., 2003

REAL(KIND=JPRB), PARAMETER    :: ZR_NO3_A=0.2e-4 ! cm (guess value for nitrate particles. Assume also for ammonia)

!* Growth factors corresponding to RH table as given in RRHTAB, according to J.J. Morcrette
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_SO4= &
         & (/1.00,1.00,1.00,1.00,1.169,1.220,1.282,1.363,1.485,1.581,1.732,2.085/)
! According to Chin et al., AMS 2002
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_BC= &
         & (/1.00,1.00,1.00,1.00,1.00 ,1.000,1.000,1.000,1.200,1.300,1.400,1.500/)
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_OM= &
         & (/1.00,1.00,1.00,1.00,1.169,1.200,1.300,1.400,1.500,1.550,1.600,1.800/)
REAL(KIND=JPRB), DIMENSION(12), PARAMETER    :: ZRH_GROWTH_SS= &
         & (/1.00,1.00,1.00,1.00,1.200,1.600,1.700,1.800,2.000,2.200,2.400,2.900/)

! Assumed uptake coefficients.
REAL(KIND=JPRB)               :: ZG_HO2_L           ! gamma (HO2) on cloud according to Thornton
REAL(KIND=JPRB), PARAMETER    :: g_ho2_i=0.025_JPRB ! cooper & abbatt, 1996.
REAL(KIND=JPRB), PARAMETER    :: g_ho2_l=0.06_JPRB  ! Bulk liquid uptake for HO2, Kolb et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: g_ho2_dd=0.06_JPRB ! Bedjanian et al., ACPD 2013 consider this as an upper limit...
REAL(KIND=JPRB), PARAMETER    :: g_ho2 = 0.06       ! Abbatt, Lee and Thornton, Chem. Soc. Rev., 2012, 41, 6555-6581
REAL(KIND=JPRB), PARAMETER    :: g_ho2_high = 0.7   !Liang et al., ACPD 2013; valid for 'anthropogenic' aerosol
! Specifics related to HO2 heterogeneous chemistry (Thornton et al., JGR 2008)
REAL(KIND=JPRB):: ZDG, ZM_CLD,ZM_ICE,ZSAD_CLOUD,ZSAD_ICE,ZR_ICE,ZRHO
REAL(KIND=JPRB):: ZCONC_HO2, ZNUM, ZDENOM, ZK_EFF
REAL(KIND=JPRB):: ZHPL_FIX=3.16227E-6_JPRB ! is rain water ph=5.5 H+ 
REAL(KIND=JPRB), PARAMETER :: ZK_EQ  = 2.1E-5 
REAL(KIND=JPRB), PARAMETER :: ZHNRYA=4E3 ! Hanson et al., 1992
REAL(KIND=JPRB), PARAMETER :: ZHNRYB=5900 ! Hanson et al., 1992
REAL(KIND=JPRB)            :: ZH_HO2 ! Henry constant for  HO2
REAL(KIND=JPRB)            :: ZH_EFF      ! Effective HO2 henry constant
REAL(KIND=JPRB), PARAMETER :: ZK1A=2.4E9, ZK1B=-2.36E3    ! Reaction rate constants
REAL(KIND=JPRB), PARAMETER :: ZK2A=1.6E10, ZK2B=-1.51E3   ! for aq. phase HO2 ractions
REAL(KIND=JPRB)            :: ZK1, ZK2
REAL(KIND=JPRB), PARAMETER :: ZALPH_HO2I  = 1./ 0.5       ! Inverse of Alpha


!VH Standard settings for g_n2o5
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_i=0.02_JPRB !, g_n2o5_l=0.02_JPRB
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_SS=0.02
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_DD=0.01 ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_OM=0.02
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_BC=0.01 ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_SO4=0.02 ! e.g. Macintyre and Evans, ACP 2010
REAL(KIND=JPRB)               :: zg_n2o5_l
REAL(KIND=JPRB), PARAMETER    :: ZM_HO2 =  (1+2*16.)/6.02E23 *1e-3 ! HO2 mass, kg/molec
REAL(KIND=JPRB), PARAMETER    :: ZM_N2O5 =  (2*14+5*16.)/6.02E23 *1e-3 ! N2O5 mass, kg/molec
REAL(KIND=JPRB)               :: ZC_Thermal_N2O5, ZC_Thermal_HO2
! NO3 uptake...
REAL(KIND=JPRB), PARAMETER    :: g_no3 = 0.001

REAL(KIND=JPRB)               :: ZR_CLOUD
REAL(KIND=JPRB)               :: ZSAD_AER,ZSAD_AERT

! * Reduced efficiency of heterogeneous chemistry on clouds due to subgrid scale effects
REAL(KIND=JPRB)               :: ZCC, ZSGS_MIX_HO2,ZSGS_MIX_N2O5


! * help variables
INTEGER (KIND=JPIM)  :: ITEMP
REAL(KIND=JPRB)      :: ZTEMP, ZRX1, ZRX2, ZRX3
REAL(KIND=JPRB)      :: ZH2OX, ZAIRD, ZO2, ZO3, ZO3_P


REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('TM5_CALRATES',0,ZHOOK_HANDLE )
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, YCHEM=>YGFL%YCHEM, &
 & RRHTAB=>YREAERSNK%RRHTAB, &
 & NTYPAER=>YREAERSRC%NTYPAER)

ZRX3=0.6_JPRB

DO JL=KIDIA,KFDIA
    ZTEMP=PTP(JL,KL)
    ITEMP=nint(ZTEMP-float(NTLOW))
    ITEMP=min(max(ITEMP,1_JPIM),ntemp) !limit temperatures in loop-up table range
    !
    ! 1.0 Calculation of relative humidity [%]
    ! Richardson's approximation for water vapor pressure
    ! should be calculated in subroutine rates
    !
    ZAIRD = 7.24291e16_JPRB*PRSF1(JL,KL)/ZTEMP
    ZH2OX = PQP(JL,KL)*ZAIRD*xmair/xmh2o
    ! ZTR=1.0_JPRB-373.15_JPRB/ZTEMP
    ! ZWV=exp((((-.1299_JPRB*ZTR-0.6445_JPRB)*ZTR-1.976_JPRB)*ZTR+13.3185_JPRB)*ZTR)
    ! ZRH=ZH2OX*ZTEMP/(1013.25_JPRB*ZWV*7.24291e16_JPRB)
    ! ZRH = max(min(ZRH,100.0_JPRB),0.0_JPRB)   !limit rh between 0-100%

    ZO2=0.209476*ZAIRD

    ZO3 = MAX(PO3(JL) / YCHEM(IO3)%RMOLMASS *ZAIRD*RMD ,0._JPRB)
    !
    !2.0 **** calculate three body reaction rates
    !
    ZRX1=RATES_LUT(KNO2OHA,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KNO2OHB,ITEMP)
    PRR(JL,kno2oh)=ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    ZRX1=RATES_LUT(KOHHNO3C,ITEMP)
    ZRX2=RATES_LUT(KOHHNO3B,ITEMP)*ZAIRD
    PRR(JL,kohhno3)=RATES_LUT(KOHHNO3A,ITEMP)+ZRX1*ZRX2/(ZRX1+ZRX2)
    ZRX1=RATES_LUT(KNO2NO3A,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KNO2NO3B,ITEMP)
    PRR(JL,kno2no3)=ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    ZRX1=RATES_LUT(KNO2HO2A,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KNO2HO2B,ITEMP)
    PRR(JL,kno2ho2)=ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    ZRX1=RATES_LUT(kcooha,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(kcoohb,ITEMP)
    PRR(JL,kcooh)=ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+log10(ZRX1/ZRX2)**2_JPIM))
    !JEW: now add the second term for CO + OH
    ZRX1=RATES_LUT(kcoohc,ITEMP)
    ZRX2=RATES_LUT(kcoohd,ITEMP)/ZAIRD
    PRR(JL,kcooh)=PRR(JL,kcooh)+(ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+log10(ZRX1/ZRX2)**2_JPIM)))    
    ZRX1=RATES_LUT(KC61A,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KC61B,ITEMP)
    PRR(JL,kc61)=ZRX1/(1._JPRB+ZRX1/ZRX2)*ZRX3**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))

    ZRX1=RATES_LUT(kohc3h6a,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(kohc3h6b,ITEMP)
    PRR(JL,kohc3h6)=ZRX1/(1._JPRB+ZRX1/ZRX2)*0.5_JPRB**(1./(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))

    !
    ! 3.0 photolysis rates and 2 body reactions    
    !
    PRR(JL,knoo3)=RATES_LUT(KNOO3,ITEMP)  
    PRR(JL,kho2no)=RATES_LUT(KHO2NO,ITEMP)
    PRR(JL,kmo2no)=RATES_LUT(Kmo2NO,ITEMP)
    PRR(JL,kno2o3)=RATES_LUT(KNO2O3,ITEMP)
    PRR(JL,knono3)=RATES_LUT(KNONO3,ITEMP)
    PRR(JL,kn2o5)=PRR(JL,kno2no3)/RATES_LUT(KN2O5,ITEMP)
    PRR(JL,khno4oh)=RATES_LUT(KHNO4OH,ITEMP) 
    PRR(JL,khno4m)=PRR(JL,kno2ho2)/RATES_LUT(KHNO4M,ITEMP)
    PRR(JL,kodm)=RATES_LUT(KODM,ITEMP)
    PRR(JL,kh2ood)=RATES_LUT(KH2OOD,ITEMP)
    PRR(JL,ko3ho2)=RATES_LUT(KO3HO2,ITEMP)
    !old formulation    PRR(JL,kcooh)=1.5E-13+9E-14*airp/101325. 
    PRR(JL,ko3oh)=RATES_LUT(KO3OH,ITEMP)
    PRR(JL,khpoh)=RATES_LUT(KHPOH,ITEMP)
    PRR(JL,kfrmoh)=RATES_LUT(KFRMOH,ITEMP)
    PRR(JL,kch4oh)=RATES_LUT(KCH4OH,ITEMP)
    PRR(JL,kh2oh)=RATES_LUT(kh2oh,ITEMP)*550.e-9_JPRB*ZAIRD !h2=550ppbv JEW update
    PRR(JL,kohmper)=RATES_LUT(KOHMPER,ITEMP)
    PRR(JL,kohrooh)=RATES_LUT(KOHROOH,ITEMP)
    PRR(JL,kmo2ho2)=RATES_LUT(KMO2HO2,ITEMP)
    PRR(JL,kmo2mo2)=RATES_LUT(KMO2MO2,ITEMP)
    PRR(JL,kho2oh)=RATES_LUT(KHO2OH,ITEMP)
    PRR(JL,kho2ho2)=(RATES_LUT(KHO2HO2A,ITEMP) + &
      &  RATES_LUT(KHO2HO2B,ITEMP)*ZAIRD)*(1._JPRB+RATES_LUT(KHO2HO2C,ITEMP)*ZH2OX)
    PRR(JL,kc41)=RATES_LUT(kc41,ITEMP)      
    ! JEW for ALD take the average of the C2 and C3 rate co-efficients; measurements suggest
    ! that CH3CHO only comprises 50% of [higher aldehydes] - grossman et al, JGR, 2003.       
    PRR(JL,kc43)=(RATES_LUT(kohmcho,ITEMP)+RATES_LUT(kohmch2cho,ITEMP))/2._JPRB
    PRR(JL,kc44)=(RATES_LUT(kno3mcho,ITEMP)+ RATES_LUT(kno3mch2cho,ITEMP))/2._JPRB
    PRR(JL,kc46)=RATES_LUT(KC46,ITEMP)
    ZRX1=RATES_LUT(KC47A,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KC47B,ITEMP)
    PRR(JL,kc47)=ZRX1/(1._JPRB+ZRX1/ZRX2)*0.3_JPRB**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    ZRX1=RATES_LUT(KC48A,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(KC48B,ITEMP)
    PRR(JL,kc48)=ZRX1/(1._JPRB+ZRX1/ZRX2)*0.3_JPRB**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    PRR(JL,kc49)=RATES_LUT(KC49,ITEMP)
    PRR(JL,kc50)=RATES_LUT(KC50,ITEMP)
    PRR(JL,kc52)=RATES_LUT(KC52,ITEMP)    
    PRR(JL,kc53)=RATES_LUT(KC53,ITEMP)
    PRR(JL,kc54)=RATES_LUT(KC54,ITEMP)
    ! JEW updated as MVC and MACR are now the species ispd  
    PRR(JL,kc57)=RATES_LUT(kohole,ITEMP)    
    PRR(JL,kc58)=RATES_LUT(ko3ole,ITEMP)     
    PRR(JL,kc59)=RATES_LUT(kno3ole,ITEMP)
    PRR(JL,kc62)=RATES_LUT(KC62,ITEMP)
    PRR(JL,kc73)=RATES_LUT(KC73,ITEMP)
    PRR(JL,kc76)=RATES_LUT(KC76,ITEMP)
    PRR(JL,kc77)=RATES_LUT(KC77,ITEMP)
    PRR(JL,kc78)=RATES_LUT(KC78,ITEMP)
    ! JEW use rates in cb05 for XO2 reactions  
    PRR(JL,kc79)=RATES_LUT(KC79,ITEMP)      
    PRR(JL,kc80)=RATES_LUT(KC80,ITEMP)
    PRR(JL,kc81)=RATES_LUT(KC81,ITEMP)
    PRR(JL,kc82)=RATES_LUT(KC82,ITEMP)
    PRR(JL,kc83)=RATES_LUT(KC83,ITEMP)
    PRR(JL,kc84)=RATES_LUT(kc84,ITEMP)
    PRR(JL,kc85)=RATES_LUT(kc85,ITEMP)
    ! fraction rjo3d=>OH 
    PRJ(JL,jo3d)=PRJ(JL,jo3d)*PRR(JL,kh2ood)*ZH2OX / &        
      &        ( PRR(JL,kodm)*ZAIRD + PRR(JL,kh2ood)*ZH2OX ) 

    ZRX1=RATES_LUT(kso2oha,ITEMP)*ZAIRD
    ZRX2=RATES_LUT(kso2ohb,ITEMP)
    PRR(JL,kso2oh)=ZRX1/(1._JPRB+ZRX1/ZRX2)*0.6_JPRB**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2))
    !
    ! dmsoha => so2
    ! dmsohb => 0.75 SO2 + 0.25 MSA
    !
    PRR(JL,kdmsoha)=RATES_LUT(kdmsoha,ITEMP)
    PRR(JL,kdmsohb)=RATES_LUT(kdmsohb,ITEMP)*ZO2/ &
      &    (1._JPRB+RATES_LUT(kdmsohc,ITEMP)*ZO2)
    PRR(JL,kdmsno3)=RATES_LUT(kdmsno3,ITEMP)

    !3.0 ammonia chemistry
    PRR(JL,knh3oh)=RATES_LUT(knh3oh,ITEMP)
    PRR(JL,knh2no)=RATES_LUT(knh2no,ITEMP)
    PRR(JL,knh2no2)=RATES_LUT(knh2no2,ITEMP)
    PRR(JL,knh2ho2)=RATES_LUT(knh2ho2,ITEMP)
    PRR(JL,knh2o2)=RATES_LUT(knh2o2,ITEMP)*ZO2
    PRR(JL,knh2o3)=RATES_LUT(knh2o3,ITEMP)  
    !
    ! O3P in molecules cm3
    !
    PRR(JL,ko3po2)=RATES_LUT(ko3po2,itemp)*ZAIRD
    PRR(JL,ko3po3)=RATES_LUT(ko3po3,itemp)
    ! JEW: Reformulated June 2012
    !
    ! Runaway O3 above 50 hPa due to missing stratopsheric chemistry
    ! therefore use pressure as an index 
    !
    ZO3_P=0.
    IF(PRSF1(JL,KL) > 5000_JPRB .and. PRSF1(JL,KL) < 35000_JPRB) ZO3_P=(2*PRJ(JL,jo2)*ZO2)
    !
    !  [O2] not used in the ebi
    !
    PRJ(JL,jo2)=(ZO3_P/(PRR(JL,ko3po2)*ZO2+PRR(JL,ko3po3)*ZO3))*ZO2*PRR(JL,ko3po2)
    PRR(JL,ko3po3)=PRR(JL,ko3po3)*ZO3_P      
    !VH PRJ(JL,jo2)=0._JPRB
    !VH PRR(JL,ko3po3)=0._JPRB      
    !    
    !4.0 additional biogenic reactions     
    PRR(JL,kohhcooh)=4.0e-13
    PRR(JL,kohch3oh)=RATES_LUT(kohch3oh,itemp)
   
    !4.1 additional no3 peroxy reactions
    PRR(JL,kno3ho2)=4.0e-12
    PRR(JL,kno3mo2)=1.2e-12
    PRR(JL,kno3c2o3)=4.0e-12
    PRR(JL,kno3xo2)=2.5e-12 ! Zaveri and Peters
   
    !4.2 additional C2 compounds      
    PRR(JL,kohmcooh)=RATES_LUT(kohmcooh,ITEMP)
    PRR(JL,kohc2h6)=RATES_LUT(kohc2h6,ITEMP)
    PRR(JL,kohethoh)=RATES_LUT(kohethoh,ITEMP)
    PRR(JL,kohc3h8)=RATES_LUT(kohc3h8,ITEMP)
    PRR(JL,ko3c3h6)=RATES_LUT(ko3c3h6,ITEMP)
    PRR(JL,kno3c3h6)=RATES_LUT(kno3c3h6,ITEMP)
    !
    !4.5  TERPENE reactions
    !  
    PRR(JL,kohterp) = RATES_LUT(kohterp,ITEMP)
    PRR(JL,ko3terp) = RATES_LUT(ko3terp,ITEMP)
    PRR(JL,kno3terp)= RATES_LUT(kno3terp,ITEMP)    

    ! s-1 decay time Rn222 to Pb210
    !PRR(JL,krn222)=2.11e-6_JPRB              
    ! polmip value
    PRR(JL,krn222)=2.10e-6_JPRB              

    !
    !4.6  ISPD reactions
    !  
    PRR(JL,kohispd) = (RATES_LUT(kohmvk,ITEMP) +  RATES_LUT(kohmacr,ITEMP))/2.0_JPRB
    PRR(JL,ko3ispd) = (RATES_LUT(ko3mvk,ITEMP) +  RATES_LUT(ko3macr,ITEMP))/2.0_JPRB
    PRR(JL,kno3ispd)= (6.0e-16_JPRB+3.5e-15_JPRB)/2.0_JPRB 

    ! Explicit  IC3H7O2 and HYPROPO2

    PRR(JL,KNOHYPROPO2)=RATES_LUT(KNOHYPROPO2,ITEMP)
    PRR(JL,KHO2HYPROPO2)=RATES_LUT(KHO2HYPROPO2,ITEMP)
    PRR(JL,KNOIC3H7O2)=RATES_LUT(KNOIC3H7O2,ITEMP)
    PRR(JL,KHO2IC3H7O2)=RATES_LUT(KHO2IC3H7O2,ITEMP)

    !4.7 acetone
    PRR(JL,kohacet)=(RATES_LUT(kohaceta,itemp)+RATES_LUT(kohacetb,itemp))

    PRR(JL,kaco2ho2)=1.0e-11_JPRB
    PRR(JL,kaco2mo2)=3.8e-12_JPRB
    PRR(JL,kaco2no)=8.0e-12_JPRB
    PRR(JL,kaco2xo2)=6.8e-14_JPRB ! CB05  peroxy-loss
    PRR(JL,kxo2xo2n)=6.8e-14_JPRB
    PRR(JL,kxo2n)=6.8e-14_JPRB
ENDDO


!5.0 calculate heterogeneous removal constants of n2o5, ho2 and no3
!*   via kt=(r/Dg + 4/vgamma)^{-1} * A [cm2/cm3]
!*   on liquid and ice cloud and aerosol
!*   to be included in gas phase chemistry

DO JL = KIDIA,KFDIA
 
    ZR_CLOUD = 0._JPRB
    ZR_ICE = 0._JPRB
    !* 5.1 Liquid / Ice Cloud uptake

    if(PCLOUD_REFF(JL,KL)>=9.0) ZR_CLOUD = (PCLOUD_REFF(JL,KL)-2.0)/1e4
    if(PCLOUD_REFF(JL,KL)>=6.0  .and. PCLOUD_REFF(JL,KL)<9.0) ZR_CLOUD= (PCLOUD_REFF(JL,KL)-1.0)/1e4
    if(PCLOUD_REFF(JL,KL) < 6.0) ZR_CLOUD = (PCLOUD_REFF(JL,KL)-0.25)/1e4

    ZTEMP=PTP(JL,KL)
    ! air density (kg/m3)
    ZRHO = PRSF1(JL,KL)/(RD*ZTEMP)
! added - is this correct?  
    ZAIRD = 7.24291e16_JPRB*PRSF1(JL,KL)/ZTEMP
    ZSAD_ICE = 0._JPRB

    ! default ice particle radius [cm]
    ZR_ICE=5.E-3_JPRB 
    IF(PIP(JL,KL)>1.0e-10_JPRB .AND. PAP(JL,KL) > 1e-2_JPRB ) THEN
      !  [kg/kg] -> [gr/m3]
      ZM_ICE=PIP(JL,KL)*ZRHO * 1e3 / PAP(JL,KL)
 
      ZSAD_ICE=1.0e-4_JPRB*ZM_ICE**0.9_JPRB

      ! calculate the ZR_ICE using the relationship of Fu (1996)
      ZR_ICE=(0.8179_JPRB)*((ZM_ICE*1e-6_JPRB)/ZSAD_ICE)
  
      ! Maximize radius...
      ZR_ICE = MIN(ZR_ICE,1._JPRB)

      ! the value adopted in von Kuhlmann and Lawrence is too low
      ZSAD_ICE=10_JPRB*ZSAD_ICE
    ENDIF


    ! kg/kg -> g/cm^3
    ZM_CLD = 0._JPRB
    IF (PAP(JL,KL) > 1e-2_JPRB)  ZM_CLD=PLP(JL,KL)*ZRHO * 1e-3 / PAP(JL,KL)

    ! cloud SAD  [cm^2/cm^3] in cloudy part only
    ZSAD_CLOUD=3.0_JPRB * ZM_CLD / ( ZRHO_H2O * ZR_CLOUD ) 

    ! The surface area density for ice particles in now linked to
    ! the IWC by the parameterization of Heymsfield and McFarquar (1996)
    ! and the effective radii from Fu (1996)
    ZDG=0.1e5_JPRB/PRSF1(JL,KL)     !simple approximation for diffusion coeff. [cm2/s]
    ZG_N2O5_L = 2.7E-5_JPRB*EXP(1800._JPRB/ZTEMP)
    ZC_Thermal_N2O5 = SQRT (8*1.38E-23 *ZTEMP /(RPI* ZM_N2O5 ) )  * 1e2 ! m/s -> cm/sec
    ZC_Thermal_HO2  = SQRT (8*1.38E-23 *ZTEMP /(RPI* ZM_HO2  ) )  * 1e2 ! m/s -> cm/sec
    ZKT_LIQ_N2O5 =1._JPRB/(ZR_CLOUD/ZDG  + 4._JPRB/(ZC_Thermal_N2O5*ZG_N2O5_L))
    Zkt_ice_N2O5 =1._JPRB/(ZR_ICE/ZDG    + 4._JPRB/(ZC_Thermal_N2O5* G_N2O5_I))
    
    ! Scaling factor accounting for subgrid-scale mixing within time step.
    ! ZSGS_MIX=0 if CC=0, and 1 if CC=1; ZSGS_MIX is lower than CC for 0<CC<1 ,reducing the effective reaction rate

    ZCC = MIN(0.99_JPRB,PAP(JL,KL))

    ! ZSGS_MIX for HO2: beta= 0.06
    ZSGS_MIX_HO2=ZCC * (1._JPRB - EXP(-0.08_JPRB/(1._JPRB-ZCC)))

    ! Apply different scaling to N2O5: beta = 0.01
    ZSGS_MIX_N2O5=ZCC * (1._JPRB - EXP(-0.01_JPRB/(1._JPRB-ZCC)))

    ! Compute N2O5 reaction on cloud and ice:
    PRR(JL,kn2o5l)=(Zkt_liq_N2O5*ZSAD_CLOUD+Zkt_ice_N2O5*ZSAD_ICE)* ZSGS_MIX_N2O5  ! Apply SGS scaling

    ! Effective Henry's constant for HO2, enhanced by H+
    ZTR=(1.0_JPRB/ZTEMP-1.0_JPRB/298.0_JPRB)
    ZH_HO2=ZHNRYA*EXP(ZHNRYB * ZTR)  
    ZH_EFF=ZH_HO2*(1+ZK_EQ/ZHPL_FIX)
    
    ! Effective reaction rate defining partitioning between HO2(aq) and O2-(aq)
    ZK1 = ZK1A* EXP(ZK1B/ZTEMP)
    ZK2 = ZK2A* EXP(ZK2B/ZTEMP)
    ZNUM  = ZK1 + ZK_EQ/ZHPL_FIX * ZK2
    ZDENOM= ( 1_JPRB +  ZK_EQ / ZHPL_FIX)**2
    ZK_EFF =ZNUM/ZDENOM 
    
    ! Now compute eq. 7 from Thornton et al.
    ZCONC_HO2 = MAX(PHO2(JL) / YCHEM(IHO2)%RMOLMASS *ZAIRD*RMD ,0._JPRB)
    ZNUM = 3. * ZC_THERMAL_HO2 * RNAVO
    ZDENOM = 8000. * (ZH_EFF *8.314E-2*ZTEMP)**2 * ZK_EFF * ZCONC_HO2 *ZR_CLOUD
    ZG_HO2_L=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
    ZG_HO2_L=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2_L))

    ! Apply HO2 uptake on cloud & ice?
    !VH IF (KCHEM_HET >= 2_JPIM) THEN
      ZKT_LIQ_HO2=1._JPRB/(ZR_CLOUD/ZDG+4._JPRB/(ZC_THERMAL_HO2*ZG_HO2_L))
      Zkt_ice_ho2=1._JPRB/((ZR_ICE/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*g_ho2_i)))
      PRR(JL,kho2l)=(Zkt_liq_ho2*ZSAD_CLOUD+Zkt_ice_ho2*ZSAD_ICE) * ZSGS_MIX_HO2
    !VH ELSE
    !VH  PRR(JL,kho2l)=0._JPRB !cloud
    !VH ENDIF
    ! export cloud surface area
    PSAD_CLD(JL,KL)=ZSAD_CLOUD
    ! export ice SAD...
    PSAD_ICE(JL,KL)=ZSAD_ICE

    !* 5.2 uptake on aerosol

    PRR(JL,kn2o5_aer) = 0._JPRB
    PRR(JL,kho2_aer) = 0._JPRB
    PRR(JL,kno3_aer) = 0._JPRB
    ZSAD_AERT=0.
    INBSS=NTYPAER(1)
    INBDU=NTYPAER(1)+NTYPAER(2)
    INBOM=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)
    INBBC=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)
    INBSU=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)
    INBST=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(7)

    ! relative humidity
    ZTR = 1._JPRB - 373.15/ZTEMP
    ZWV = EXP((((-.1299_JPRB*ZTR-.6445)*ZTR-1.976_JPRB)*ZTR+13.3185_JPRB)*ZTR)
    ZRH = PQP(JL,KL)*PRSF1(JL,KL)*XMAIR /(XMH2O* 1013.25_JPRB*ZWV)
    ZRH = max(min(ZRH,99.9_JPRB),0.01_JPRB)   !limit rh between 0-100%

    ! Get table index...
    DO JTAB=1,12
      IF (ZRH > RRHTAB(JTAB)) THEN
        IRH = JTAB
      ENDIF
    ENDDO
    
    ! Sea salt...
    IF (NTYPAER(1) /= 0) THEN
      IAERH=1
      DO IAER=1,INBSS
        ! kg/kg -> g/cm^3 ...
        ZM_AER=PAEROP(JL,KL,IAER)*ZRHO * 1e-3

        ! effective wet particle radius
        ZR_EFF=ZR_SS(IAERH) * ZRH_GROWTH_SS(IRH)

        ! Volume fraction dry over full aerosol particle
        ZVFRAC = 1.0 / ZRH_GROWTH_SS(IRH)**3
 
        ! particle density (combination of dry aerosol + water)
        ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_SS 

        !aerosol SAD (cm^2/cm^3)
        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 

        ! accumulate total SAD
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

        ZKTNO3_AER=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
        PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER

        ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_SS)))
        PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER

        ! Apply HO2 uptake on aerosol?
        !VH IF (KCHEM_HET >= 1_JPIM) THEN
          ! Loukhovitskaya, PCCP 2009
          !VH Zg_ho2_SS=3.1E-9_JPRB*exp(3990._JPRB/ZTEMP)
          !VH ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_ho2_ss)))
          ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*0.06_JPRB)))
          PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
        !VH ENDIF
        IAERH=IAERH+1
      ENDDO
    ENDIF
    ! Dust... (independent to RH)
    IF (NTYPAER(2) /= 0) THEN
      IAERH=1
      DO IAER=INBSS+1,INBDU
        ! kg/kg -> g/cm^3 ...
        ZM_AER=PAEROP(JL,KL,IAER)*ZRHO * 1e-3
        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_DD * ZR_DD(IAERH) ) 
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER 
        ! Only assume aged (hydrophilic ?) dust aerosol
        ! will contain some water, 
        ! and will contribute to uptake of HO2.
        ! Assume aging scales with relative humidity.
        ! apply Pozzoli et al. assumption
        !Zg_N2O5_DD = 6.75E-4*ZRH-1.725E-2
        !Zg_N2O5_DD = MAX(0.003_JPRB,MIN(0.03_JPRB,Zg_N2O5_DD))
        !ZKT_AER_N2O5=1._JPRB/((ZR_DD(IAERH)/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_DD)))
        
        ZKT_AER_N2O5=1._JPRB/((ZR_DD(IAERH)/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_DD)))
        PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER
 
        ! Bedjanian et al., ACPD 2013, suggest an inverse dependency on RH...
        ! with lower uptake with higher RH. This is not accounted for here.
        !VH IF (KCHEM_HET >= 1_JPIM) THEN
          ZKT_AER_HO2=1._JPRB/((ZR_DD(IAERH)/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2_DD)))
          PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
        !VH ENDIF
        ! only NO3 uptake on potentially wet dust aerosol
        IF (ZRH > 50._JPRB) THEN 
           ZKTNO3_AER=1._JPRB/((ZR_DD(IAERH)/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
          PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER
        ENDIF
        IAERH=IAERH+1
      ENDDO
    ENDIF
    ! Particulate Organic Matter... (only hydrophylic...)
    IF (NTYPAER(3) /= 0) THEN
      IAERH=1
      DO IAER=INBDU+1,INBDU+1
        ! kg/kg -> g/cm^3 ...
        ZM_AER=PAEROP(JL,KL,IAER)*ZRHO * 1e-3
        ! Volume fraction dry over full aerosol particle
        ZR_EFF=ZR_OM * ZRH_GROWTH_OM(IRH)
        ZVFRAC = 1.0 / ZRH_GROWTH_OM(IRH)**3
        ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_OM 

        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF) 
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

        ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_OM)))
        PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER

        ZKTNO3_AER=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
        PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER
        !VH IF (KCHEM_HET >= 1_JPIM) THEN
          ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2)))
          PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
        !VH ENDIF
       IAERH=IAERH+1
      ENDDO
    ENDIF
    ! Black Carbon... (only hydrophylic...)
    IF (NTYPAER(4) /= 0) THEN
      IAERH=1
      DO IAER=INBOM+1,INBOM+1
        ! kg/kg -> g/cm^3 ...
        ZM_AER=PAEROP(JL,KL,IAER)*ZRHO * 1e-3

        ! Volume fraction dry over full aerosol particle
        ZR_EFF=ZR_BC * ZRH_GROWTH_BC(IRH)
        ZVFRAC = 1.0 / ZRH_GROWTH_BC(IRH)**3
        ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_BC 

        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF) 
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER 
        ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_BC)))

        !Pozzoli et al., 2008
        ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*0.005)))
        ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2)))
        PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER
        !VH IF (KCHEM_HET >= 1_JPIM) THEN
          !VH IF (KCHEM_HET >= 3_JPIM) THEN
            ! Apply high HO2 uptake coefficient for anthropogenic HO2
          !VH  ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2_high)))
          !VH ELSE
            ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2)))
          !VH ENDIF
          PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
        !VH ENDIF

        ZKTNO3_AER=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
        PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER

        IAERH=IAERH+1
      ENDDO
    ENDIF

    ! SO4...
    IF (NTYPAER(5) /= 0) THEN
      ISSO4=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
      ! kg/kg -> g/cm^3 
      ZM_AER=PAEROP(JL,KL,ISSO4)*ZRHO * 1e-3

      ! Volume fraction dry over full aerosol particle
      ZR_EFF=ZR_SO4 * ZRH_GROWTH_SO4(IRH)
      ZVFRAC = 1.0/ ZRH_GROWTH_SO4(IRH)**3
      ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_SO4 
      !ZSAD_AER: Units: (cm^2/cm^3)

      ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
      ZSAD_AERT=ZSAD_AERT+ZSAD_AER
      ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_SO4)))

      !Pozzoli et al.,2008  / Liao & Seinfeld, JGR 2005
      ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_Liao)))
      PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER
      !VH IF (KCHEM_HET >= 1_JPIM) THEN
        !VH IF (KCHEM_HET >= 3_JPIM) THEN
          ! Apply high HO2 uptake coefficient for anthropogenic HO2
        !VH  ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2_high)))
        !VH ELSE
      ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2)))
        !VH ENDIF
      PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
      !VH ENDIF

      ZKTNO3_AER=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
      PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER
    ENDIF

    IF (NACTAERO == 0) THEN
      !include chemical SO4 for heterogeneous reactions, as well as NO3 and NH4:
      ! kg/kg -> g/cm^3 
      ZM_AER=(PSO4(JL)+PNO3_A(JL)+PNH4(JL))*ZRHO * 1e-3
    ELSE
      ! only additionally NO3_A and NH4 aerosol... treat similar to SO4
      ! kg/kg -> g/cm^3 
      ZM_AER=(PNO3_A(JL)+PNH4(JL))*ZRHO * 1e-3
    ENDIF

    ! Volume fraction dry over full aerosol particle. Assume similar to SO4...
    ZR_EFF=ZR_NO3_A * ZRH_GROWTH_SO4(IRH)
    ZVFRAC = 1.0/ ZRH_GROWTH_SO4(IRH)**3
    ZRHO_P = ZRHO_H2O*(1.0-ZVFRAC) + ZVFRAC*ZRHO_SO4 

    ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
    ZSAD_AERT=ZSAD_AERT+ZSAD_AER
    
    ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_N2O5*g_n2o5_SO4)))

    ! Apply pozzoli et al. 2008:
    ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_Liao)))
    PRR(JL,kn2o5_aer) = PRR(JL,kn2o5_aer) + ZKT_AER_N2O5*ZSAD_AER
    !VH IF (KCHEM_HET >= 1_JPIM) THEN
      !VH IF (KCHEM_HET >= 3_JPIM) THEN
        ! Apply high HO2 uptake coefficient for anthropogenic HO2
      !VH   ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2_high)))
      !VH ELSE
    ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_Thermal_HO2*g_ho2)))
      !VH ENDIF
    PRR(JL,kho2_aer) = PRR(JL,kho2_aer) + ZKT_AER_HO2*ZSAD_AER
    !VH ENDIF

    ZKTNO3_AER=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0e4_JPRB*g_no3)))
    PRR(JL,kno3_aer) = PRR(JL,kno3_aer) + ZKTNO3_AER*ZSAD_AER
   
    ! Output total aerosol SAD...
    PSAD_AER(JL,KL)=ZSAD_AERT

    ! obsolete...
    PRR(JL,kn2o5aq)=0._JPRB
    PRR(JL,knh3so4)=0._JPRB
    !
ENDDO


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_CALRATES',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_CALRATES

