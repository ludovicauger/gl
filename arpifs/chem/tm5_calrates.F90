SUBROUTINE TM5_CALRATES(KIDIA, KFDIA, KLON, KL, KLEV, PTP, PRSF1, &
     & PQP, PAP, PIP, PLP, PRJ, PCLOUD_REFF, PO3, PRR)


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
! PQP     (KLON,KLEV)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON,KLEV)         :  TEMPERATURE                  (K)
! PAP     (KLON,KLEV)         :  CLOUD FRACTION               0..1  
! PIP     (KLON,KLEV)         :  ICWC                         (kg/kg)
! PLP     (KLON,KLEV)         :  LCWC                         (kg/kg)
! PRSF1(KLON,KLEV)             : FULL-LEVEL PRESSURE          (Pa)

! PRJ  (KLON,NPHOTO)     : photolysis rates
!
!
! OUTPUTS:
! -------
! PRR  (KLON,NREAC)      : reaction rates
! PRJ  (KLON,NPHOTO)     : photolysis rates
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



USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOMCST   , ONLY : RPI  , RMD 
USE TM5_CHEM_MODULE , ONLY : IO3,  &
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
 & RATES_LUT, NTLOW, NTEMP, &
 & XMH2O, XMAIR, NREAC
USE TM5_PHOTOLYSIS_NEW, ONLY : NPHOTO, JO2, JO3D

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KL, KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(IN)    :: PQP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PIP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PLP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCLOUD_REFF(KLON,KLEV)    
REAL(KIND=JPRB),INTENT(IN)    :: PO3(KLON,KLEV)

REAL(KIND=JPRB),INTENT(INOUT)   :: PRJ(KLON,NPHOTO)    
REAL(KIND=JPRB),INTENT(OUT)     :: PRR(KLON,NREAC)    

! * LOCAL 

! * cloud chemistry of n2o5
REAL(KIND=JPRB)               :: ZDG, ZKT_LIQ, ZKT_ICE
REAL(KIND=JPRB), PARAMETER    :: ZR_LIQ=8.e-4  ! cm
REAL(KIND=JPRB)               :: ZR_ICE        ! cm
REAL(KIND=JPRB), PARAMETER    :: ZR_CLOUD = 8e-4_JPRB !cm
REAL(KIND=JPRB), PARAMETER    :: g_n2o5_i=0.02_JPRB, g_n2o5_l=0.02_JPRB
! * sphere_vol calculated as:(4/3)*pi*r_cloud**3 :
REAL(KIND=JPRB)               :: ZSPHERE_VOL, ZCL_RADIUS
REAL(KIND=JPRB)               :: Zreff_fu,Zsad,Zsad_cloud,Zno_cloud,ZLWC,ZIWC


! * help variables
INTEGER (KIND=JPIM)  :: ITEMP
REAL(KIND=JPRB)      :: ZTEMP, ZRX1, ZRX2, ZRX3
REAL(KIND=JPRB)      :: ZH2OX, ZAIRD, ZO2, ZO3, ZO3_P

REAL(KIND=JPRB),dimension(KLON)  ::ZHET_N2O5
REAL(KIND=JPRB),dimension(KLON)  ::ZHET_NH3


REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "abor1.intfb.h"

ASSOCIATE(YCHEM=>YGFL%YCHEM)
IF (LHOOK) CALL DR_HOOK('TM5_CALRATES',0,ZHOOK_HANDLE )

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

    ZO3 = MAX(PO3(JL,KL) / YCHEM(IO3)%RMOLMASS *ZAIRD*RMD ,0._JPRB)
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
    ZRX1=RATES_LUT(KC47A,ITEMP)*ZAIRD*0.7808_JPRB
    ZRX2=RATES_LUT(KC47B,ITEMP)
    PRR(JL,kc47)=ZRX1/(1._JPRB+ZRX1/ZRX2)*0.3_JPRB**(1._JPRB/(1._JPRB+LOG10(ZRX1/ZRX2)**2_JPIM))
    ZRX1=RATES_LUT(KC48A,ITEMP)*ZAIRD*0.7808_JPRB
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

    PRR(JL,kaco2ho2)=1.0e-11
    PRR(JL,kaco2mo2)=3.8e-12
    PRR(JL,kaco2no)=8.0e-12
    PRR(JL,kaco2xo2)=6.8e-14 ! CB05  peroxy-loss
    PRR(JL,kxo2xo2n)=6.8e-14
    PRR(JL,kxo2n)=6.8e-14


ENDDO


!5.0 calculate heterogeneous removal constants of n2o5

CALL CALCHETNEW2(KIDIA, KFDIA,KLON,PRSF1(:,KL),ZHET_N2O5,1_JPIM) !n2o5
CALL CALCHETNEW2(KIDIA, KFDIA,KLON,PRSF1(:,KL),ZHET_NH3,2_JPIM) !nh3

!*  heterogeneous reaction of N2O5 and H2O -> 2 HNO3 on cloud and aerosol
!*  included in gas phase chemistry
DO JL = KIDIA,KFDIA
 
    if(PCLOUD_REFF(JL,KL)>=9.0) ZCL_RADIUS = (PCLOUD_REFF(JL,KL)-2.0)/1e4
    if(PCLOUD_REFF(JL,KL)>=6.0  .and. PCLOUD_REFF(JL,KL)<9.0) ZCL_RADIUS= (PCLOUD_REFF(JL,KL)-1.0)/1e4
    if(PCLOUD_REFF(JL,KL) < 6.0) ZCL_RADIUS = (PCLOUD_REFF(JL,KL)-0.25)/1e4
    ZSPHERE_VOL = (4/3)*RPI*ZCL_RADIUS**3 

    Zsad_cloud = 0._JPRB
    zsad = 0._JPRB
    zno_cloud = 0._JPRB
    Zaird = 7.24291e16_JPRB*PRSF1(JL,KL)/ZTEMP
! naj is this correct 
    Zreff_Fu=0.0_JPRB
    IF(PIP(JL,KL)>1.0e-10_JPRB) THEN
      !original: ZIWC=PIP(JL,KL)*1e3_JPRB*Zaird*xmair*1e-3_JPRB*1e6_JPRB/ZNavog
      !Filling in the constants lead to:
      ZIWC=PIP(JL,KL)*Zaird*4.807E-17_JPRB
      
      Zsad=1.0e-4_JPRB*ZIWC**0.9_JPRB
      ! calculate the r_eff using the relationship of Fu (1996)
      !
      !original: Zreff_Fu=(1.73205_JPRB/(3_JPRB*0.917_JPRB))*((ZIWC/1e6_JPRB)/Zsad)
      !filling in the constants leads to:
      Zreff_Fu=(0.666_JPRB)*((ZIWC/1e6_JPRB)/Zsad)
      ! the value adopted in von Kuhlmann and Lawrence is too low
      Zsad=10_JPRB*Zsad
    ENDIF
    IF(PLP(JL,KL)>1.0e-10_JPRB .AND. PAP(JL,KL)>0.01_JPRB .and. ZSPHERE_VOL>0._JPRB) THEN
      !original: ZLWC=PLP(JL,KL)*1e3_JPRB*Zaird*xmair*1e-3/ZNavog
      !filled in the constants leads to:
      ZLWC=PLP(JL,KL)*Zaird*4.807e-23_JPRB
      Zno_cloud=ZLWC/ZSPHERE_VOL
      Zsad_cloud=4_JPRB*RPI*ZCL_RADIUS*ZR_CLOUD*Zno_cloud
    ENDIF
    ! JEW: The surface area density for ice particles in now linked to
    ! the IWC by the parameterization of Heymsfield and McFarquar (1996)
    ! and the effective radii from Fu (1996)
    !
    ! JEW: we return to the original formulation in dentener and crutzen
    ! of : kt=(r/Dg + 4/vgamma)-1 * A(cm2/cm3)
    ZR_ICE=Zreff_Fu
    ZDG=0.1e5_JPRB/PRSF1(JL,KL)     !simple approximation for diffusion coeff. [cm2/s]
    ZKT_LIQ=1._JPRB/(ZCL_RADIUS/ZDG+4._JPRB/(2.4e4_JPRB*g_n2o5_l))

    Zkt_ice=0._JPRB
    IF(ZR_ICE==0._JPRB) ZR_ICE=5e-3_JPRB ! adopt the default in the 1st 6 hours
    Zkt_ice=1._JPRB/((ZR_ICE/ZDG)+(4._JPRB/(2.4e4_JPRB*g_n2o5_i)))
    PRR(JL,kn2o5l)=(Zkt_liq*Zsad_cloud+Zkt_ice*Zsad)     !cloud
    IF(Zsad==0._JPRB .AND. Zsad_cloud==0._JPRB) PRR(JL,kn2o5l)=0._JPRB !cloud


    !
    ! kt= (r2/3Dg + 4*r/3vgamma)^-1
    ! ice   r=50 micrometer gamma = 0.01 
    ! water r=10 micrometer  gamma = 0.05
    ! v is 4e5 cm/s and Dg is 0.1 cm2/s at standard press
    ! airp=PRSF1(JL,KL)
    !VH  ZDG=0.1e5_JPRB/PRSF1(JL,KL)     !simple approximation for diffusion coeff. [cm2/s]
    !VH  ZKT_LIQ=1._JPRB/(r_liq*r_liq/3._JPRB/ZDG+4._JPRB*r_liq/3._JPRB/4.0e5_JPRB/g_n2o5_l)
    !VH  ZKT_ICE=1._JPRB/(r_ice*r_ice/3._JPRB/ZDG+4._JPRB*r_ice/3._JPRB/4.0e5_JPRB/g_n2o5_i)
    !VH  PRR(JL,kn2o5l)=(ZKT_LIQ*PYE(JL,ILWC)+ZKT_ICE*PYE(JL,IIWC))       ! cloud
    ! PRR(JL,kn2o5l)=0._JPRB
    !
    ! kn2o5aq and nh3so4 can be done implicitly, 
    ! it has occurred that these rates have
    ! become negative over antarctica (aug 1993), 
    ! therefore put minimum value of 0. (AJ jul1999)
    !
    PRR(JL,kn2o5aq)=max(0._JPRB,ZHET_N2O5(JL))/(1.0e-9_JPRB*ZAIRD)
    ! PRR(JL,kn2o5aq)=0._JPRB
    !
    ! knh3so4 is uptake coefficient on H2SO4. 
    ! 1 uptake of NH3 consumes 1 acid molecule.  
    ! 
    PRR(JL,knh3so4)=max(0._JPRB,ZHET_NH3(JL))/(1.0e-9_JPRB*ZAIRD)
    !  PRR(JL,knh3so4)=0._JPRB
    !
ENDDO

IF (LHOOK) CALL DR_HOOK('TM5_CALRATES',1,ZHOOK_HANDLE )
END ASSOCIATE
END SUBROUTINE TM5_CALRATES




SUBROUTINE CALCHETNEW2(KIDIA, KFDIA,KLON,PRSF11,PHET,KCOMP)

!**   DESCRIPTION 
!     -------------
!      calculate heterogeneous removal constants for specified species
!      on sulfate aerosol as function of concentration, 
!      relative humidity and pressure
!    
!**    INTERFACE
!      ---------
!      *CALCHETNEW2* IS CALLED FROM TM5_CALRATES
!
!**    INPUTS:
!      ------
!
! KIDIA               :  Start of Array  
! KFDIA               :  End  of Array 
! KLON                :  Length of Arrays 
! PHET                : heterogeneous removal constant [s-1/ppbv]
! KCOMP               : (1,2)      compound (N2O5, NH3)
! PRSF1(KLON,KLEV)    : FULL-LEVEL PRESSURE          (Pa)
!     
!
! method
! ------
! Use Whitby sulfate distribution, and Fuchs' rate expression
! to integrate rate coefficient on aerosol distribution
! 1 particle (unity)/cm3, radius and log(sigma) measurements from Whitby
! the radius is assumed to be 'dry radius
! We take aerosol size from Whitby accumulation mode (1978)
! Numbermean radius: 0.034um, sigma=2, 1 (unity) particles cm-3
! Molecular weight NH4HSO4 115 g/mol
! aerosol density of dry NH4HSO4 1.8 E3 kg/m3= 1.8 gcm-3
! temperature is not a determining factor is implicitly accounted for
! as a function of pressure.
! temperature is assumed to follow an adiabatic lapse rate:
! (T2/T1)=(P2/P1)^{(g-1)/g} function of pressure with g=Cp/Cv=ca. 1.40
! 
! 
!     reference
!     ---------
!     Dentener (1993) Ph.D. thesis
!     AUTHOR.
!     -------
!     Vincent Huijnen
!     TM5 - community
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 2009-07-22
!        Code cleaned : 2011-10-25
!        Code cleaned : 2013-08-23 
!           use of PYE and variable irinc removed. 
!           routine is in fact obsolete, and should be removed

USE PARKIND1 , ONLY : JPIM ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE TM5_CHEM_MODULE, only : HETREM, NR_INTERVAL, NP_INTERVAL, RRA

IMPLICIT NONE
!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM), INTENT(IN):: KIDIA, KFDIA, KLON
REAL(KIND=JPRB),INTENT(IN)    :: PRSF11(KLON)
REAL(KIND=JPRB),INTENT(OUT)   :: PHET(KLON)   ! result (time scale)
INTEGER(KIND=JPIM), INTENT(IN):: KCOMP
!
!*       0.5   LOCAL VARIABLES
!              ---------------

REAL(KIND=JPRB)    :: ZPRES,ZPX,ZHX,ZHP1,ZHP2
INTEGER(KIND=JPIM) :: JL,INP1,INP2,JR, INR1, INR2
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
ASSOCIATE(YCHEM=>YGFL%YCHEM)
IF (LHOOK) CALL DR_HOOK('CALCHETNEW2',0,ZHOOK_HANDLE )

DO JL=KIDIA,KFDIA
  ZPRES = PRSF11(JL)
  INP1=min(NP_INTERVAL,1_JPIM+nint(10._JPRB-ZPRES/10000._JPRB))
  INP1=max(1_JPIM,INP1)
  INP2=min(NP_INTERVAL,INP1+1_JPIM)
  INR1=1_JPIM
  DO JR=1_JPIM,NR_INTERVAL
    !obsolete IF(PYE(JL,IRINC) >= RRA(JR)) INR1=JR  ! lower bound of rinc array
    IF(1.0_JPRB >= RRA(JR)) INR1=JR  ! lower bound of rinc array
  ENDDO
  INR2=MIN(INR1+1_JPIM,NR_INTERVAL)  ! upper bound of rinc
  
  ! limit ZPX between 0 and 1. This statement should be made more efficient. 
  ! in fact, the whole routine may be simplified...
  ZPX=min(1.0_JPRB,max(0.0_JPRB, ((NP_INTERVAL-INP1)*10000._JPRB-ZPRES)/10000._JPRB))
  ZHX=1._JPRB
  ! obsolete if (INR1 /= INR2) ZHX=(PYE(JL,IRINC)-RRA(INR1))/(RRA(INR2)-RRA(INR1))
  IF (INR1 /= INR2) ZHX=(1.0_JPRB-RRA(INR1))/(RRA(INR2)-RRA(INR1))

  ZHP1=ZPX*HETREM(INR1,INP2,KCOMP)+(1._JPRB-ZPX)*HETREM(INR1,INP1,KCOMP)
  ZHP2=ZPX*HETREM(INR2,INP2,KCOMP)+(1._JPRB-ZPX)*HETREM(INR2,INP1,KCOMP)
  PHET(JL)=ZHX*ZHP2+(1._JPRB-ZHX)*ZHP1
ENDDO


IF (LHOOK) CALL DR_HOOK('CALCHETNEW2',1,ZHOOK_HANDLE )
END ASSOCIATE
END SUBROUTINE CALCHETNEW2



