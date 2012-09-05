SUBROUTINE TM5_PHOTOLYSIS_RATES(KIDIA, KFDIA, KLON, KLEV, PPCO3, PT, PCSZA, PALB, PCC, PTAUC, PTCTAUC,  & 
   &           PRJ, PRSF1, PRS1_KLEV)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   The evaluation of photolysis rates
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_photolysis_rates* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV :  NMBER OF LEVELS         (INPUT)
! PPCO3 :  ozone overhead column (units kg/m2?)
! PT    :  FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)
! PCSZA(KLON)  : COS of Solar Zenit Angle
! PALB(KLON)    :  albedo               
!! PCC(KLON)     : CLOUD COVER ABOVE 
! PCC(KLON)     : column max MAX CLOUD COVER 
! PTAUC   :  optical thickness clouds above level
! TTCTAUC :  cloud optical thickness above surface
! PRSF1    :  HALF-LEVEL PRESSURE           (Pa)
! PRS1_KLEV    :  surface pressure LEVEL    (Pa)
!
!
! OUTPUTS:
! -------
! PRJ  (KLON,KLEV,NPHOTO)     : photolysis rates
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        ECMWF-example routine taken from GRG_JNO2_CLOUD (Antje Dethof)
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-21


USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI
USE TM5_CHEM_MODULE, ONLY : NPHOTO, jo3d, jno2, jh2o2, jhno3, jhno4, jn2o5, jach2o, &
 & jbch2o, jmepe, jano3, jbno3, jpan, jorgn, j45, j74, jrooh, jethooh, jispd
USE TM5_PHOTOLYSIS_MIX , ONLY : TAUA1, TAUB1,A1_N2O5, B1_N2O5, A1_H2O2, B1_H2O2, &
 & A1_HNO3, B1_HNO3, A1_HNO4,B1_HNO4, A1_CH3OOH, B1_CH3OOH, A1_PAN, B1_PAN, &
 & IFIL, TAUA2, TAUB2, TAUA3,TAUB3,C4_TAU,C5_TAU,C7_TAU, A2_O1D, B2_O1D, &
 & A3_O1D,B3_O1D, C4_O1D,C5_O1D, TJ_O1D, A2_NO2, B2_NO2, A3_NO2, B3_NO2, &
 & C4_NO2,C5_NO2,C6_NO2,TJ_NO2, A2_H2O2, B2_H2O2, A3_H2O2,B3_H2O2, C4_H2O2,C5_H2O2,C6_H2O2, &
 & TJ_H2O2, A2_HNO3,B2_HNO3,A3_HNO3,B3_HNO3, C4_HNO3,C5_HNO3,C6_HNO3,TJ_HNO3,A2_HNO4, &
 & B2_HNO4,A3_HNO4, B3_HNO4, C4_HNO4,C5_HNO4, A2_N2O5, B2_N2O5, A3_N2O5, B3_N2O5, &
 & C4_N2O5, C5_N2O5, C6_N2O5, TJ_N2O5, A3_COH2, B3_COH2, C4_COH2,C5_COH2, C6_COH2, TJ_COH2, &
 & A3_CHOH, B3_CHOH, C4_CHOH, C5_CHOH, C6_CHOH, TJ_CHOH, &
 & A2_CH3OOH, B2_CH3OOH, A3_CH3OOH, B3_CH3OOH, C4_CH3OOH, C5_CH3OOH, C6_CH3OOH, &
 & C6_NO2O, C7_NO2O, TJ_NO2O, &
 & C7_NOO2, TJ_NOO2, A2_PAN, B2_PAN, A3_PAN, B3_PAN, C4_PAN, C5_PAN, C6_PAN, TJ_PAN, &
 & A2_CH3ONO2, B2_CH3ONO2, A3_CH3ONO2, B3_CH3ONO2, C4_CH3ONO2, C5_CH3ONO2, A2_CH3CHO, &
 & B2_CH3CHO, A3_CH3CHO, B3_CH3CHO, C4_CH3CHO, C5_CH3CHO, TP_CH3CHO
 

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PPCO3(KLON,KLEV),PT(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON),PALB(KLON),PCC(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PTAUC(KLON,KLEV),PTCTAUC(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1_KLEV(KLON)
REAL(KIND=JPRB),INTENT(OUT)   :: PRJ(KLON,KLEV,NPHOTO)    

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!REAL(KIND=JPRB) :: zPS(KLON)         ! surface pressure (for now I just take: PMID(KLEV)
INTEGER(KIND=JPIM),PARAMETER :: inbands=7
REAL(KIND=JPRB), PARAMETER   :: ztodu = 3.767e-17    ! O3 from molecules/cm2 --> du
REAL(KIND=JPRB), PARAMETER   :: zto_m = 3.767e-22  !from #/cm2 --> m (for o2)

!antje REAL(KIND=JPRB), PARAMETER   :: todu = 47296 ! O3 from kg/m2 --> du
REAL(KIND=JPRB), PARAMETER   :: ztomol = 1.255e+21   ! O3 from kg/m2 --> mol/cm2
REAL(KIND=JPRB), PARAMETER   :: zf0(inbands) = &    ! f0: bruhl wavelength works with fintwb.data
 &   (/73.44,4.977,16.13,8.017,27.9,19.00,48.12/)
REAL(KIND=JPRB), PARAMETER :: zcrs_o3(inbands) = &
 &   (/3.6448e-19,1.7115e-18,2.8218e-19,1.1091e-19, &
 &     2.8145e-20,1.9000e-23,4.5500e-21/)
  ! crs_o2: cross-section o2 205 nm
REAL(KIND=JPRB), PARAMETER  :: zcrs_o2= 7.63e-24

REAL(KIND=JPRB), PARAMETER :: zfe(inbands) = &
 &   (/2.20560e+12,2.22730e+14,7.52530e+13,1.01010e+14, &
 &     1.19010e+14,1.07760e+15,2.67400e+15/)
REAL(KIND=JPRB), PARAMETER :: sp   = 6.022e23*1.e-4*0.2095/(28.964*1e-3*9.81)
REAL(KIND=JPRB), PARAMETER :: densref = 1.3e19

INTEGER(KIND=JPIM) :: i1,i2,i3,ind   !indices lookup tables
REAL(KIND=JPRB) :: ZPCO3             !overhead ozone slant column (molecules/cm2)
REAL(KIND=JPRB) :: ZO3COL            !overhead ozone (molecules/cm2)
REAL(KIND=JPRB) :: ZO3TCOL           !overhead total ozone (molecules/cm2)
REAL(KIND=JPRB) :: ZTSCALE, ZTSCALE2, zpscale, zdens
REAL(KIND=JPRB) :: zp2s, zp3s, zp4, zp5
REAL(KIND=JPRB) :: ZCC0,ZCC1,ZCC2
REAL(KIND=JPRB) :: zv3_du, zv3_du1, zv3_du2
REAL(KIND=JPRB) :: zv3s1,zv3s2        ! ozone column variables
REAL(KIND=JPRB) :: zvo2,zvo2s,zv2s_m,zv2s2        ! oxygen column variables
REAL(KIND=JPRB) :: ztau_1,ztau_2,ztau_3,ztau_4,ztau_5, ztau_7                     ! optical depth
REAL(KIND=JPRB) :: zfint_1,zfint_2,zfint_3,zfint_4, zfint_5,zfint_6,zfint_7       ! integrated actinic fluxes
REAL(KIND=JPRB) :: ZSIG_1, ZSIG_2,ZSIG_3,ZSIG_4,ZSIG_5,ZSIG_6, ZSIG_7           ! effective cross-sections
REAL(KIND=JPRB) :: zfact(inbands)                                 ! cloud scaling stuff
REAL(KIND=JPRB) :: ZPRES
REAL(KIND=JPRB) :: ZSOL(KLON)

! * counters
INTEGER(KIND=JPIM) :: JL, JLEV, JPHOTO

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "tm5_fparam.intfb.h"

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('TM5_PHOTOLYSIS_RATES',0,ZHOOK_HANDLE )


!*       1.a   Convert solar elevation to SZA
!DO JL=KSTART,KPROF
!  IF (ZSOL(JL) == RMDI) ZSOL(JL)=45.0_JPRB  !Set missing SOE values to 45 deg
!  ZSOL(JL) = 90._JPRB-PSOL(JL)
!  ZSZA_H(JL)=COS(RPI/180.0_JPRB*(ZSOL(JL)))
!  ZSZA(JL) = MAX(0.01_JPRB,ZSZA_H(JL))
!ENDDO

!*       1.b   Convert cosine SZA to degrees zenith angle
DO JL=KIDIA,KFDIA
  ZSOL(JL)=ACOS(PCSZA(JL))*180.0_JPRB/RPI
ENDDO

!*       2.   COMPUTE RATES (first: JNO2)

DO JLEV=1,KLEV
  DO JL=KIDIA,KFDIA

    IF (PCSZA(JL) > 0.01_JPRB) THEN
!*       2.1   Convert ozone columns to DU
      ZPCO3  = PPCO3(JL,JLEV)*ztomol / PCSZA(JL)   ! o3 overhead slant column (molec/cm2)
      zv3_du = ZPCO3 * ztodu  ! DU

       zvo2= PRSF1(JL,JLEV)*sp  !make oxygen conc. in #/cm3
       zvo2s  = zvo2/ PCSZA(JL)
       zv2s_m = zvo2s*zto_m
!*   interval: 1

      if (zv2s_m >= 500._JPRB) then
         zv2s_m = 500._JPRB
         zv2s2  = 1.3602e+24_JPRB
      else
         zv2s2  = zvo2s
      endif
       
!*       2.2   Interval 1 + 2
      if (zv3_du >= 300._JPRB) then
        zv3_du1 = 300._JPRB
        zv3s1   = 8.161e+18_JPRB
      else
        zv3_du1 = zv3_du
        zv3s1   = ZPCO3 
      endif

!*       2.3   Interval 3 - 7
      if ( zv3_du >= 3000.0_JPRB ) then
        zv3_du2   = 3000.0_JPRB
        zv3s2     = 8.161e+19_JPRB
      else
        zv3_du2   = zv3_du
        zv3s2     = ZPCO3
      endif

!*       2.4   Calculate fact using fparam routine
!              first set clouds to zero and set surface albedo, no clouds
!      ZCC_COL(JL)   = 0._JPRB   ! overhead cloud cover
!      zTAUC(JL,JLEV) = 0._JPRB   ! cloud optical thickness per level
!      zTAUS(JL) = 0._JPRB        ! total cloud optical thickness
!      ZALB(JL) = 0.05_JPRB      ! surface albedo =0.05 for tests

      ZPRES = PRSF1(JL,JLEV)  ! full level pressures
      ZO3COL =PPCO3(JL,JLEV)*ztomol
      ZO3TCOL=PPCO3(JL,KLEV)*ztomol

! calculate fact and include overhead ozone corrections
      CALL TM5_FPARAM(ZO3COL,ZO3TCOL, &
       & PCC(JL),PTAUC(JL,JLEV),PTCTAUC(JL),ZPRES,PRS1_KLEV(JL),PALB(JL), &
       & ZSOL(JL),ZFACT)



!*       2.5   Scaled temperature / pressure
      ZTSCALE = (PT(JL,JLEV)-250.0_JPRB)/250.0_JPRB
      zdens   = 7.24e16*PRSF1(JL,JLEV)/PT(JL,JLEV)
      zpscale = (zdens-densref) / densref

!*       2.6   get indices for lookup-tables
      ind = nint(min(max(1.0_JPRB,(zv3_du-0.5_JPRB)/2.5_JPRB+1.0_JPRB),115.0_JPRB))
      i2  = ifil(ind)
      i1  = i2
      ind = nint(min(max(1.0_JPRB,(zv3_du-5.0_JPRB)/25.0_JPRB+1.0_JPRB),115.0_JPRB))
      i3  = ifil(ind)

!*       2.7   calculate optical depth due to ozone absorbtion
      ztau_1  = taub1(i1,1)+taua1(i1,1)*zv3_du1 + &
       &    (taub1(i1,2)+taua1(i1,2)*zv3_du1) * zv2s_m + &
       &    (taub1(i1,3)+taua1(i1,3)*zv3_du1) * zv2s_m**2 
      ztau_2 = taub2(i2)+taua2(i2)*zv3_du1 
      ztau_3 = taub3(i3)+taua3(i3)*zv3_du2 
      ztau_4 = c4_tau(1) +c4_tau(2)*zv3_du2 + &
       &      c4_tau(3)*zv3_du2**2 + &
       &      c4_tau(4)*zv3_du2**3
      ztau_5 = c5_tau(1)+c5_tau(2)*zv3_du2 + &
       &      c5_tau(3)*zv3_du2**2
      ztau_7  = c7_tau(1)+c7_tau(2)*zv3_du2

!*       2.8   effective actinic fluxes in units quanta/s/cm2

      zfint_1 = exp(-ztau_1+zcrs_o3(1)*zv3s1  &
       &                   +zcrs_o2   *zv2s2)*zf0(1)*zfact(1)*zfe(1) 
      zfint_2 = exp(-ztau_2+zcrs_o3(2)*zv3s1)*zf0(2)*zfact(2)*zfe(2) 
      zfint_3 = exp(-ztau_3+zcrs_o3(3)*zv3s2)*zf0(3)*zfact(3)*zfe(3)
      zfint_4 = exp(-ztau_4+zcrs_o3(4)*zv3s2)*zf0(4)*zfact(4)*zfe(4)
      zfint_5 = exp(-ztau_5+zcrs_o3(5)*zv3s2)*zf0(5)*zfact(5)*zfe(5)
      zfint_6 =                               zf0(6)*zfact(6)*zfe(6)
      zfint_7 = exp(-ztau_7+zcrs_o3(7)*zv3s2)*zf0(7)*zfact(7)*zfe(7)

!*       2.9:   o3 -> o(1d) + o2

      zp2s     = (b2_o1d(i2)+a2_o1d(i2)*zv3_du1)
      zp3s     = (b3_o1d(i3)+a3_o1d(i3)*zv3_du2)
      zp4      = (c4_o1d(1)+c4_o1d(2)*zv3_du2+c4_o1d(3)*zv3_du2*zv3_du2 &
               & + c4_o1d(4)*zv3_du2*zv3_du2*zv3_du2)
      zp5      = (c5_o1d(1)+c5_o1d(2)*zv3_du2+c5_o1d(3)*zv3_du2*zv3_du2 &
               & + c5_o1d(4)*zv3_du2*zv3_du2*zv3_du2)

      ZSIG_2 = (tj_o1d(1,2)+tj_o1d(2,2)*ZTSCALE+tj_o1d(3,2)*ZTSCALE**2+tj_o1d(4,2)*ZTSCALE**3) &
        &   * zp2s
      ZSIG_3 = (tj_o1d(1,3)+tj_o1d(2,3)*ZTSCALE+tj_o1d(3,3)*ZTSCALE**2+tj_o1d(4,3)*ZTSCALE**3) &
         &  * zp3s
      ZSIG_4 = (tj_o1d(1,4)+tj_o1d(2,4)*ZTSCALE+tj_o1d(3,4)*ZTSCALE**2+tj_o1d(4,4)*ZTSCALE**3) &
        &   * zp4
      ZSIG_5 = (tj_o1d(1,5)+tj_o1d(2,5)*ZTSCALE+tj_o1d(3,5)*ZTSCALE**2+tj_o1d(4,5)*ZTSCALE**3) &
        &   * zp5

      PRJ(JL,JLEV,JO3D) =  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 

 
!*       2.10   NO2 photolysis frequency
  
      ZSIG_2 = (tj_no2(1,2)+tj_no2(2,2)*ZTSCALE) * &
       &      (b2_no2(i2)+a2_no2(i2)*zv3_du1)

      ZSIG_3 = (tj_no2(1,3)+tj_no2(2,3)*ZTSCALE) * &
       &      (b3_no2(i3)+a3_no2(i3)*zv3_du2)

      ZSIG_4 = (tj_no2(1,4)+tj_no2(2,4)*ZTSCALE) * &
       &      (c4_no2(1) +c4_no2(2)*zv3_du2+c4_no2(3)*zv3_du2**2)

      ZSIG_5 = (tj_no2(1,5)+tj_no2(2,5)*ZTSCALE) * &
       &      (c5_no2(1) +c5_no2(2)*zv3_du2+c5_no2(3)*zv3_du2**2)

      ZSIG_6 = (tj_no2(1,6)+tj_no2(2,6)*ZTSCALE) * &
       &      (c6_no2(1) +c6_no2(2)*zv3_du2)

      PRJ(JL,JLEV,JNO2) =  ZSIG_2*zfint_2 + &
       &                ZSIG_3*zfint_3 + &
       &                ZSIG_4*zfint_4 + &
       &                ZSIG_5*zfint_5 + &
       &                ZSIG_6*zfint_6 


      !VH - test scaling of NO2 photolysis ... 
      !VH - to be removed again!!!!
      !PRJ(JL,JLEV,JNO2)= PRJ(JL,JLEV,JNO2) * 0.77_JPRB

      !--------------------
      ! h2o2
      !--------------------

      ZSIG_1 = (b1_h2o2(i1,1)+a1_h2o2(i1,1)*zv3_du1) + &
       &      (b1_h2o2(i1,2)+a1_h2o2(i1,2)*zv3_du1)* zv2s_m
      ZSIG_2 = (tj_h2o2(1,2)+tj_h2o2(2,2)*ZTSCALE+tj_h2o2(3,2)*ZTSCALE**2) * &
        &     (b2_h2o2(i2)+a2_h2o2(i2)*zv3_du1)
      ZSIG_3 = (tj_h2o2(1,3)+tj_h2o2(2,3)*ZTSCALE+tj_h2o2(3,3)*ZTSCALE**2) * &
        &     (b3_h2o2(i3)+a3_h2o2(i3)*zv3_du2)
      ZSIG_4 = (tj_h2o2(1,4)+tj_h2o2(2,4)*ZTSCALE+tj_h2o2(3,4)*ZTSCALE**2) * &
        &     (c4_h2o2(1)+c4_h2o2(2)*zv3_du2+c4_h2o2(3)*zv3_du2**2)
      ZSIG_5 = (tj_h2o2(1,5)+tj_h2o2(2,5)*ZTSCALE+tj_h2o2(3,5)*ZTSCALE**2) * &
        &     (c5_h2o2(1)+c5_h2o2(2)*zv3_du2+c5_h2o2(3)*zv3_du2**2)
      ZSIG_6 = (tj_h2o2(1,6)+tj_h2o2(2,6)*ZTSCALE+tj_h2o2(3,6)*ZTSCALE**2) * &
        &     (c6_h2o2(1)+c6_h2o2(2)*zv3_du2)

      PRJ(JL,JLEV,jh2o2) =  ZSIG_1 * zfint_1 &
        &   +  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 

      !--------------------
      ! hno3
      !--------------------

      ZSIG_1 =((b1_hno3(i1,1)+a1_hno3(i1,1)*zv3_du1) + &
        &   (b1_hno3(i1,2)+a1_hno3(i1,2)*zv3_du1)*zv2s_m)* &
        &   (tj_hno3(1,1)+tj_hno3(2,1)*ZTSCALE+tj_hno3(3,1)*ZTSCALE**2+tj_hno3(4,1)*ZTSCALE**3)
      ZSIG_2 = &
        &   (tj_hno3(1,2)+tj_hno3(2,2)*ZTSCALE+tj_hno3(3,2)*ZTSCALE**2+tj_hno3(4,2)*ZTSCALE**3) &
        &   * (b2_hno3(i2)+a2_hno3(i2)*zv3_du1)
      ZSIG_3 = &
        &   (tj_hno3(1,3)+tj_hno3(2,3)*ZTSCALE+tj_hno3(3,3)*ZTSCALE**2+tj_hno3(4,3)*ZTSCALE**3) &
        &   * (b3_hno3(i3)+a3_hno3(i3)*zv3_du2)
      ZSIG_4 = &
        &   (tj_hno3(1,4)+tj_hno3(2,4)*ZTSCALE+tj_hno3(3,4)*ZTSCALE**2+tj_hno3(4,4)*ZTSCALE**3) &
        &   * (c4_hno3(1)+c4_hno3(2)*zv3_du2+c4_hno3(3)*zv3_du2**2)
      ZSIG_5 = &
        &   (tj_hno3(1,5)+tj_hno3(2,5)*ZTSCALE+tj_hno3(3,5)*ZTSCALE**2+tj_hno3(4,5)*ZTSCALE**3) &
        &   * (c5_hno3(1)+c5_hno3(2)*zv3_du2+c5_hno3(3)*zv3_du2**2)
      ZSIG_6 = &
        &   (tj_hno3(1,6)+tj_hno3(2,6)*ZTSCALE+tj_hno3(3,6)*ZTSCALE**2+tj_hno3(4,6)*ZTSCALE**3) &
        &   * (c6_hno3(1)+c6_hno3(2)*zv3_du2)

      PRJ(JL,JLEV,jhno3) =  ZSIG_1 * zfint_1 &
        &   +  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 

      !--------------------
      ! hno4
      !--------------------

      ZSIG_1 = (b1_hno4(i1,1)+a1_hno4(i1,1)* zv3_du1) + &
        &     (b1_hno4(i1,2)+a1_hno4(i1,2)* zv3_du1) *zv2s_m
      ZSIG_2 = (b2_hno4(i2)+ a2_hno4(i2)*zv3_du1)
      ZSIG_3 = (b3_hno4(i3)+ a3_hno4(i3)*zv3_du2)
      ZSIG_4 = (c4_hno4(1)+c4_hno4(2)*zv3_du2+c4_hno4(3)*zv3_du2**2)
      ZSIG_5 = (c5_hno4(1)+c5_hno4(2)*zv3_du2+c5_hno4(3)*zv3_du2**2)

      PRJ(JL,JLEV,jhno4) =  ZSIG_1 * zfint_1 &
        &   +  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5

      !--------------------
      ! n2o5
      !--------------------
      ZTSCALE2 = (max(min(PT(JL,JLEV),300.0_JPRB),225.0_JPRB)-250.0_JPRB)/250.0_JPRB
      ZSIG_1 = (b1_n2o5(i1,1)+a1_n2o5(i1,1)* zv3_du1) + &
        &     (b1_n2o5(i1,2)+a1_n2o5(i1,2)* zv3_du1) *zv2s_m
      ZSIG_2 = (tj_n2o5(1,2)+tj_n2o5(2,2)*ZTSCALE2+tj_n2o5(3,2)*ZTSCALE2**2+ &
         &  tj_n2o5(4,2)*ZTSCALE2**3) * (b2_n2o5(i2)+a2_n2o5(i2)*zv3_du1)
      ZSIG_3 = (tj_n2o5(1,3)+tj_n2o5(2,3)*ZTSCALE2+tj_n2o5(3,3)*ZTSCALE2**2+ &
        &   tj_n2o5(4,3)*ZTSCALE2**3) * (b3_n2o5(i3)+a3_n2o5(i3)*zv3_du2)
      ZSIG_4 = (tj_n2o5(1,4)+tj_n2o5(2,4)*ZTSCALE2+tj_n2o5(3,4)*ZTSCALE2**2+ &
        &   tj_n2o5(4,4)*ZTSCALE2**3) * &
        &   (c4_n2o5(1)+c4_n2o5(2)*zv3_du2+c4_n2o5(3)*zv3_du2**2)
      ZSIG_5 = (tj_n2o5(1,5)+tj_n2o5(2,5)*ZTSCALE2+tj_n2o5(3,5)*ZTSCALE2**2+ &
        &   tj_n2o5(4,5)*ZTSCALE2**3) * &
        &   (c5_n2o5(1)+c5_n2o5(2)*zv3_du2+c5_n2o5(3)*zv3_du2**2)
      ZSIG_6 = (tj_n2o5(1,6)+tj_n2o5(2,6)*ZTSCALE2+tj_n2o5(3,6)*ZTSCALE2**2+ &
        &   tj_n2o5(4,6)*ZTSCALE2**3) * (c6_n2o5(1)+c6_n2o5(2)*zv3_du2)

      PRJ(JL,JLEV,jn2o5) =  ZSIG_1 * zfint_1 &
        &   +  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 

      !--------------------
      ! ch2o -> co + h2
      !--------------------

      ZSIG_3 = (tj_coh2(1,3)+tj_coh2(2,3)*ZTSCALE) * &
        &     (b3_coh2(i3)+a3_coh2(i3)*zv3_du2)
      ZSIG_4 = (c4_coh2(1)+c4_coh2(2)*zv3_du2+c4_coh2(3)*zv3_du2**2+c4_coh2(4)*zv3_du2**3)
      ZSIG_5 = (tj_coh2(1,5)+tj_coh2(2,5)*ZTSCALE) * &
        &     (c5_coh2(1)+c5_coh2(2)*zv3_du2+c5_coh2(3)*zv3_du2**2)
      ZCC0 = (      1.00997_JPRB    -0.398144_JPRB* ZTSCALE    -0.265157_JPRB* ZTSCALE**2)
      ZCC1 = (     0.387158_JPRB    -0.434852_JPRB* ZTSCALE    -0.221940_JPRB* ZTSCALE**2)
      ZCC2 = (   -0.0388784_JPRB +  0.0571797_JPRB* ZTSCALE +  0.0876116_JPRB* ZTSCALE**2)
      ZSIG_6 = (c6_coh2(1)+c6_coh2(2)*zv3_du2)/ (ZCC0+ZCC1*zpscale+ZCC2*zpscale**2)

      PRJ(JL,JLEV,jach2o) =  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 

      !--------------------
      ! ch2o -> cho + h
      !--------------------
      ZSIG_3 = (tj_choh(1,3)+tj_choh(2,3)*ZTSCALE) * &
        &     (b3_choh(i3)+a3_choh(i3)*zv3_du2)
      ZSIG_4 = (c4_choh(1)+c4_choh(2)*zv3_du2+c4_choh(3)*zv3_du2**2+ c4_choh(4)*zv3_du2**3)
      ZSIG_5 = (tj_choh(1,5)+tj_choh(2,5)*ZTSCALE) * &
        &     (c5_choh(1)+c5_choh(2)*zv3_du2+c5_choh(3)*zv3_du2**2)
      ZSIG_6 = (tj_choh(1,6)+tj_choh(2,6)*ZTSCALE) * &
         &    (c6_choh(1)+c6_choh(2)*zv3_du2)

      PRJ(JL,JLEV,jbch2o) =  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 

      !--------------------
      ! ch3ooh --> oh + ch3o
      !--------------------
      ZSIG_1 =(b1_ch3ooh(i1,1)+a1_ch3ooh(i1,1)*zv3_du1) + &
        &    (b1_ch3ooh(i1,2)+a1_ch3ooh(i1,2)*zv3_du1) * zv2s_m
      ZSIG_2 =(b2_ch3ooh(i2)+a2_ch3ooh(i2)*zv3_du1)
      ZSIG_3 =(b3_ch3ooh(i3)+a3_ch3ooh(i3)*zv3_du2)
      ZSIG_4 =(c4_ch3ooh(1)+c4_ch3ooh(2)*zv3_du2+c4_ch3ooh(3)*zv3_du2**2)
      ZSIG_5 =(c5_ch3ooh(1)+c5_ch3ooh(2)*zv3_du2+c5_ch3ooh(3)*zv3_du2**2)
      ZSIG_6 =(c6_ch3ooh(1)+c6_ch3ooh(2)*zv3_du2)

      PRJ(JL,JLEV,jmepe) =  ZSIG_1 * zfint_1 &
        &   +  ZSIG_2 * zfint_2 &
        &   +  ZSIG_3 * zfint_3 &
        &   +  ZSIG_4 * zfint_4 &
        &   +  ZSIG_5 * zfint_5 &
        &   +  ZSIG_6 * zfint_6 


      !--------------------
      ! no3 -> no2 + o
      !--------------------


      ZSIG_6 = (tj_no2o(1,6)+tj_no2o(2,6)*ZTSCALE) * &
        &   (c6_no2o(1)+c6_no2o(2)*zv3_du2)
      ZSIG_7 = (tj_no2o(1,7)+tj_no2o(2,7)*ZTSCALE) * &
        &   (c7_no2o(1)+c7_no2o(2)*zv3_du2)

      PRJ(JL,JLEV,jano3)  = ZSIG_6 * zfint_6 + &
        &   ZSIG_7 * zfint_7 

      !--------------------
      ! no3 -> no + o2
      !--------------------

      ZSIG_7 =(tj_noo2(1,7)+tj_noo2(2,7)*ZTSCALE)* &
        &    (c7_noo2(1)+c7_noo2(2)*zv3_du2)

      PRJ(JL,JLEV,jbno3) = ZSIG_7 * zfint_7 

      ! ---
      ! pan
      ! ---
      ZSIG_1 = (tj_pan(1,1)+tj_pan(2,1)*ZTSCALE+tj_pan(3,1)*ZTSCALE**2+tj_pan(4,1)*ZTSCALE**3)* &
       &    ((b1_pan(i1,1)+a1_pan(i1,1)* zv3_du1) + &
       &     (b1_pan(i1,2)+a1_pan(i1,2)* zv3_du1) *zv2s_m)
      ZSIG_2 = (tj_pan(1,2)+tj_pan(2,2)*ZTSCALE+tj_pan(3,2)*ZTSCALE**2+tj_pan(4,2)*ZTSCALE**3)* &
       &    (b2_pan(i2)+a2_pan(i2)*zv3_du1)
      ZSIG_3 = (tj_pan(1,3)+tj_pan(2,3)*ZTSCALE+tj_pan(3,3)*ZTSCALE**2+tj_pan(4,3)*ZTSCALE**3)* &
       &    (b3_pan(i3)+a3_pan(i3)*zv3_du2)
      ZSIG_4 = (tj_pan(1,4)+tj_pan(2,4)*ZTSCALE+tj_pan(3,4)*ZTSCALE**2+tj_pan(4,4)*ZTSCALE**3)* &
       &    (c4_pan(1)+c4_pan(2)*zv3_du2+c4_pan(3)*zv3_du2**2)
      ZSIG_5 = (tj_pan(1,5)+tj_pan(2,5)*ZTSCALE+tj_pan(3,5)*ZTSCALE**2+tj_pan(4,5)*ZTSCALE**3)* &
       &    (c5_pan(1)+c5_pan(2)*zv3_du2+c5_pan(3)*zv3_du2**2)
      ZSIG_6 = (tj_pan(1,6)+tj_pan(2,6)*ZTSCALE+tj_pan(3,6)*ZTSCALE**2+tj_pan(4,6)*ZTSCALE**3)* &
       &    (c6_pan(1)+c6_pan(2)*zv3_du2)

      PRJ(JL,JLEV,jpan) =  ZSIG_1 * zfint_1 &
       &    +  ZSIG_2 * zfint_2 &
       &    +  ZSIG_3 * zfint_3 &
       &    +  ZSIG_4 * zfint_4 &
       &    +  ZSIG_5 * zfint_5 &
       &    +  ZSIG_6 * zfint_6 

      ! ---
      ! ch3ono2
      ! ---

      ZSIG_2 = (b2_ch3ono2(i2)+a2_ch3ono2(i2)*zv3_du1)
      ZSIG_3 = (b3_ch3ono2(i2)+a3_ch3ono2(i2)*zv3_du2)
      ZSIG_4 = (c4_ch3ono2(1)+ c4_ch3ono2(2)* zv3_du2+ c4_ch3ono2(3)* zv3_du2**2)
      ZSIG_5 = (c5_ch3ono2(1)+ c5_ch3ono2(2)* zv3_du2+ c5_ch3ono2(3)* zv3_du2**2)

      PRJ(JL,JLEV,jorgn) = ZSIG_2 * zfint_2 + &
       &    ZSIG_3 * zfint_3 + &
       &    ZSIG_4 * zfint_4 + &
       &    ZSIG_5 * zfint_5

      ! ---
      ! ch3cho
      ! ---

      ZSIG_2 = (b2_ch3cho(i2)+a2_ch3cho(i2)*zv3_du1)     &
        &   / (tp_ch3cho(1,2)+tp_ch3cho(2,2)*zpscale)
      ZSIG_3 = (b3_ch3cho(i2)+a3_ch3cho(i2)*zv3_du2)     &
        &   / (tp_ch3cho(1,3)+tp_ch3cho(2,3)*zpscale)
      ZSIG_4 = (c4_ch3cho(1)+ c4_ch3cho(2)* zv3_du2+ c4_ch3cho(3)* zv3_du2**2) &
        &   / (tp_ch3cho(1,4)+tp_ch3cho(2,4)*zpscale)
      ZSIG_5 = (c5_ch3cho(1)+ c5_ch3cho(2)* zv3_du2+ c5_ch3cho(3)* zv3_du2**2) &
        &   / (tp_ch3cho(1,5)+tp_ch3cho(2,5)*zpscale)

      PRJ(JL,JLEV,j45) = ZSIG_2 * zfint_2 + &
       &    ZSIG_3 * zfint_3 + &
       &    ZSIG_4 * zfint_4 + &
       &    ZSIG_5 * zfint_5
      ! JEW: don't multiply methyl-nitrate to get organic nitrate anymore ...no basis
      ! JEW : based on the latest absorption co-efficients

      ! JEW : new scaling ratio calcuated using a box model vs explicit JbCH2O
      PRJ(JL,JLEV,j74)     = 5.5_JPRB* PRJ(JL,JLEV,jbch2o)  !methylglyoxal
      PRJ(JL,JLEV,jrooh)   = PRJ(JL,JLEV,jmepe)             !other peroxides...
      PRJ(JL,JLEV,jethooh) = PRJ(JL,JLEV,jmepe)             !other peroxides...
      PRJ(JL,JLEV,jispd)   = 4.5_JPRB* PRJ(JL,JLEV,jn2o5) 


    ELSE

      DO JPHOTO = 1, NPHOTO
        PRJ(JL,JLEV,JPHOTO) = 0.0_JPRB
      ENDDO

    ENDIF

  ENDDO
ENDDO





IF (LHOOK) CALL DR_HOOK('TM5_PHOTOLYSIS_RATES',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_PHOTOLYSIS_RATES

