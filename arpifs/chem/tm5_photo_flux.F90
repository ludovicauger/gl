SUBROUTINE TM5_PHOTO_FLUX(KIDIA, KFDIA, KLON, KLEV, PTP, PCSZA, PALB,   & 
   &          PV3, PRSF1, PRS1,  &
   &          PTAUA_CLD,PTAUS_CLD,PPMCLD,PTAUA_AER,PTAUS_AER,PPMAER,& 
   &          PCC,PGEOH, PRJ )


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   The evaluation of photolysis rates
!
!********************************************************************** 
!                                                                     * 
!     contact:                                                        * 
!                                                                     *
!     Jason Williams                                                  * 
!     Koninklijk Nederlands Meteorologisch instituut (KNMI)           *
!     Postbus 201                                                     *
!     3730 AE De Bilt                                                 *
!     tel +31 (0)30 2206748                                           * 
!     e-mail : williams@knmi.nl                                       *
!                                                                     *
!********************************************************************** 
! purpose:
!
! The calculation of the radiation fields.
!
! method: 
!
! Optical properties (optical thickness,cross sections, quantum yields)
! are calculated for KLEV layers. Radiation fluxes are derived for (0:KLEV)
! levels, including the surface and top of atmosphere. Thus, level l overlays layer l.
! Photolysis rates in a layer are evaluated by taking the average of the
! photolysis rates evaluated at the upper and lower boundaries of the layer.
!
! First, spectral calculations are performed for an atmosphere with absorption
! only, including gaseous absorption by O2 and O3 and aerosol absorption.
! Second, a correction is applied for scattering and surface reflection, per
! scattering band and using radiative transfer calculations at representative
! wavelengths 
!
! This photolysis module is based on:
!
!     Landgraf and Crutzen, 1998, J. Atmos. Sci, 55, 863-878.
!     Williams et al., 2006, Atmos.Chem.Phys., 6, 4137-4161.   
!
!     J. E. Williams, A. Strunk, V. Huijnen, and M. van Weele
!     Geosci. Model Dev., 5, 15-35, doi:10.5194/gmd-5-15-2012, 2012.
!
!------------------------------------------------------------------
!
!
!**   INTERFACE.
!     ----------
!          *TM5_PHOTO_FLUX* IS CALLED FROM *CHEM_TM5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV :  NMBER OF LEVELS         (INPUT)
!
! 
! PTP     (KLON,KLEV)         : TEMPERATURE                   (K)
! PCSZA(KLON)                 : COS of Solar Zenit Angle
! PALB(KLON)                  : Surface albedo
! PV3                         : O3 overhead column (kg/m2)
! PRSF1(KLON,KLEV)            : FULL-LEVEL PRESSURE           (Pa)
! PRS1(KLON,0:KLEV)           : HALF-LEVEL PRESSURE           (Pa)
! PTAUA_CLD, PTAUS_CLD,PPMCLD : Cloud optical properties: absorption, scattering, SSA
! PTAUS_AER, PTAUA_AER, PPMAER: Aerosol optical properties: absorption, scattering, SSA
! PCC     (KLON,KLEV)         : CLOUD FRACTION                0..1  
! PGEOH(KLON,0:KLEV)           : GEOPOTENTIAL                 (m*m/s*s)
!
!
! OUTPUTS:
! -------
! PRJ  (KLON,KLEV,NPHOTO)     : resulting photolysis rates
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!
!        Jason Williams     *KNMI*
!        VINCENT HUIJNEN    *KNMI*
!         
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2012-07-23


USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI, RG, RMD, RKBOL
USE TM5_PHOTOLYSIS_NEW , ONLY : xs_o3_look, xs_hno3_look,xs_pan_look,qy_o3_look, &
      & xs_h2o2_look, xs_n2o5_look, xs_no2_look,qy_no2_look,qy_co_look, xs_no3_look, &
      & xs_ch2o_look, NPHOTO, MAXW, MAXWAV,NBANDS_TROP,NGRID, NTEMP_MAX, &
      & NWAV_NO2,NWAV_CO,NWAV_HNO3,NWAV_O3,NWAV_PAN,NWAV_H2O2,NWAV_N2O5,NWAV_CH2O,&
      & NWAV_NO3,NWAV_CH3COCHO, &
      & SZA_LIMIT, PHI0, RD, &
      & A1_ACET, A2_ACET, A3_ACET, A4_ACET

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON),PALB(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
!VH REAL(KIND=JPRB),INTENT(IN)    :: PRS1_KLEV(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PV3(KLON,KLEV)

REAL(KIND=JPRB),DIMENSION(KLON,KLEV),INTENT(IN)     :: PTAUA_CLD,PTAUS_CLD,PPMCLD,PCC
REAL(KIND=JPRB),DIMENSION(KLON,0:KLEV),INTENT(IN)     :: PGEOH
REAL(KIND=JPRB),DIMENSION(KLON,KLEV,NBANDS_TROP,NGRID),INTENT(IN) :: PTAUA_AER,PTAUS_AER,PPMAER

REAL(KIND=JPRB),INTENT(OUT)   :: PRJ(KLON,KLEV,NPHOTO)    

! * LOCAL 
!VH logical       :: LLCLEAR, LLCLOUDY
REAL(KIND=JPRB)    :: ZV2_COL(0:KLEV),ZV3_COL(0:KLEV)
REAL(KIND=JPRB)    :: ZTEMP_IND(NTEMP_MAX)
REAL(KIND=JPRB)    :: ZSOL(KLON)
REAL(KIND=JPRB)    :: ZDV2_COL(KLEV),ZDV3_COL(KLEV)
REAL(KIND=JPRB)    :: Zcst_o3_col(KLEV,MAXWAV)
REAL(KIND=JPRB)    :: Zcst_no2_col(KLEV,NWAV_NO2),Zqy_no2_col(KLEV,NWAV_NO2)
REAL(KIND=JPRB)    :: Zcst_hno3_col(KLEV,NWAV_HNO3)
REAL(KIND=JPRB)    :: Zcst_h2o2_col(KLEV,NWAV_H2O2)
REAL(KIND=JPRB)    :: Zcst_n2o5_col(KLEV,NWAV_N2O5)
REAL(KIND=JPRB)    :: Zcst_ch2o_col (KLEV,NWAV_CH2O)
REAL(KIND=JPRB)    :: Zcst_pan_col(KLEV,NWAV_PAN)
REAL(KIND=JPRB)    :: Zcst_no3_col(KLEV,NWAV_NO3)
REAL(KIND=JPRB)    :: Zqy_o1d_col(KLEV,NWAV_O3)
REAL(KIND=JPRB)    :: Zqy_ch3cocho_col(KLEV,NWAV_CH3COCHO)
REAL(KIND=JPRB)    :: Zqy_co_col(KLEV,NWAV_CO),Zqy_c2o3_col(KLEV,NWAV_CO) 
REAL(KIND=JPRB)    :: ZFDIR(KLEV,MAXW),ZFACT(KLEV,NBANDS_TROP)
REAL(KIND=JPRB)    :: ZRJ_COLUMN(KLEV,NPHOTO)
REAL(KIND=JPRB)    :: ZLEVELS(0:KLEV)
REAL(KIND=JPRB)    :: ZRGI, ZQY, ZA1, ZA2, ZA4, ZPTORR, ZY_AIR
INTEGER(KIND=JPIM) :: ITABLE_POS
!
REAL(KIND=JPRB), PARAMETER   :: ZTOMOL = 1.255e+21   ! O3 from kg/m2 --> mol/cm2
REAL(KIND=JPRB)              :: ZSP  ! O2 column

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL, JLEV, JK

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "tm5_directflux.intfb.h"
#include "tm5_pifm_ran.intfb.h"
#include "tm5_photorates_tropo.intfb.h"

IF (LHOOK) CALL DR_HOOK('TM5_PHOTO_FLUX',0,ZHOOK_HANDLE )

!VH LLCLEAR = .FALSE.
!VH LLCLOUDY = .TRUE.

ZRGI=1.0_JPRB/RG
ZSP = 6.022E23*1.e-4*0.2095/(RMD*1.e-3*RG)

!*   Convert solar elevation to SZA
!DO JL=KSTART,KPROF
!  IF (ZSOL(JL) == RMDI) ZSOL(JL)=45.0_JPRB  !Set missing SOE values to 45 deg
!  ZSOL(JL) = 90._JPRB-PSOL(JL)
!  ZSZA_H(JL)=COS(RPI/180.0_JPRB*(ZSOL(JL)))
!  ZSZA(JL) = MAX(0.01_JPRB,ZSZA_H(JL))
!ENDDO

!*   Convert cosine SZA to degrees zenith angle
DO JL=KIDIA,KFDIA
  ZSOL(JL)=ACOS(PCSZA(JL))*180.0_JPRB/RPI
ENDDO
   
! define temperature index array from the lookup table
DO JK = 1, NTEMP_MAX
   ZTEMP_IND(JK) = 182.5 + (JK-1) * 5.0
ENDDO 


DO JL=KIDIA,KFDIA

  IF (ZSOL(JL) <= SZA_LIMIT) THEN
    !
    ! initialise
    !
    Zfdir = 0._JPRB 
    ZDV2_COL = 0._JPRB
    ZDV3_COL = 0._JPRB
    Zfact = 0._JPRB

    ! Calculate MGLY & ACETONE press/ temp dependent
    ! quantum yields here
    DO JLEV = 1,KLEV
      ZPTORR= PRSF1(JL,JLEV)*0.00750061683_JPRB
      !second absorption band , wave < 420 nm  , Koch and Moortgat  
      DO JK = 1,39
       ZQY_CH3COCHO_COL(JLEV,JK)  = min(1._JPRB,(PHI0(JK) * RD(JK))/(RD(JK) + ZPTORR*PHI0(JK)) )
      ENDDO
      ! * switch to the formulation by Chen et al, JPC, 104, 
      ! * 11126-11131, 2000 for wav > 420nm
      DO JK = 40,NWAV_CH3COCHO
        ZQY_CH3COCHO_COL(JLEV,JK)   = min(1.0_JPRB, PHI0(JK)/(1.+(PHI0(JK)*RD(JK)*ZPTORR)))
      ENDDO

      ! Air concentration (molec/cm3)
      !ZY_AIR=ZRHO * RNAVO / (RMD*1e3) * 1e-6
      ZY_AIR= PRSF1(JL,JLEV)/(RKBOL*PTP(JL,JLEV))*1e-6

      ITABLE_POS=INT( ( PTP(JL,JLEV)- (ZTEMP_IND(1)-0.5_JPRB*5._JPRB) )/5_JPRB )+1_JPIM      
      ITABLE_POS=MIN(NTEMP_MAX,MAX(1_JPIM,ITABLE_POS))     
      DO JK=1,25
        Zqy_c2o3_col(JLEV,JK)=0.0_JPRB
      ENDDO
      DO JK=26,35
        ZQY=(1.0_JPRB-qy_co_look(JK,ITABLE_POS))/(1_JPRB+a1_acet(JK,ITABLE_POS)*ZY_AIR)
        Zqy_c2o3_col(JLEV,JK)=max(0.0_JPRB,ZQY)
        Zqy_c2o3_col(JLEV,JK)=min(1.0_JPRB,ZQY_C2O3_COL(JLEV,JK))
      ENDDO
      DO JK=36,56
        ! determine constants for calculating qy_c2o3
        ZA1=1_JPRB+(ZY_AIR*a4_acet(JK,ITABLE_POS))+a3_acet(JK,ITABLE_POS)
        ZA2=1_JPRB+(ZY_AIR*a2_acet(JK,ITABLE_POS))+a3_acet(JK,ITABLE_POS)
        ZA4=1_JPRB+(ZY_AIR*a4_acet(JK,ITABLE_POS))
        ZQY=(1.0_JPRB-qy_co_look(JK,ITABLE_POS))*(ZA1/(ZA2*ZA4))
        Zqy_c2o3_col(JLEV,JK)=max(0.0_JPRB,ZQY)
        Zqy_c2o3_col(JLEV,JK)=min(1.0_JPRB,ZQY_C2O3_COL(JLEV,JK))
      ENDDO
      DO JK=57,NWAV_CO
        Zqy_c2o3_col(JLEV,JK)=0.0_JPRB
      ENDDO


    ENDDO


        
    ! determine oxygen columns (can directly be calculated on levels)
    ZV2_COL(1:KLEV) = PRS1(JL,1:KLEV)*ZSP
    ! upper BC
    ZV2_COL(0)=ZV2_COL(1)*0.5
    ! Set O3 columns to correct units...
    ZV3_COL(1:KLEV) = PV3(JL,1:KLEV) * ZTOMOL ! Conversion of kg O3/m2 -> molec O3/ cm2
    ! upper BC
    ZV3_COL(0)=ZV3_COL(1)*0.5
    ! Zqy_ch3cocho_col(:,:) =  pqy_ch3cocho(JL,:,:)
    ! Zqy_c2o3_col(:,:) = pqy_c2o3(JL,:,:)
    ! column_cloud(:) = PCC(JL,:)
    ZLEVELS=PGEOH(JL,:) * ZRGI

     
    !
    ! assign the cross-sections here to avoid the exporting of large arrays
    !
    DO JLEV=1,KLEV
      ITABLE_POS=int((PTP(JL,JLEV) - (ZTEMP_IND(1)-0.5*5_JPRB)) / 5_JPRB) + 1_JPIM
      ! stops spurious temperatures affecting run         
      ITABLE_POS=MIN(NTEMP_MAX,MAX(1_JPIM,ITABLE_POS))      
      ZCST_o3_col(JLEV,1:MAXWAV)      = xs_o3_look(1:MAXWAV,ITABLE_POS)
      ZCST_no2_col(JLEV,1:NWAV_NO2)   = xs_no2_look(1:NWAV_NO2,ITABLE_POS)
      ZCST_hno3_col(JLEV,1:NWAV_HNO3) = xs_hno3_look(1:NWAV_HNO3,ITABLE_POS)
      ZCST_h2o2_col(JLEV,1:NWAV_H2O2) = xs_h2o2_look(1:NWAV_H2O2,ITABLE_POS)
      ZCST_ch2o_col(JLEV,1:NWAV_CH2O) = xs_ch2o_look(1:NWAV_CH2O,ITABLE_POS)
      ZCST_n2o5_col(JLEV,1:NWAV_N2O5) = xs_n2o5_look(1:NWAV_N2O5,ITABLE_POS)
      ZCST_pan_col(JLEV,1:NWAV_PAN)   = xs_pan_look(1:NWAV_PAN,ITABLE_POS)
      ZCST_no3_col(JLEV,1:NWAV_NO3)   = xs_no3_look(1:NWAV_NO3,ITABLE_POS)
      Zqy_co_col(JLEV,1:NWAV_CO)      = qy_co_look(1:NWAV_CO,ITABLE_POS)
      Zqy_o1d_col(JLEV,1:NWAV_O3)     = qy_o3_look(1:NWAV_O3,ITABLE_POS)
      Zqy_no2_col(JLEV,1:NWAV_NO2)    = qy_no2_look(1:NWAV_NO2,ITABLE_POS)
    ENDDO
    
    ! slant column, lyman-alpha and direct flux ; all are zenith angle dependent

    CALL TM5_DIRECTFLUX( KLEV, ZSOL(JL),PTP(JL,1:KLEV),ZV2_COL,ZV3_COL,Zcst_o3_col, &
       &   Zfdir,ZDV2_COL,ZDV3_COL,PTAUA_CLD(JL,1:KLEV), &
       &   PTAUA_AER(JL,1:KLEV,1:NBANDS_TROP,1:NGRID),ZLEVELS)

    ! Now call the PIFM RT solver for the online calculation ; 
    ! both clear and cloudy conditions can be used

    !   IF (LLCLEAR) THEN
    !     call TM5_PIFM(ZSOL(JL),PALB(JL),cst_o3_col,ZDV2_COL,ZDV3_COL, &
    !   & Ptaua_aer(JL,:,:,:),Ptaus_aer(JL,:,:,:),ppmaer(JL,:,:,:),fact)
    !   ENDIF
    !  IF (LLCLOUDY) THEN
        CALL TM5_PIFM_RAN(KLEV, ZSOL(JL),PALB(JL),ZCST_O3_COL,ZDV2_COL,ZDV3_COL, &
           & PTAUA_CLD(JL,1:KLEV),PTAUS_CLD(JL,1:KLEV),PPMCLD(JL,1:KLEV),PTAUA_AER(JL,1:KLEV,1:NBANDS_TROP,1:NGRID), &
           & PTAUS_AER(JL,1:KLEV,1:NBANDS_TROP,1:NGRID),PPMAER(JL,1:KLEV,1:NBANDS_TROP,1:NGRID),ZFACT,PCC(JL,1:KLEV))              
    !  ENDIF

    ZRJ_COLUMN=0._JPRB
               
    CALL TM5_photorates_tropo(KLEV, ZSOL(JL),ZCST_O3_COL,Zcst_no2_col,Zcst_hno3_col,Zcst_h2o2_col,Zcst_ch2o_col,&
           &    Zcst_n2o5_col,Zcst_pan_col,Zcst_no3_col,Zqy_no2_col,Zqy_o1d_col,Zqy_ch3cocho_col, &
           &    Zqy_co_col,Zqy_c2o3_col, &
           &    ZFACT,Zfdir,ZRJ_COLUMN,PTP(JL,1:KLEV)) 
     
    PRJ(JL,1:KLEV,1:NPHOTO) = ZRJ_COLUMN

  ELSE

    PRJ(JL,1:KLEV,1:NPHOTO) = 0.0_JPRB

  ENDIF
  
ENDDO





IF (LHOOK) CALL DR_HOOK('TM5_PHOTO_FLUX',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_PHOTO_FLUX

