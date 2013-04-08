SUBROUTINE TM5_PHOTO_FLUX(KIDIA, KFDIA, KLON, KLEV, PTP, PCSZA, PALB,   & 
   &          PV3, PRSF1, PRS1, PACET, &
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
!          *TM5_PHOTO_FLUX* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV :  NMBER OF LEVELS         (INPUT)
!
! PV2  : O2 overhead column (??)
! PV3  : O3 overhead column (kg/m2)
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
USE YOMCST   , ONLY : RPI, RG, RMD
USE TM5_PHOTOLYSIS_NEW , ONLY : xs_o3_look, xs_hno3_look,xs_pan_look,qy_o3_look, &
      & xs_h2o2_look, xs_n2o5_look, xs_no2_look,qy_no2_look,qy_co_look, xs_no3_look, &
      & xs_ch2o_look, NPHOTO, MAXWAV,NBANDS_TROP,NGRID, &
      & SZA_LIMIT, PHI0, RD, &
      & A2_ACET, A3_ACET, A4_ACET
USE YOM_YGFL , ONLY : YCHEM
USE TM5_CHEM_MODULE, ONLY : IACET

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON),PALB(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PACET(KLON,KLEV)
!VH REAL(KIND=JPRB),INTENT(IN)    :: PRS1_KLEV(KLON)
REAL(KIND=JPRB),INTENT(IN)    :: PV3(KLON,KLEV)

REAL(KIND=JPRB),DIMENSION(KLON,KLEV),INTENT(IN)     :: PTAUA_CLD,PTAUS_CLD,PPMCLD,PCC
REAL(KIND=JPRB),DIMENSION(KLON,0:KLEV),INTENT(IN)     :: PGEOH
REAL(KIND=JPRB),DIMENSION(KLON,KLEV,NBANDS_TROP,NGRID),INTENT(IN) :: PTAUA_AER,PTAUS_AER,PPMAER

REAL(KIND=JPRB),INTENT(OUT)   :: PRJ(KLON,KLEV,NPHOTO)    

! * LOCAL 
!VH logical       :: LLCLEAR, LLCLOUDY
REAL(KIND=JPRB)    :: ZV2_COL(0:KLEV),ZV3_COL(0:KLEV)
REAL(KIND=JPRB)    :: ZTEMP_IND(34)
REAL(KIND=JPRB)    :: ZSOL(KLON)
REAL(KIND=JPRB)    :: ZDV2_COL(KLEV),ZDV3_COL(KLEV)
REAL(KIND=JPRB)    :: Zcst_o3_col(KLEV,MAXWAV)
REAL(KIND=JPRB)    :: Zcst_no2_col(KLEV,89),Zqy_no2_col(KLEV,89)
REAL(KIND=JPRB)    :: Zcst_hno3_col(KLEV,65)
REAL(KIND=JPRB)    :: Zcst_h2o2_col(KLEV,45)
REAL(KIND=JPRB)    :: Zcst_n2o5_col(KLEV,55)
REAL(KIND=JPRB)    :: Zcst_ch2o_col (KLEV,105)
REAL(KIND=JPRB)    :: Zcst_pan_col(KLEV,65)
REAL(KIND=JPRB)    :: Zcst_no3_col(KLEV,62)
REAL(KIND=JPRB)    :: Zqy_o1d_col(KLEV,65)
REAL(KIND=JPRB)    :: Zqy_ch3cocho_col(KLEV,52)
REAL(KIND=JPRB)    :: Zqy_co_col(KLEV,89),Zqy_c2o3_col(KLEV,89) 
REAL(KIND=JPRB)    :: Zfdir(KLEV,MAXWAV),Zfact(KLEV,NBANDS_TROP)
!VH REAL(KIND=JPRB)    :: Ztaua_cld_col(KLEV),Ztaus_cld_col(KLEV)
!VH REAL(KIND=JPRB)    :: Ztaus_aer_col(KLEV,NBANDS_TROP,NGRID),Ztaua_aer_col(KLEV,NBANDS_TROP,NGRID)
!VH REAL(KIND=JPRB)    :: Zpm_aer_col(KLEV,NBANDS_TROP,NGRID)
!VH REAL(KIND=JPRB)    :: Zpm_cld_col(KLEV)
REAL(KIND=JPRB)    :: ZDS(KLEV+1,KLEV)
REAL(KIND=JPRB)    :: ZRJ_COLUMN(KLEV,NPHOTO)
REAL(KIND=JPRB)    :: ZLEVELS(0:KLEV)
REAL(KIND=JPRB)    :: ZRGI, ZQY, ZA1, ZA2, ZA4, ZY_ACET, ZPTORR, ZAIRDM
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
   
! define temperature index array from the lookup table
DO JK = 1, 34
   ZTEMP_IND(JK) = 182.5 + (JK-1) * 5.0
ENDDO 

!*       2.   comment...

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
      ZPTORR= (PRSF1(JL,JLEV)/100.)*760./1.013*1e-3
      !second absorption band     
      DO JK = 1,39 
        ZQY_CH3COCHO_COL(JLEV,JK)  = min(1._JPRB,(PHI0(JK) * RD(JK))/(RD(JK) + ZPTORR*PHI0(JK)) )
      ENDDO 
      ! * switch to the formulation by Chen et al, JPC, 104, 
      ! * 11126-11131, 2000 for wav > 420nm
      DO JK = 40,52
        ZQY_CH3COCHO_COL(JLEV,JK)   = min(1.0_JPRB, PHI0(JK)/(1.+(PHI0(JK)*RD(JK)*ZPTORR)))
      ENDDO

      ZAIRDM = (7.24291e16_JPRB*PRSF1(JL,JLEV)/PTP(JL,JLEV)) * RMD
      ZY_ACET = MAX(PACET(JL,JLEV) / YCHEM(IACET)%RMOLMASS *ZAIRDM ,0._JPRB) 

      DO JK=1,89
        ! determine constants for calculating qy_c2o3
        ITABLE_POS=INT( ( PTP(JL,JLEV)- (ZTEMP_IND(1)-0.5*5) )/5_JPRB )+1_JPIM      
        ITABLE_POS=max(1_JPIM,ITABLE_POS)      
        ZA1=1_JPRB+(ZY_ACET*a4_acet(JK,ITABLE_POS))+a3_acet(JK,ITABLE_POS)
        ZA2=1_JPRB+(ZY_ACET*a2_acet(JK,ITABLE_POS))+a3_acet(JK,ITABLE_POS)
        ZA4=1_JPRB+(ZY_ACET*a4_acet(JK,ITABLE_POS))
        ZQY=(1-qy_co_look(JK,ITABLE_POS))*(ZA1/(ZA2+ZA4))
        Zqy_c2o3_col(JLEV,JK)=max(0.0_JPRB,ZQY)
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

    ! set optical depths parameters
    ! ztaus_cld_col =  ptaus_cld(JL,:) 
    ! ztaua_cld_col =  ptaua_cld(JL,:) 
    ! ztaus_aer_col =  ptaus_aer(JL,:,:,:) 
    ! ztaua_aer_col =  ptaua_aer(JL,:,:,:)
    ! zpm_cld_col = ppmcld(JL,:)  
    ! zpm_aer_col = ppmaer(JL,:,:,:) 
     
    !
    ! assign the cross-sections here to avoid the exporting of large arrays
    !
    DO JLEV=1,KLEV
      ITABLE_POS=int((PTP(JL,JLEV) - (ZTEMP_IND(1)-0.5*5_JPRB)) / 5_JPRB) + 1_JPIM
      ! stops spurious temperatures affecting run         
      ITABLE_POS=max(1_JPIM,ITABLE_POS)      
      ZCST_o3_col(JLEV,:)   = xs_o3_look(:,ITABLE_POS)
      ZCST_no2_col(JLEV,:)  = xs_no2_look(:,ITABLE_POS)
      ZCST_hno3_col(JLEV,:) = xs_hno3_look(:,ITABLE_POS)
      ZCST_h2o2_col(JLEV,:) = xs_h2o2_look(:,ITABLE_POS)
      ZCST_ch2o_col(JLEV,:) = xs_ch2o_look(:,ITABLE_POS)
      ZCST_n2o5_col(JLEV,:) = xs_n2o5_look(:,ITABLE_POS)
      ZCST_pan_col(JLEV,:)  = xs_pan_look(:,ITABLE_POS)
      ZCST_no3_col(JLEV,:)  = xs_no3_look(:,ITABLE_POS)
      Zqy_co_col(JLEV,:)    = qy_co_look(:,ITABLE_POS)
      Zqy_o1d_col(JLEV,:)   = qy_o3_look(:,ITABLE_POS)
      Zqy_no2_col(JLEV,:)   = qy_no2_look(:,ITABLE_POS)
    ENDDO
    
    ! slant column, lyman-alpha and direct flux ; all are zenith angle dependent

    CALL TM5_DIRECTFLUX( KLEV, ZSOL(JL),PTP(JL,:),ZV2_COL,ZV3_COL,Zcst_o3_col, &
       &   Zfdir,ZDV2_COL,ZDV3_COL,PTAUA_CLD(JL,:), &
       &   PTAUA_AER(JL,:,:,:),ZLEVELS,ZDS)

    ! Now call the PIFM RT solver for the online calculation ; 
    ! both clear and cloudy conditions can be used

    !   IF (LLCLEAR) THEN
    !     call TM5_PIFM(ZSOL(JL),PALB(JL),cst_o3_col,ZDV2_COL,ZDV3_COL, &
    !   & Ptaua_aer(JL,:,:,:),Ptaus_aer(JL,:,:,:),ppmaer(JL,:,:,:),fact)
    !   ENDIF
    !  IF (LLCLOUDY) THEN
        CALL TM5_PIFM_RAN(KLEV, ZSOL(JL),PALB(JL),ZCST_O3_COL,ZDV2_COL,ZDV3_COL, &
           & PTAUA_CLD(JL,:),PTAUS_CLD(JL,:),PPMCLD(JL,:),PTAUA_AER(JL,:,:,:), &
           & PTAUS_AER(JL,:,:,:),PPMAER(JL,:,:,:),ZFACT,PCC(JL,:))              
    !  ENDIF

    ZRJ_COLUMN=0._JPRB
               
    CALL TM5_photorates_tropo(KLEV, ZSOL(JL),ZCST_O3_COL,Zcst_no2_col,Zcst_hno3_col,Zcst_h2o2_col,Zcst_ch2o_col,&
           &    Zcst_n2o5_col,Zcst_pan_col,Zcst_no3_col,Zqy_no2_col,Zqy_o1d_col,Zqy_ch3cocho_col, &
           &    Zqy_co_col,Zqy_c2o3_col, &
           &    ZFACT,Zfdir,ZRJ_COLUMN,PTP(JL,:)) 
     
    PRJ(JL,:,:) = ZRJ_COLUMN

  ELSE

    PRJ(JL,:,:) = 0.0_JPRB

  ENDIF
  
ENDDO





IF (LHOOK) CALL DR_HOOK('TM5_PHOTO_FLUX',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_PHOTO_FLUX

