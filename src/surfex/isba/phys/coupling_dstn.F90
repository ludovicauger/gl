SUBROUTINE COUPLING_DST_n(  &
      HPROGRAM,                  &!I [char] Type of ISBA version
      KI,                       &!I [nbr] number of points in patch
      KDST,                     &!I Number of dust emission variables
      KPATCH,                   &!I [nbr] number of patch in question
      PCLAY,                    &!I [frc] mass fraction of clay
      PPS,                      &!I [Pa] surface pressure
      PQA,                      &!I [kg/kg] atmospheric specific humidity
      PRA,                      &!I [s/m] atmospheric resistance
      PRHOA,                    &!I [kg/m3] atmospheric density
      PSAND,                    &!I [frc] mass fraction of sand
      PSFDST,                   &!O [kg/m2/sec] flux of dust
      PSFTH,                    &!I [W/m2] surface heat flux
      PSFTQ,                    &!I [kg/m2/s] surface vapor flux
      PTA,                      &!I [K] Atmospheric temperature
      PTG,                      &!I [K] Ground temperature
      PU,                       &!I [m/s] zonal wind at atmospheric height 
      PUREF,                    &!I [m] reference height of wind
      PV,                       &!I [m/s] meridional wind at atmospheric height
      PWG,                      &!I [m3/m3] ground volumetric water content
      PWSAT,                    &!I [m3/m3] saturation volumetric water content
      PZREF,                    &!I [m] reference height of wind
      PCD,                      &!I [] Drag Coefficient
      PRI,                      &!I [] Richardson number
      PZ0H_WITH_SNOW           &!I [frc] Z0 (heat) with snow
      ) 
  
  !PURPOSE
  !-------
  !Recieve a full vector for a given patch containing dust emitter surface points
  !Pack it to vectors for which are purely dust emitter surfaces
  !Send back the vector PSFDST (kg/m2/s) coming from this patch.
  !In COUPLING_ISBA this will again be weighted by fraction_of_patch_in_nature_point

  !AUTHOR
  !-------
  !ALF GRINI <alf.grini@cnrm.meteo.fr>  2005
  ! Modification P. Tulet introduce friction velocity for mode repartition upon 
  ! Alfaro et al, 1998 (Geo. Res. Lett.)

  USE MODD_CSTS, ONLY :            &
        XRD                    ![J/K/kg] The universal gas constant 
       
  USE MODD_PACK_ISBA, ONLY :       &
        XP_VEGTYPE_PATCH       !Fraction of all vegtypes for all patches 

  USE MODD_DST_n, ONLY :  NR_PATCH_DST, NVT_DST, &
                           XMSS_FRC_SRC, Z0_EROD_DST, NSIZE_PATCH_DST 
  USE MODD_DST_SURF

  USE MODI_SURFACE_CD
  USE MODI_PARAM_CLS

  USE MODE_DSTMBL   !Dust mobilization routines

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE PARKIND1  ,ONLY : JPRB
!
  IMPLICIT NONE

  !INPUT
  CHARACTER(LEN=*), INTENT(IN)       :: HPROGRAM       !I Name of program
  INTEGER, INTENT(IN)                :: KI             !I Number of points in patch
  INTEGER, INTENT(IN)                :: KDST           !I Number of dust emission variables
  INTEGER, INTENT(IN)                :: KPATCH         !I Number of patch we are working on 
  REAL, DIMENSION(KI), INTENT(IN)    :: PCLAY          !I [frc] mass fraction clay
  REAL, DIMENSION(KI), INTENT(IN)    :: PPS            !I [Pa] surface pressure
  REAL, DIMENSION(KI), INTENT(IN)    :: PQA            !I [kg/kg] atmospheric specific humidity
  REAL, DIMENSION(KI), INTENT(IN)    :: PRA            !I [s/m] surface resistance
  REAL, DIMENSION(KI), INTENT(IN)    :: PRHOA          !I [kg/m3] atmospheric density
  REAL, DIMENSION(KI), INTENT(IN)    :: PSAND          !I [frc] mass fraction sand
  REAL, DIMENSION(KI,KDST), INTENT(OUT) :: PSFDST    !O [kg/m2/sec] flux of dust for a patch
  REAL, DIMENSION(KI), INTENT(IN)    :: PSFTH          !I [W/m2] surface sensible heat flux
  REAL, DIMENSION(KI), INTENT(IN)    :: PSFTQ          !I [kg/m2/sec] water vapor flux
  REAL, DIMENSION(KI), INTENT(IN)    :: PTA            !I [K] Atmospheric temperature
  REAL, DIMENSION(KI), INTENT(IN)    :: PTG            !I [K] Ground temperature
  REAL, DIMENSION(KI), INTENT(IN)    :: PU             !I [m/s] zonal wind at atmospheric height 
  REAL, DIMENSION(KI), INTENT(IN)    :: PUREF          !I [m] reference height of wind
  REAL, DIMENSION(KI), INTENT(IN)    :: PV             !I [m/s] meridional wind at atmospheric height
  REAL, DIMENSION(KI), INTENT(IN)    :: PWG            !I [m3/m3] ground volumetric water content
  REAL, DIMENSION(KI), INTENT(IN)    :: PWSAT          !I [m3/m3] saturation volumetric water content
  REAL, DIMENSION(KI), INTENT(IN)    :: PZREF          !I [m] reference height of wind
  REAL, DIMENSION(KI), INTENT(IN)    :: PCD            !I [] Drag coefficient
  REAL, DIMENSION(KI), INTENT(IN)    :: PRI            !I [] Richardson number from isba
  REAL, DIMENSION(KI), INTENT(IN)    :: PZ0H_WITH_SNOW !I [frc] Z0 heat with snow


  
  !LOCAL VARIABLES
  REAL, DIMENSION(SIZE(PTA),NVEGNO_DST,NDSTMDE) :: ZSFDST_TILE  ![kg/m2] flux of dust for each vegetation types and each mode
  REAL, DIMENSION(SIZE(PTA))         :: ZCPS           !I [] surface heat capacity

  INTEGER                               :: JVEG         ![idx] counter for vegetation types

  !ALLOCATABLE VARIABLES FOR ALL VEGETATION TYPES
  REAL, ALLOCATABLE   :: ZP_CLAY(:)       ![frc] fraction of clay
  REAL, ALLOCATABLE   :: ZP_MER10M(:)     ![m/s] meridional wind at 10m
  REAL, ALLOCATABLE   :: ZP_PS(:)         ![Pa] surface pressure
  REAL, ALLOCATABLE   :: ZP_QA(:)         ![kg_{H2O}/kg_{air}] specific humidity
  REAL, ALLOCATABLE   :: ZP_Q2M(:)        ![kg_{H2O}/kg_{air}] speficic humidity
  REAL, ALLOCATABLE   :: ZP_HU2M(:)       ![-] relative humidity
  REAL, ALLOCATABLE   :: ZP_RHOA(:)       ![kg/m3] atmospheric density
  REAL, ALLOCATABLE   :: ZP_RHOA_2M(:)    ![kg/m3] atmospheric density close to surface
  REAL, ALLOCATABLE   :: ZP_SAND(:)       ![frc] fraction of sand
  REAL, ALLOCATABLE   :: ZP_SFDST(:)      ![kg/m2/s] dust flux (kg/m2/s)
  REAL, ALLOCATABLE   :: ZP_SFDST_MDE(:,:)![kg/m2/s] dust flux from modes
  REAL, ALLOCATABLE   :: ZP_SFMER(:)      ![m/s] wind friction in meridional direction
  REAL, ALLOCATABLE   :: ZP_SFTH(:)       ![W/m2] surface sensible heat flux
  REAL, ALLOCATABLE   :: ZP_SFTQ(:)       ![kg/m2/s] water vapor flux
  REAL, ALLOCATABLE   :: ZP_SFZON(:)      ![m/s] wind friction in zonal direction
  REAL, ALLOCATABLE   :: ZP_TA(:)         ![K] Atmospheric temperature
  REAL, ALLOCATABLE   :: ZP_TG(:)         ![K] ground temperature
  REAL, ALLOCATABLE   :: ZP_T2M(:)        ![K] 2M temperature
  REAL, ALLOCATABLE   :: ZP_U(:)          ![m/s] zonal wind at atmospheric height
  REAL, ALLOCATABLE   :: ZP_UREF(:)       ![m] reference height for wind
  REAL, ALLOCATABLE   :: ZP_USTAR(:)      ![m/s] wind friction speed
  REAL, ALLOCATABLE   :: ZP_V(:)          ![m/s] meridional wind at atmospheric height
  REAL, ALLOCATABLE   :: ZP_VMOD(:)       ![m/s] Wind at atmospheric height
  REAL, ALLOCATABLE   :: ZP_WG(:)         ![m3/m3] ground volumetric water content
  REAL, ALLOCATABLE   :: ZP_WIND10M(:)    ![m/s] wind at 10m
  REAL, ALLOCATABLE   :: ZP_WSAT(:)       ![m3/m3] saturation volumetric water content
  REAL, ALLOCATABLE   :: ZP_ZON10M(:)     ![m/s] zonal wind at 10m
  REAL, ALLOCATABLE   :: ZP_ZREF(:)       ![m] reference height for wind
  REAL, ALLOCATABLE   :: ZP_Z0_EROD(:)    ![m] roughness length for erodible surface
  REAL, ALLOCATABLE   :: ZP_MSS_FRC_SRC(:,:)![%] dust mode fraction of emitted mass 
  REAL, ALLOCATABLE   :: ZP_CD(:)         !I [] drag coefficient from isba
  REAL, ALLOCATABLE   :: ZP_CD_DST(:)     ! drag coefficient uses by DEAD
  REAL, ALLOCATABLE   :: ZP_CDN(:)        ![-] drag coefficient neutral atm
  REAL, ALLOCATABLE   :: ZP_RI(:)         !I [-] Richardson number
  REAL, ALLOCATABLE   :: ZP_Z0H_WITH_SNOW(:) ![frc] Z0 heat with snow

  INTEGER             :: JMODE            !Counter for dust modes
  REAL                :: ZPERC_FIN, ZPERC_ACCU !Percentage of mass within the
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
                                               !fin and accumulation modes


  !Initialize output which is total flux of dust (kg/m2/sec) from this patch
  !This number will get weighted by fraction of patch later on (in coupling_isban)
  IF (LHOOK) CALL DR_HOOK('COUPLING_DST_N',0,ZHOOK_HANDLE)
  PSFDST(:,:)=0.d0
  !Initiate dust emissions for all points in patch
  ZSFDST_TILE(:,:,:)=0.d0

  DO JVEG=1,NVEGNO_DST

     !Jump out of loop if no dust emitter points
     IF (NSIZE_PATCH_DST(JVEG,KPATCH)==0) CYCLE

     
     !Pack patch-vectors to dust emitter vectors
     !i.e. allocate memory for the packed (dust emitter) vectors
     CALL PACK_ISBA_DST(                 &
           NSIZE_PATCH_DST(JVEG,KPATCH),    &!I[idx] number of dust emitter points in patch
           NR_PATCH_DST(:,JVEG,KPATCH)    &!I[idx] index translator from patch to dustemitter
           ) 

     !Manipulate some variables since we assume dust emission occurs over flat surface
     ZP_Z0_EROD(:)    = Z0_EROD_DST(JVEG)   !Set z0 to roughness of erodible surface

     !Get total wind speed
     ZP_VMOD(:)=sqrt(             &
           ZP_U(:)*ZP_U(:)         &
           + ZP_V(:)*ZP_V(:)         &
           ) 
IF (CVERMOD=='CMDVER') THEN
  !Get wind friction speed over erodible surface
  ! We use the drag coefficient from isba
  ZP_USTAR(:) =  sqrt(ZP_CD(:))*ZP_VMOD
!Get zonal friction speed (m/s)
  ZP_SFZON(:) = - sqrt(ZP_CD(:))*ZP_U(:)

!Get meridional surface stress
  ZP_SFMER(:) = - sqrt(ZP_CD(:))*ZP_V(:)

ELSE 
!Re-calculate the drag over the dust emitter (erodable) surface. Since we
!don't use the roughness length of the patch, but rather use specific roughness
!lengths of dust emitter surfaces, the drag changes.
  CALL SURFACE_CD(ZP_RI, ZP_Z0_EROD, ZP_UREF, ZP_Z0_EROD, ZP_Z0H_WITH_SNOW, ZP_CD_DST, ZP_CDN)
  !Get wind friction speed over erodible surface
  ZP_USTAR(:) =  sqrt(ZP_CD_DST(:))*ZP_VMOD
!Get zonal friction speed (m/s)
  ZP_SFZON(:) = - sqrt(ZP_CD_DST(:))*ZP_U(:)

!Get meridional surface stress
  ZP_SFMER(:) = - sqrt(ZP_CD_DST(:))*ZP_V(:)

END IF


  
     !Get the 10m wind speed (needed for one operation in dust model)
     !And get the density at 2m to feed into erosion model
     CALL PARAM_CLS(                    &
           ZP_TA,                          &!I [K] atmospheric temperature
           ZP_TG,                         &!I [K] ground temperature 
           ZP_QA,                         &!I [kg_{H2O}/kg_{air} 
           ZP_PS,                         &!I [Pa] atmospheric pressure
           ZP_RHOA,                       &!I [kg/m3] atmospheric density
           ZP_U,                          &!I [m/s] zonal wind at atm. height
           ZP_V,                          &!I [m/s] meridional wind at atm. height
           ZP_ZREF,                       &!I [m] reference height for wind
           ZP_UREF,                       &!I [m] reference height for wind
           ZP_SFTH,                       &!I [W/m2] heat flux
           ZP_SFTQ,                       &!I [kg/m2/s] water vapor flux
           ZP_SFZON,                      &!I [??] Zonal friction
           ZP_SFMER,                      &!I [??] meridional friction
           ZP_T2M,                        &!O [K] 2M temperature
           ZP_Q2M,                        &!O [kg_{H2O}/kg_{air}] 2M specific humidity
           ZP_HU2M,                       &!O [-] 2M relative humidity
           ZP_ZON10M,                     &!O [m/s] zonal wind at 2M
           ZP_MER10M                     &!O [m/s] meridional wind at 2M
           ) 

     !Get density at 2 meters rho=P/(RT)
     ZP_RHOA_2M(:)=ZP_PS(:)/(ZP_T2M(:)*XRD)

     !Get wind speed at 10m heigh
     ZP_WIND10M(:) = sqrt (                &
           ZP_ZON10M(:)*ZP_ZON10M(:)        &
           + ZP_MER10M(:)*ZP_MER10M(:)      &
           ) 
     

     !Use DEAD model (http://dust.ess.uci.edu/dead/) to predict dust fluxes for 
     !the erodible surface
     ZP_WIND10M(:) = MAX(ZP_WIND10M(:), 1E-2)

     CALL dustflux_get(                         &
           ZP_USTAR,                         &!I [m/s] wind friction speed over erodible surface
           ZP_RHOA_2M,                      &!I [kg/m3] air density at surface
           ZP_WG,                           &!I [m3/m3] volumetric water content of ground
           ZP_Z0_EROD,                      &!I [m] roughness length of erodible surface
           ZP_WSAT,                         &!I [m3/m3] saturation water volumetric content
           ZP_CLAY,                         &!I [frc] mass fraction of clay
           ZP_SAND,                         &!I [frc] mass fraction of sand
           ZP_WIND10M,                      &!I [m/s] wind at 10m 
           ZP_SFDST,                        &!O [kg/m2/sec] flux of dust 
           NSIZE_PATCH_DST(JVEG,KPATCH)    &!I [nbr] number of points for which we do calculation
           ) 
      

  IF (CEMISPARAM == 'EXPLI') THEN
     ! For the repartition of mass fraction we uses the real USTAR
      ZP_USTAR(:) =  sqrt(ZP_CD_DST(:))*ZP_VMOD
     ! Compute modes mass fraction of emitted dust upon Alfaro et al. 1998
      ZP_MSS_FRC_SRC(:,:) = 0.

      ! Case of u* < 35E-2 m/s
      ! only coarse mode is activated 
      ! mode 1 = 0
      ! mode 2 = 0
      ! mode 3 = 100
      WHERE (ZP_USTAR(:) < 35E-2)
        ZP_MSS_FRC_SRC(:,3) = 1.
      ENDWHERE
      ! Case of  35E-2 m/s < u* < 42E-2 m/s
      !  0 % < mode 1 < 1 %
      !  0 % < mode 2 < 36 %
      !  63 % < mode 3 < 100 %
      WHERE ((ZP_USTAR(:) >= 35E-2).AND.(ZP_USTAR(:) < 42E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           0.01 * (ZP_USTAR(:) - 35E-2) / (42E-2 - 35E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           0.36 * (ZP_USTAR(:) - 35E-2) / (42E-2 - 35E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           1. - (1. - 0.63) * (ZP_USTAR(:) - 35E-2) / (42E-2 - 35E-2) 
      ENDWHERE
      ! Case of  42E-2 m/s < u* < 50E-2 m/s
      !  1 % < mode 1 < 8 %
      !  36 % < mode 2 < 43 %
      !  49 % < mode 3 < 63 %
      WHERE ((ZP_USTAR(:) >= 42E-2).AND.(ZP_USTAR(:) < 50E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           0.01 + (0.08 - 0.01) * (ZP_USTAR(:) - 42E-2) / (50E-2 - 42E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           0.36 + (0.43 - 0.36) * (ZP_USTAR(:) - 42E-2) / (50E-2 - 42E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           0.63 - (0.63 - 0.49) * (ZP_USTAR(:) - 42E-2) / (50E-2 - 42E-2) 
      ENDWHERE
      ! Case of  50E-2 m/s < u* < 66E-2 m/s
      !  8 % < mode 1 < 15 %
      !  43 % < mode 2 < 76 %
      !  9  % < mode 3 < 49 %
      WHERE ((ZP_USTAR(:) >= 50E-2).AND.(ZP_USTAR(:) < 66E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           0.08 + (0.15 - 0.08) * (ZP_USTAR(:) - 50E-2) / (66E-2 - 50E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           0.43 + (0.76 - 0.43) * (ZP_USTAR(:) - 50E-2) / (66E-2 - 50E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           0.49 - (0.49 - 0.09) * (ZP_USTAR(:) - 50E-2) / (66E-2 - 50E-2) 
      ENDWHERE
      ! Case of  u* > 66E-2 m/s 
      !   mode 1 = 15 %
      !   mode 2 = 76 %
      !   mode 3 = 9 %
      WHERE (ZP_USTAR(:) >= 66E-2)
          ZP_MSS_FRC_SRC(:,1)  = 0.15
          ZP_MSS_FRC_SRC(:,2)  = 0.76
          ZP_MSS_FRC_SRC(:,3)  = 0.09
      ENDWHERE

     DO JMODE=1,NDSTMDE
       ! Explicit mass fraction from u*
        ZP_SFDST_MDE(:,JMODE) = ZP_SFDST(:)  &!Total mass flux of dust
            *ZP_MSS_FRC_SRC(:,JORDER(JMODE))   !Fraction of dust going to each mode 
     ENDDO

  ELSEIF (CEMISPARAM == 'AMMA') THEN
     ! For the repartition of mass fraction we uses the real USTAR upon
     ! Alfaro/Gomes 2001, jgr, table 5, soil type Salty sand.

      ZP_USTAR(:) =  sqrt(ZP_CD_DST(:))*ZP_VMOD
     ! Percentage of mass considered between the fin and accumulation modes
     ZPERC_FIN = 0.08/100.
     ZPERC_ACCU = 0.92/100.

      ZP_MSS_FRC_SRC(:,:) = 0.
      ! Case of u* < 30E-2 m/s
      ! only coarse mode is activated 
      ! mode 1 = 0
      ! mode 2 = 0
      ! mode 3 = 100
      WHERE (ZP_USTAR(:) < 30E-2)
        ZP_MSS_FRC_SRC(:,3) = 1.
      ENDWHERE
      ! Case of  30E-2 m/s < u* < 35E-2 m/s
      !  0 % < mode 1 < 2*ZPERC_FIN %
      !  0 % < mode 2 < 2*ZPERC_ACCU %
      !  98 % < mode 3 < 100 %
      WHERE ((ZP_USTAR(:) >= 30E-2).AND.(ZP_USTAR(:) < 35E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           2.*ZPERC_FIN * (ZP_USTAR(:) - 30E-2) / (35E-2 - 30E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           2.*ZPERC_ACCU * (ZP_USTAR(:) - 30E-2) / (35E-2 - 30E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           1. - (1. - 0.98) * (ZP_USTAR(:) - 30E-2) / (35E-2 - 30E-2) 
      ENDWHERE
      ! Case of  35E-2 m/s < u* < 40E-2 m/s
      !  2 % < mode 1 < 5*ZPERC_FIN %
      !  2 % < mode 2 < 5*ZPERC_ACCU %
      !  95 % < mode 3 < 98%
      WHERE ((ZP_USTAR(:) >= 35E-2).AND.(ZP_USTAR(:) < 40E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           2.*ZPERC_FIN+3.*ZPERC_FIN * (ZP_USTAR(:) - 35E-2) / (40E-2 - 35E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           2.*ZPERC_ACCU+ 3.*ZPERC_ACCU * (ZP_USTAR(:) - 35E-2) / (40E-2 - 35E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           0.98 - (0.98 - 0.95) * (ZP_USTAR(:) - 35E-2) / (40E-2 - 35E-2) 
      ENDWHERE
      ! Case of  40E-2 m/s < u* < 55E-2 m/s
      !  5.*ZPERC_FIN % < mode 1 < 36.*ZPERC_FIN %
      !  5.*ZPERC_ACCU % < mode 2 < 36.*ZPERC_ACCU %
      !  64 % < mode 3 < 95 %
      WHERE ((ZP_USTAR(:) >= 40E-2).AND.(ZP_USTAR(:) < 55E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           5.*ZPERC_FIN + 31.*ZPERC_FIN * (ZP_USTAR(:) - 40E-2) / (55E-2 - 40E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           5.*ZPERC_ACCU + 31.*ZPERC_ACCU * (ZP_USTAR(:) - 40E-2) / (55E-2 - 40E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           0.95 - (0.95 - 0.64) * (ZP_USTAR(:) - 40E-2) / (55E-2 - 40E-2) 
      ENDWHERE
      ! Case of  55E-2 m/s < u* < 80E-2 m/s
      !  36.*ZPERC_FIN % < mode 1 < 56.*ZPERC_FIN %
      !  36.*ZPERC_ACCU % < mode 2 < 56.*ZPERC_ACCU %
      !  44  % < mode 3 < 64 %
      WHERE ((ZP_USTAR(:) >= 55E-2).AND.(ZP_USTAR(:) < 80E-2))
          ZP_MSS_FRC_SRC(:,1)  = &
           36.*ZPERC_FIN + 20.*ZPERC_FIN * (ZP_USTAR(:) - 55E-2) / (80E-2 - 55E-2) 
          ZP_MSS_FRC_SRC(:,2)  = &
           36.*ZPERC_ACCU + 20.*ZPERC_ACCU * (ZP_USTAR(:) - 55E-2) / (80E-2 - 55E-2) 
          ZP_MSS_FRC_SRC(:,3)  = &
           0.64 - (0.64 - 0.44) * (ZP_USTAR(:) - 55E-2) / (80E-2 - 55E-2) 
      ENDWHERE
      ! Case of  u* > 80E-2 m/s 
      !   mode 1 = 56.*ZPERC_FIN %
      !   mode 2 = 56.*ZPERC_ACCU %
      !   mode 3 = 44 %
      WHERE (ZP_USTAR(:) >= 80E-2)
          ZP_MSS_FRC_SRC(:,1)  = 56.*ZPERC_FIN 
          ZP_MSS_FRC_SRC(:,2)  = 56.*ZPERC_ACCU
          ZP_MSS_FRC_SRC(:,3)  = 0.44
      ENDWHERE

     ! Explicit mass fraction from u*
     DO JMODE=1,NDSTMDE
        ZP_SFDST_MDE(:,JMODE) = ZP_SFDST(:)  &!Total mass flux of dust
            *ZP_MSS_FRC_SRC(:,JORDER(JMODE))   !Fraction of dust going to each mode 
     ENDDO

 ELSE
       ! Alf parameterization
     DO JMODE=1,NDSTMDE
        ZP_SFDST_MDE(:,JMODE) = ZP_SFDST(:)  &!Total mass flux of dust
            *XMSS_FRC_SRC(JMODE)               !Fraction of dust going to each mode 
     ENDDO
 END IF

     !Transfer the fluxes to each tile
     CALL UNPACK_ISBA_DST(                   &
           JVEG,                               &!I Vegetation type in question 
           NSIZE_PATCH_DST(JVEG,KPATCH),      &!I Size of dust emitter vector
           NR_PATCH_DST(:,JVEG,KPATCH)    &!I Mask for vegetation vector to patch vector
           ) 
     
  ENDDO  !Loop on dust emitter vegetation
  
  !Average dust flux from the two vegetation "tiles"
  !Make sure you do this correctly so that area is OK.
  !Need to have this as kg/m2/sec from PATCH because
  !afterwards this is weighted by fraction of patch
  CALL AVG_FLUX_DST(NVEGNO_DST)
  IF (LHOOK) CALL DR_HOOK('COUPLING_DST_N',1,ZHOOK_HANDLE)
  

  !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  CONTAINS
    
    SUBROUTINE PACK_ISBA_DST(KSIZE,KMASK)

      INTEGER, INTENT(IN)    :: KSIZE  !Size of dust emitter vector
      INTEGER, INTENT(IN)    :: KMASK(KSIZE) !mask from patch vector to dust emitter vector
      
      INTEGER                 :: JJ          ! Counter in dust emitter vector
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      !Purpose: Allocate memory for a dust emitter surface vector, and 
      !Pack the patch vector into a dust emitter surface vector
      IF (LHOOK) CALL DR_HOOK('PACK_ISBA_DST',0,ZHOOK_HANDLE)
      ALLOCATE (ZP_CLAY(KSIZE))         ! [frc] fraction of clay
      ALLOCATE (ZP_MER10M(KSIZE))       ! [m/s] meridional wind at 2M
      ALLOCATE (ZP_PS(KSIZE))           ! [Pa] surface pressure
      ALLOCATE (ZP_QA(KSIZE))           ! [kg_{H2O}/kg_{air}] air specific humidity
      ALLOCATE (ZP_Q2M(KSIZE))          ! [kg_{H2O}/kg_{air}] 2M specific humidity
      ALLOCATE (ZP_HU2M(KSIZE))         ! [-] 2M relative humidity
      ALLOCATE (ZP_RHOA(KSIZE))         ! [kg/m3] atmospheric density
      ALLOCATE (ZP_RHOA_2M(KSIZE))      ! [kg/m3] density close to surface
      ALLOCATE (ZP_SAND(KSIZE))         ! [frc] fraction of sand
      ALLOCATE (ZP_SFDST(KSIZE))        ! [kg/m2/s] dust flux
      ALLOCATE (ZP_SFDST_MDE(KSIZE,NDSTMDE)) ![kg/m2/s] flux of dust per mode
      ALLOCATE (ZP_SFMER(KSIZE))        ! [m/s] wind friction speed meridional
      ALLOCATE (ZP_SFTH(KSIZE))         ! [W/m2] surface sensible heat flux
      ALLOCATE (ZP_SFTQ(KSIZE))         ! [kg/m2/s] water vapor flux
      ALLOCATE (ZP_SFZON(KSIZE))        ! [m/s] wind friction speed zonal
      ALLOCATE (ZP_TA(KSIZE))           ! [K] Atmospheric temperature
      ALLOCATE (ZP_TG(KSIZE))           ! [K] ground temperature
      ALLOCATE (ZP_T2M(KSIZE))          ! [K] 2M temperature
      ALLOCATE (ZP_U(KSIZE))            ! [m/s] wind speed in U direction
      ALLOCATE (ZP_UREF(KSIZE))         ! [m] reference height for wind
      ALLOCATE (ZP_USTAR(KSIZE))        ! [m/s] wind friction speed
      ALLOCATE (ZP_V(KSIZE))            ! [m/s] wind speed in V direction
      ALLOCATE (ZP_VMOD(KSIZE))         ! [m/s] Wind speed at atmospheric height
      ALLOCATE (ZP_WG(KSIZE))           ! [m3/m3] ground volumetric water content
      ALLOCATE (ZP_WIND10M(KSIZE))      ! [m/s] wind at 10M altitude
      ALLOCATE (ZP_WSAT(KSIZE))         ! [m3/m3] saturation liquid water content
      ALLOCATE (ZP_ZON10M(KSIZE))       ! [m/s] zonal wind at 2M
      ALLOCATE (ZP_ZREF(KSIZE))         ! [m] reference height for wind
      ALLOCATE (ZP_Z0_EROD(KSIZE))      ! [m] roughness length of erodible surface
      ALLOCATE (ZP_MSS_FRC_SRC((KSIZE),NDSTMDE))  ! [%] dust mode mass fraction
      ALLOCATE (ZP_CD(KSIZE))           !I [m] roughness length Z0 for model
      ALLOCATE (ZP_CD_DST(KSIZE))       ! drag coefficient uses by DEAD
      ALLOCATE (ZP_CDN(KSIZE))          ![-] drag coefficient neutral atm
      ALLOCATE (ZP_RI (KSIZE))          !I [-] Richardson number
      ALLOCATE (ZP_Z0H_WITH_SNOW(KSIZE)) ![frc] Z0 heat with snow
      

      DO JJ=1,KSIZE
         ZP_CLAY(JJ)   =    PCLAY     (KMASK(JJ))  
         ZP_PS(JJ)     =    PPS      (KMASK(JJ))
         ZP_QA(JJ)     =    PQA      (KMASK(JJ))
         ZP_RHOA(JJ)   =    PRHOA    (KMASK(JJ))
         ZP_SAND(JJ)   =    PSAND    (KMASK(JJ))
         ZP_SFTH(JJ)   =    PSFTH    (KMASK(JJ))
         ZP_SFTQ(JJ)   =    PSFTQ    (KMASK(JJ))
         ZP_TA(JJ)     =    PTA      (KMASK(JJ)) 
         ZP_TG(JJ)     =    PTG      (KMASK(JJ))
         ZP_U(JJ)      =    PU       (KMASK(JJ))
         ZP_UREF(JJ)   =    PUREF    (KMASK(JJ)) 
         ZP_V(JJ)      =    PV       (KMASK(JJ))
         ZP_WG(JJ)     =    PWG      (KMASK(JJ))
         ZP_WSAT(JJ)   =    PWSAT    (KMASK(JJ))                      
         ZP_ZREF(JJ)   =    PZREF    (KMASK(JJ))    
         ZP_CD(JJ)     =    PCD      (KMASK(JJ))
         ZP_RI(JJ)     =    PRI      (KMASK(JJ))
         ZP_Z0H_WITH_SNOW(JJ) =  PZ0H_WITH_SNOW(KMASK(JJ))
      ENDDO
      ZP_CD_DST     = 0.  ! output value from surface_cd
      ZP_CDN     = 0.  ! output value from surface_cd
      IF (LHOOK) CALL DR_HOOK('PACK_ISBA_DST',1,ZHOOK_HANDLE)

    END SUBROUTINE PACK_ISBA_DST

    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    SUBROUTINE UNPACK_ISBA_DST(KTILE,KSIZE,KMASK)

      INTEGER, INTENT(IN)   :: KTILE   !vegetation "tile" in patch
      INTEGER, INTENT(IN)   :: KSIZE   !Size of dust emitter vector
      INTEGER, INTENT(IN)   :: KMASK(KSIZE)  !patch-->dustemis translator

      INTEGER               :: JJ            !Counter for vector points
      INTEGER               :: JMODE   
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      !Unpack the flux of dust to a vector of full patch-length
      !and put it in the correct "tile". Here, "tile" corresponds to
      !dust emitter vegetation types
      IF (LHOOK) CALL DR_HOOK('UNPACK_ISBA_DST',0,ZHOOK_HANDLE)
      DO JMODE=1,NDSTMDE
         DO JJ=1,KSIZE
            ZSFDST_TILE(KMASK(JJ),KTILE,JMODE)=ZP_SFDST_MDE(JJ,JMODE)
         ENDDO
      ENDDO

      !Deallocate all the local dust emitter surface variables
      DEALLOCATE (ZP_CLAY)         ! [frc] fraction of clay
      DEALLOCATE (ZP_MER10M)       ! [m/s] meridional wind at 2M
      DEALLOCATE (ZP_PS)           ! [Pa] surface pressure
      DEALLOCATE (ZP_QA)           ! [kg_{H2O}/kg_{air}] air specific humidity
      DEALLOCATE (ZP_Q2M)          ! [kg_{H2O}/kg_{air}] 2M specific humidity
      DEALLOCATE (ZP_HU2M)         ! [-] 2M relative humidity
      DEALLOCATE (ZP_RHOA)         ! [kg/m3] atmospheric density
      DEALLOCATE (ZP_RHOA_2M)      ! [kg/m3] density close to surface
      DEALLOCATE (ZP_SAND)         ! [frc] fraction of sand
      DEALLOCATE (ZP_SFDST)        ! [kg/m2/s] dust flux
      DEALLOCATE (ZP_SFDST_MDE)    ! [kg/m2/s] mode-distributed dust flux
      DEALLOCATE (ZP_SFMER)        ! [m/s] wind friction speed meridional
      DEALLOCATE (ZP_SFTH)         ! [W/m2] surface sensible heat flux
      DEALLOCATE (ZP_SFTQ)         ! [kg/m2/s] water vapor flux
      DEALLOCATE (ZP_SFZON)        ! [m/s] wind friction speed zonal
      DEALLOCATE (ZP_TA)           ! [K] Atmospheric temperature
      DEALLOCATE (ZP_TG)           ! [K] ground temperature
      DEALLOCATE (ZP_T2M)          ! [K] 2M temperature
      DEALLOCATE (ZP_U)            ! [m/s] wind speed in U direction
      DEALLOCATE (ZP_UREF)         ! [m] reference height for wind
      DEALLOCATE (ZP_USTAR)        ! [m/s] wind friction speed
      DEALLOCATE (ZP_V)            ! [m/s] wind speed in V direction
      DEALLOCATE (ZP_VMOD)         ! [m/s] Wind speed at atmospheric height
      DEALLOCATE (ZP_WG)           ! [m3/m3] ground volumetric water content
      DEALLOCATE (ZP_WIND10M)      ! [m/s] wind at 10M altitude
      DEALLOCATE (ZP_WSAT)         ! [m3/m3] saturation liquid water content
      DEALLOCATE (ZP_ZON10M)       ! [m/s] zonal wind at 2M
      DEALLOCATE (ZP_ZREF)         ! [m] reference height for wind
      DEALLOCATE (ZP_Z0_EROD)      ! [m] roughness length of erodible surface
      DEALLOCATE (ZP_MSS_FRC_SRC)! [-] roughness length for heat with snow
      DEALLOCATE (ZP_CD)           !I [m] drag coefficient
      DEALLOCATE (ZP_CD_DST)       ! drag coefficient uses by DEAD
      DEALLOCATE (ZP_CDN)          ![-] drag coefficient neutral atm
      DEALLOCATE (ZP_RI )          !I [-] Richardson number
      DEALLOCATE (ZP_Z0H_WITH_SNOW)![frc] Z0 heat with snow
      IF (LHOOK) CALL DR_HOOK('UNPACK_ISBA_DST',1,ZHOOK_HANDLE)

    END SUBROUTINE UNPACK_ISBA_DST

    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    SUBROUTINE AVG_FLUX_DST(   &
          KTILE                  &! Number of different dust emitter vegetations
          ) 

      !Purpose: Average all fluxes from independent dust emitter surfaces (KTILE)
      !Remember: XP_VEGTYPE_PATCH is m^2_{emittersurface}/m^{nature}
      !The goal is to obtain PSFDST in kg_{dust}/m^2_{patch}

      !INPUT
      INTEGER, INTENT(IN)     :: KTILE                    ! Number of different dust emitter vegetation types

      !LOCAL
      INTEGER                 :: II                       ! Counter for points in patch-vector
      INTEGER                 :: JJ                       ! Counter for vegetation types
      INTEGER                 :: JMODE                    ! Counter for modes
      INTEGER                 :: JSV_IDX                  ! Index for scalar variable
      INTEGER                 :: NMOMENT                  ! Number of moments
      REAL                    :: VEGFRAC_IN_PATCH         ! fraction of total vegetation in this patch (m^2_{patch}/m^2_{nature})
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      !Remember: XP_VEGTYPE_PATCH is m^2_{emittersurface}/m^{nature}
      !The goal is to obtain PSFDST in kg_{dust}/m^2_{patch}

      !Start loop on modes
      IF (LHOOK) CALL DR_HOOK('AVG_FLUX_DST',0,ZHOOK_HANDLE)
      NMOMENT = INT(SIZE(PSFDST,2) / NDSTMDE)
      DO JMODE=1,NDSTMDE
         !Make sure dust mass emission is put in index 2, 5, 8 etc if 3 moments per mode
         !Make sure dust mass emission is put in index 2, 4, 6 etc if 2 moments per mode
         IF (NMOMENT == 1) THEN
         JSV_IDX = (JMODE-1)*NMOMENT + 1  !Counter for scalar variable
         ELSE
         JSV_IDX = (JMODE-1)*NMOMENT + 2  !Counter for scalar variable
         END IF
         
         !Start loop on number of dust emitter surfaces
         DO JJ=1,KTILE
            !Loop on points inside patch
            DO II=1,KI
               
               !Get sum of vegetation fraction in this patch
               !fxm: VERY BAD LOOP ORDER
               VEGFRAC_IN_PATCH=SUM(XP_VEGTYPE_PATCH(II,:))
               
               !Get production of flux by adding up the contribution 
               !from the different tiles (here, "tiles" are dust emitter surfaces)
               PSFDST(II,JSV_IDX) = PSFDST(II,JSV_IDX)     &![kg/m^2_{patch}/sec] dust flux per patch 
                     + (ZSFDST_TILE(II,JJ,JMODE)            &![kg/m^2_{emittersurface}/sec] Dust flux per surface area of dust emitter surface
                     * XP_VEGTYPE_PATCH(II,NVT_DST(JJ))     &![frc] m^2_{emittersurface}/m^2_{nature}
                     / VEGFRAC_IN_PATCH )                    ![frc] m^2_{patch}/m^2_{nature} 
            ENDDO !loop on point in patch
         ENDDO    !loop on different dust emitter surfaces
         

      ENDDO !Loop on modes
      IF (LHOOK) CALL DR_HOOK('AVG_FLUX_DST',1,ZHOOK_HANDLE)
      
    END SUBROUTINE AVG_FLUX_DST
    
  
END SUBROUTINE COUPLING_DST_n

