!##########################
MODULE MODI_VEGETATION_EVOL
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##########################
!
INTERFACE
!
    SUBROUTINE VEGETATION_EVOL(PRHOA, PTSUN,PTSTEP,                 &
                     PLAI,PVEG,PZ0,PALBNIR,PALBVIS,PALBUV,PEMIS,    &
                     PH_TREE,PBSLAI,PLAIMIN,PSEFOLD,                &
                     HPHOTO, PANFM, PANDAY, PANMAX,                 &
                     HALBEDO, PALBNIR_VEG, PALBVIS_VEG, PALBUV_VEG, &
                     PALBNIR_SOIL, PALBVIS_SOIL, PALBUV_SOIL,       &
                     PAOSIP,PAOSIM,PAOSJP,PAOSJM,                   &
                     PHO2IP,PHO2IM,PHO2JP,PHO2JM,                   &
                     PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,           &
                     PVEGTYPE,                                      &
                     PCE_NITRO, PCF_NITRO, PCNA_NITRO,              &
                     PBSLAI_NITRO, PGMES, PLAT, PTG, PTIME,         &
                     PBIOMASSTR2_LAST, PRESPBSTR, PRESPBSTR2,       &
                     PBIOMASS_LAST, PBIOMASSTR_LAST, TPSEED, TPREAP,&
                     HAGRIP, KMONTH, KDAY                           )
!
USE MODD_TYPE_DATE_SURF
!
REAL,                 INTENT(IN)    :: PTIME   ! current time since midnight
REAL,   DIMENSION(:), INTENT(IN)    :: PRHOA   ! air density
REAL,                 INTENT(IN)    :: PTSTEP  ! time step
REAL,   DIMENSION(:), INTENT(IN)    :: PTSUN   ! solar time since midnight (s)
!
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI    ! leaf area index (LAI) 
REAL,   DIMENSION(:), INTENT(INOUT) :: PVEG    ! vegetation fraction
REAL,   DIMENSION(:), INTENT(INOUT) :: PZ0     ! roughness length: momentum
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBNIR ! snow-free near-infra-red albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBVIS ! snow-free visible albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBUV  ! snow-free UV albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PEMIS   ! snow-free emissivity
!
LOGICAL                             :: HAGRIP  ! agricultural practices
CHARACTER(LEN=3),     INTENT(IN)    :: HPHOTO  ! type of photosynthesis
!                                              ! 'NON'
!                                              ! 'AGS'
!                                              ! 'LAI'
!                                              ! 'LST'
!                                              ! 'AST'
!                                              ! 'NIT'
REAL,   DIMENSION(:), INTENT(IN)    :: PSEFOLD ! e-folding time for senescence (s)
REAL,   DIMENSION(:), INTENT(IN)    :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN)    :: PH_TREE ! height of trees
REAL,   DIMENSION(:), INTENT(IN)    :: PBSLAI  ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN)    :: PLAIMIN ! minimum LAI
REAL, DIMENSION(:,:), INTENT(IN)    :: PVEGTYPE! fraction of each vegetation type
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM   ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PANDAY  ! daily net CO2 assimilation
!
REAL,   DIMENSION(:), INTENT(IN) :: PCE_NITRO ! leaf aera ratio sensibility to nitrogen concentration (10**2 m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCF_NITRO ! lethal minimum value of leaf aera ratio (m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCNA_NITRO ! nitrogen concentration of active biomass (%)
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI_NITRO ! ratio of biomass to LAI
!
REAL,   DIMENSION(:), INTENT(IN) :: PGMES ! mesophyll conductance (m s-1)
REAL,   DIMENSION(:), INTENT(IN) :: PLAT !latitude of each grid point
REAL, DIMENSION(:,:), INTENT(IN) :: PTG ! soil layer average temperatures (K)

REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR2_LAST ! total dry below-ground structural biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR ! respiration of above-ground structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR2 ! respiration of deep structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASS_LAST ! biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR_LAST ! total dry above-ground structural biomass of day-1
!
TYPE (DATE_TIME),   DIMENSION(:), INTENT(IN) :: TPSEED ! seeding date
TYPE (DATE_TIME),   DIMENSION(:), INTENT(IN) :: TPREAP ! reaping date
INTEGER, INTENT(IN)                 :: KMONTH  ! current month
INTEGER, INTENT(IN)                 :: KDAY    ! current day
!
CHARACTER(LEN=4),     INTENT(IN)    :: HALBEDO ! albedo type
!                                              ! 'DRY ' 
!                                              ! 'EVOL' 
!                                              ! 'WET ' 
!                                              ! 'USER'
REAL,   DIMENSION(:), INTENT(IN)    :: PALBVIS_VEG ! visible, near infra-red and UV
REAL,   DIMENSION(:), INTENT(IN)    :: PALBNIR_VEG ! albedo of the vegetation
REAL,   DIMENSION(:), INTENT(IN)    :: PALBUV_VEG  !
REAL,   DIMENSION(:), INTENT(IN)    :: PALBVIS_SOIL! visible, near infra-red and UV
REAL,   DIMENSION(:), INTENT(IN)    :: PALBNIR_SOIL! soil albedo
REAL,   DIMENSION(:), INTENT(IN)    :: PALBUV_SOIL !

REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
!
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
!
END SUBROUTINE VEGETATION_EVOL
!
END INTERFACE
!
END MODULE MODI_VEGETATION_EVOL
!   ###############################################################
    SUBROUTINE VEGETATION_EVOL(PRHOA, PTSUN,PTSTEP,                 &
                     PLAI,PVEG,PZ0,PALBNIR,PALBVIS,PALBUV,PEMIS,    &
                     PH_TREE,PBSLAI,PLAIMIN,PSEFOLD,                &
                     HPHOTO, PANFM, PANDAY,PANMAX,                  &
                     HALBEDO, PALBNIR_VEG, PALBVIS_VEG, PALBUV_VEG, &
                     PALBNIR_SOIL, PALBVIS_SOIL, PALBUV_SOIL,       &
                     PAOSIP,PAOSIM,PAOSJP,PAOSJM,                   &
                     PHO2IP,PHO2IM,PHO2JP,PHO2JM,                   &
                     PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,           &
                     PVEGTYPE,                                      &
                     PCE_NITRO, PCF_NITRO, PCNA_NITRO,              &
                     PBSLAI_NITRO, PGMES, PLAT, PTG, PTIME,         &
                     PBIOMASSTR2_LAST, PRESPBSTR, PRESPBSTR2,       &
                     PBIOMASS_LAST, PBIOMASSTR_LAST, TPSEED, TPREAP,&
                     HAGRIP, KMONTH, KDAY                           )
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ###############################################################
!!****  *VEGETATION EVOL*
!!
!!    PURPOSE
!!    -------
!
!     performs the time evolution of vegetation parameters
!     at solar midnight in the case of interactive vegetation (ISBA-Ags)
!              
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    none
!!
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	V. Masson          * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/03/03 
!!      P. Le Moigne 12/2004: NIT version 
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODI_ALBEDO
!
USE MODI_LAILOSS
USE MODI_NITRO_DECLINE
USE MODI_LAIGAIN
USE MODI_EMIS_FROM_VEG
USE MODI_VEG_FROM_LAI
USE MODI_Z0V_FROM_LAI
USE MODI_ISBA_SUBSCALE_Z0EFF
USE MODD_CSTS, ONLY : XDAY
USE MODD_TYPE_DATE_SURF
USE MODD_SURF_PAR
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL,                 INTENT(IN)    :: PTIME   ! current time since midnight
REAL,   DIMENSION(:), INTENT(IN)    :: PRHOA   ! air density
REAL,                 INTENT(IN)    :: PTSTEP  ! time step
REAL,   DIMENSION(:), INTENT(IN)    :: PTSUN   ! solar time since midnight (s)
!
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI    ! leaf area index (LAI) 
REAL,   DIMENSION(:), INTENT(INOUT) :: PVEG    ! vegetation fraction
REAL,   DIMENSION(:), INTENT(INOUT) :: PZ0     ! roughness length: momentum
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBNIR ! snow-free near-infra-red albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBVIS ! snow-free visible albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PALBUV  ! snow-free UV albedo
REAL,   DIMENSION(:), INTENT(INOUT) :: PEMIS   ! snow-free emissivity
!
LOGICAL                             :: HAGRIP  ! agricultural practices
CHARACTER(LEN=3),     INTENT(IN)    :: HPHOTO  ! type of photosynthesis
!                                              ! 'NON'
!                                              ! 'AGS'
!                                              ! 'LAI'
REAL,   DIMENSION(:), INTENT(IN)    :: PSEFOLD ! e-folding time for senescence (s)
REAL,   DIMENSION(:), INTENT(IN)    :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN)    :: PH_TREE ! height of trees
REAL,   DIMENSION(:), INTENT(IN)    :: PBSLAI  ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN)    :: PLAIMIN ! minimum LAI
REAL, DIMENSION(:,:), INTENT(IN)    :: PVEGTYPE! fraction of each vegetation type
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM   ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PANDAY  ! daily net CO2 assimilation
!
REAL,   DIMENSION(:), INTENT(IN) :: PCE_NITRO ! leaf aera ratio sensibility to nitrogen concentration (10**2 m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCF_NITRO ! lethal minimum value of leaf aera ratio (m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCNA_NITRO ! nitrogen concentration of active biomass (%)
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI_NITRO ! ratio of biomass to LAI
!
REAL,   DIMENSION(:), INTENT(IN) :: PGMES ! mesophyll conductance (m s-1)
REAL,   DIMENSION(:), INTENT(IN) :: PLAT !latitude of each grid point
REAL, DIMENSION(:,:), INTENT(IN) :: PTG ! soil layer average temperatures (K)

REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR2_LAST ! total dry below-ground structural biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR ! respiration of above-ground structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR2 ! respiration of deep structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASS_LAST ! biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR_LAST ! total dry above-ground structural biomass of day-1
!
TYPE (DATE_TIME),   DIMENSION(:), INTENT(IN) :: TPSEED ! seeding date
TYPE (DATE_TIME),   DIMENSION(:), INTENT(IN) :: TPREAP ! reaping date
INTEGER, INTENT(IN)                 :: KMONTH  ! current month
INTEGER, INTENT(IN)                 :: KDAY    ! current day
!
CHARACTER(LEN=4),     INTENT(IN)    :: HALBEDO ! albedo type
!                                              ! 'DRY ' 
!                                              ! 'EVOL' 
!                                              ! 'WET ' 
!                                              ! 'USER'
REAL,   DIMENSION(:), INTENT(IN)    :: PALBVIS_VEG ! visible, near infra-red and UV
REAL,   DIMENSION(:), INTENT(IN)    :: PALBNIR_VEG ! albedo of the vegetation
REAL,   DIMENSION(:), INTENT(IN)    :: PALBUV_VEG  !
REAL,   DIMENSION(:), INTENT(IN)    :: PALBVIS_SOIL! visible, near infra-red and UV
REAL,   DIMENSION(:), INTENT(IN)    :: PALBNIR_SOIL! soil albedo
REAL,   DIMENSION(:), INTENT(IN)    :: PALBUV_SOIL !

REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
!
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
!*      0.2    declarations of local variables
!
REAL,    DIMENSION(SIZE(PLAI)) :: ZBIOMASS ! total dry canopy biomass 
LOGICAL, DIMENSION(SIZE(PLAI)) :: GMASK    ! mask where evolution occurs
LOGICAL                        :: GTMPMASK
!
!-----------------------------------------------------------------
!
!*      1.     Interactive vegetation
!              ----------------------
!
! Mask where vegetation evolution is performed (just before solar midnight)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('VEGETATION_EVOL',0,ZHOOK_HANDLE)
GTMPMASK = ( PTIME - PTSTEP < 0. ) .AND. ( PTIME >= 0. )
GMASK(:) = GTMPMASK
!
!  LAI daily mortality and assimilation
IF (HPHOTO /= 'NIT') THEN

   CALL LAILOSS(PRHOA, PLAI,PSEFOLD,PANMAX,PANFM,  &
                GMASK,PBSLAI,ZBIOMASS, PVEG        )
   CALL LAIGAIN(GMASK,ZBIOMASS,PLAI,PBSLAI,PLAIMIN,PANDAY, PVEG)

ELSE

   CALL NITRO_DECLINE(GMASK,PTSTEP,PCE_NITRO,PCF_NITRO,PCNA_NITRO, &
                      PBSLAI_NITRO,PSEFOLD,PGMES,PANMAX,           &
                      PLAT,PH_TREE,PLAIMIN,                        &
                      PVEGTYPE,PTG,PANFM,PLAI,PZ0,                 &
                      PVEG,PRHOA, PBIOMASSTR2_LAST,PRESPBSTR,      &
                      PRESPBSTR2,PBIOMASS_LAST,ZBIOMASS,           &
                      PBIOMASSTR_LAST                              )
   CALL LAIGAIN(GMASK,ZBIOMASS,PLAI,PBSLAI_NITRO,PLAIMIN,PANDAY, PVEG)

ENDIF
!
IF (HAGRIP) THEN
   IF (HPHOTO == 'NIT') THEN
      WHERE ( TPSEED(:)%TDATE%MONTH /= NUNDEF .AND.                               &
                 ( KMONTH < TPSEED(:)%TDATE%MONTH .OR.                            & 
                   (KMONTH == TPSEED(:)%TDATE%MONTH .AND. KDAY < TPSEED(:)%TDATE%DAY) ) )
            PLAI(:)             = PLAIMIN
            ZBIOMASS(:)         = PLAI(:)*PBSLAI_NITRO(:)  
            PBIOMASSTR2_LAST(:) = 0.0
            PRESPBSTR(:)        = 0.0
            PRESPBSTR2(:)       = 0.0
            PBIOMASS_LAST(:)    = 0.0
            PBIOMASSTR_LAST(:)  = 0.0
      END WHERE
      WHERE ( TPREAP(:)%TDATE%MONTH /= NUNDEF .AND.                               &
                 ( KMONTH > TPREAP(:)%TDATE%MONTH .OR.                            & 
                   (KMONTH == TPREAP(:)%TDATE%MONTH .AND. KDAY >= TPREAP(:)%TDATE%DAY) ) )
            PLAI(:)             = PLAIMIN
            ZBIOMASS(:)         = PLAI(:)*PBSLAI_NITRO(:)  
            PBIOMASSTR2_LAST(:) = 0.0
            PRESPBSTR(:)        = 0.0
            PRESPBSTR2(:)       = 0.0
            PBIOMASS_LAST(:)    = 0.0
            PBIOMASSTR_LAST(:)  = 0.0
      END WHERE
   ELSE
      WHERE ( TPSEED(:)%TDATE%MONTH /= NUNDEF .AND.                               &
                 ( KMONTH < TPSEED(:)%TDATE%MONTH .OR.                            & 
                   (KMONTH == TPSEED(:)%TDATE%MONTH .AND. KDAY < TPSEED(:)%TDATE%DAY) ) )
            PLAI(:)             = PLAIMIN
            ZBIOMASS(:)         = PLAI(:)*PBSLAI
      END WHERE
      WHERE ( TPREAP(:)%TDATE%MONTH /= NUNDEF .AND.                               &
                 ( KMONTH > TPREAP(:)%TDATE%MONTH .OR.                            & 
                   (KMONTH == TPREAP(:)%TDATE%MONTH .AND. KDAY >= TPREAP(:)%TDATE%DAY) ) )
            PLAI(:)             = PLAIMIN
            ZBIOMASS(:)         = PLAI(:)*PBSLAI
      END WHERE
   ENDIF

END IF
!
! Evolution of vegetation fraction and roughness length due to LAI change
WHERE( GMASK(:) .AND. PVEG(:) > 0. )
  PZ0 (:) = Z0V_FROM_LAI(PLAI(:),PH_TREE(:),PVEGTYPE(:,:)) 
  PVEG(:) = VEG_FROM_LAI(PLAI(:),PVEGTYPE(:,:))
!
! Evolution of radiative parameters due to vegetation fraction change
  PEMIS(:)= EMIS_FROM_VEG(PVEG,PVEGTYPE)
END WHERE
!
CALL ALBEDO(HALBEDO,                                  &
            PALBVIS_VEG,PALBNIR_VEG,PALBUV_VEG,PVEG,  &
            PALBVIS_SOIL,PALBNIR_SOIL,PALBUV_SOIL,    &
            PALBVIS,PALBNIR,PALBUV,                   &
            OMASK=GMASK                               )
!
! Evolution of effective roughness length due to new surface roughness length
!
CALL SUBSCALE_Z0EFF(PAOSIP,PAOSIM,PAOSJP,PAOSJM,         &
                    PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0,     &
                    PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM, &
                    OMASK=GMASK                          )
!
!-----------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('VEGETATION_EVOL',1,ZHOOK_HANDLE)
END SUBROUTINE VEGETATION_EVOL
