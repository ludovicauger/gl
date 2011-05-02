!     ######spl
MODULE MODI_NITRO_DECLINE
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##################!
INTERFACE
!
SUBROUTINE NITRO_DECLINE(OMASK,PTSTEP,PCE_NITRO,PCF_NITRO,    &
     PCNA_NITRO,PBSLAI_NITRO,PSEFOLD,PGMES,PANMAX,PLAT,PH_TREE,PLAIMIN,       &
     PVEGTYPE,PTG,PANFM,PLAI,PZ0,PVEG,PRHOA,                                  &
     PBIOMASSTR2_LAST,PRESPBSTR,PRESPBSTR2,PBIOMASS_LAST,PBIOMASS,            &
     PBIOMASSTR_LAST)
!
!
LOGICAL,DIMENSION(:),INTENT(IN):: OMASK    ! where solar time since midnight (s)
!
REAL,                 INTENT(IN) :: PTSTEP ! time step
!
REAL,   DIMENSION(:), INTENT(IN) :: PCE_NITRO ! leaf aera ratio sensibility to nitrogen concentration (10**2 m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCF_NITRO ! lethal minimum value of leaf aera ratio (m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCNA_NITRO ! nitrogen concentration of active biomass (%)
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI_NITRO ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN) :: PSEFOLD ! e-folding time for senescence (days)
REAL,   DIMENSION(:), INTENT(IN) :: PGMES ! mesophyll conductance (m s-1)
REAL,   DIMENSION(:), INTENT(IN) :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN) :: PLAT !latitude of each grid point
REAL,   DIMENSION(:), INTENT(IN) :: PH_TREE ! height of trees
REAL,   DIMENSION(:), INTENT(IN) :: PLAIMIN ! minimum LAI
REAL, DIMENSION(:,:), INTENT(IN) :: PVEGTYPE ! fraction of each vegetation
REAL, DIMENSION(:,:), INTENT(IN) :: PTG ! soil layer average temperatures (K)
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI ! leaf area index (LAI) 
REAL,   DIMENSION(:), INTENT(INOUT) :: PZ0 ! vegetation roughness length: momentum
REAL,   DIMENSION(:), INTENT(INOUT) :: PVEG ! vegetation fraction
REAL,DIMENSION(:),INTENT(IN):: PRHOA
!                                           ! PRHOA = air density
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR2_LAST ! total dry below-ground structural biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR ! respiration of above-ground structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR2 ! respiration of deep structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASS_LAST ! biomass of day-1
REAL,   DIMENSION(:), INTENT(OUT)   :: PBIOMASS ! active biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR_LAST ! total dry above-ground structural biomass of day-1
!
END SUBROUTINE NITRO_DECLINE
END INTERFACE
!
END MODULE MODI_NITRO_DECLINE
!
SUBROUTINE NITRO_DECLINE(OMASK,PTSTEP,PCE_NITRO,PCF_NITRO,PCNA_NITRO, &
     PBSLAI_NITRO,PSEFOLD,PGMES,PANMAX,PLAT,PH_TREE,PLAIMIN,                    &
     PVEGTYPE,PTG,PANFM,PLAI,PZ0,PVEG,PRHOA,                                    &
     PBIOMASSTR2_LAST,PRESPBSTR,PRESPBSTR2,PBIOMASS_LAST,PBIOMASS,              &
     PBIOMASSTR_LAST) 
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!   ###############################################################
!!**  NITRO_DECLINE 
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!     Calvet and Soussana  (2001)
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
!! Calvet and Soussana (2001), "Modelling CO2-enrichment effects using an
!! interactive vegetation SVAT scheme", Agricultural and Forest Meteorology, Vol. 108
!! pp. 129-152
!!      
!!    AUTHOR
!!    ------
!!
!!	A. Boone           * Meteo-France *
!!      V. Rivalland
!!      (following Belair)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    27/01/03 
!!
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CO2V_PAR
USE MODD_CSTS
!
USE MODI_VEG_FROM_LAI
USE MODI_Z0V_FROM_LAI


!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL,DIMENSION(:),INTENT(IN):: OMASK    ! where solar time since midnight (s)
!
REAL,                 INTENT(IN) :: PTSTEP ! time step
!
REAL,   DIMENSION(:), INTENT(IN) :: PCE_NITRO ! leaf aera ratio sensibility to nitrogen concentration (10**2 m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCF_NITRO ! lethal minimum value of leaf aera ratio (m2 kg-1)
REAL,   DIMENSION(:), INTENT(IN) :: PCNA_NITRO ! nitrogen concentration of active biomass (%)
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI_NITRO ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN) :: PSEFOLD ! e-folding time for senescence (days)
REAL,   DIMENSION(:), INTENT(IN) :: PGMES ! mesophyll conductance (m s-1)
REAL,   DIMENSION(:), INTENT(IN) :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN) :: PLAT !latitude of each grid point
REAL,   DIMENSION(:), INTENT(IN) :: PH_TREE ! height of trees
REAL,   DIMENSION(:), INTENT(IN) :: PLAIMIN ! minimum LAI
REAL, DIMENSION(:,:), INTENT(IN) :: PVEGTYPE ! fraction of each vegetation
REAL, DIMENSION(:,:), INTENT(IN) :: PTG ! soil layer average temperatures (K)
!
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI ! leaf area index (LAI) 
REAL,   DIMENSION(:), INTENT(INOUT) :: PZ0 ! vegetation roughness length: momentum
REAL,   DIMENSION(:), INTENT(INOUT) :: PVEG ! vegetation fraction
REAL,DIMENSION(:),INTENT(IN):: PRHOA
!                                           ! PRHOA = air density
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR2_LAST ! total dry below-ground structural biomass of day-1
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR ! respiration of above-ground structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PRESPBSTR2 ! respiration of deep structural biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASS_LAST ! biomass of day-1
REAL,   DIMENSION(:), INTENT(OUT)   :: PBIOMASS ! active biomass
REAL,   DIMENSION(:), INTENT(INOUT) :: PBIOMASSTR_LAST ! total dry above-ground structural biomass of day-1
!*      0.2    declarations of local variables
!
REAL,    DIMENSION(SIZE(PLAI))  :: ZXSEFOLD ! e-folding time for senescence corrected (days)
REAL,    DIMENSION(SIZE(PLAI))  :: ZLAIB_NITRO ! LAI correction parameter used in sefold calculation
REAL,    DIMENSION(SIZE(PLAI))  :: ZBIOMASSTOTLIM ! 
REAL,    DIMENSION(SIZE(PLAI))  :: ZMORTBACT, ZMORTBSTR, ZMORTBSTR2 ! mortalities 
REAL,    DIMENSION(SIZE(PLAI))  :: ZASSIM,ZXM,ZSTORAGE ! 
REAL,    DIMENSION(SIZE(PLAI))  :: ZCC_NITRO, ZCA_NITRO ! 
REAL,    DIMENSION(SIZE(PLAI))  :: ZBIOMASSTOT ! total dry canopy biomass
REAL,    DIMENSION(SIZE(PLAI))  :: ZBIOMASSTR ! total dry above-ground structural biomass
REAL,    DIMENSION(SIZE(PLAI))  :: ZBIOMASSTR2 ! total dry below-ground structural biomass

!
!-----------------------------------------------------------------
! Initialize:
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('NITRO_DECLINE',0,ZHOOK_HANDLE)
ZXSEFOLD(:)         = 0.0
ZLAIB_NITRO(:)      = 0.0
ZBIOMASSTOTLIM(:)   = 0.0
ZMORTBACT(:)        = 0.0
ZMORTBSTR(:)        = 0.0
ZMORTBSTR2(:)       = 0.0
ZASSIM(:)           = 0.0
ZXM(:)              = 0.0
ZSTORAGE(:)         = 0.0
ZCC_NITRO(:)        = 0.0
ZCA_NITRO(:)        = 0.0
ZBIOMASSTOT(:)      = 0.0
ZBIOMASSTR(:)       = 0.0
ZBIOMASSTR2(:)      = 0.0
!
!-----------------------------------------------------------------
!
! current biomass value:
!
PBIOMASS(:)         = PLAI(:)*PBSLAI_NITRO(:)

!
!
!*****************************************************************
!
! Plant NITROGEN DECLINE THEORY
! daily biomass and Nitrogen Budget:
! Once a day (at midnight),repartition of
! net assimilation and mortality in different 
! biomass compartments:
! ----------------------------------------
!
! compute time for signaling end of day:

WHERE( OMASK(:) )

!*****************************************************************
! coef c for biomass in kg/m2
!
  ZCC_NITRO(:) = XCC_NIT/10.**XCA_1x_CO2_NIT

  ZCA_NITRO(:) = XCA_1x_CO2_NIT
!
!*****************************************************************
! limited total biomass when structure biomass=0
!
  ZBIOMASSTOTLIM(:) = ZCC_NITRO(:)**(1.0/ZCA_NITRO(:))
!
! Deep structural biomass
!
  ZBIOMASSTR2(:) = PBIOMASSTR2_LAST(:)
!
!
  ZLAIB_NITRO(:) = MAX( 5.76-0.64*ATAN(ABS(PLAT(:))*XPI/180.),3.8 )
!
! senesence: avoid possible but unlikely division by zero:
!


  ZXSEFOLD(:) = PSEFOLD(:)*MIN(1.0, PANFM(:)/PANMAX(:))*   &
       MAX(((PGMES(:)*1000.)**0.321)*PLAI(:)/ZLAIB_NITRO(:),1.)/XDAY
!
  ZXSEFOLD(:) = SIGN(MAX(5.,ABS(ZXSEFOLD(:))), ZXSEFOLD(:))
!
! senesence of active biomass
!
  ZXM(:) = MIN(PBIOMASS(:)-PLAIMIN(:)*PBSLAI_NITRO(:), &
           PBIOMASS(:)*(1.0-EXP(-1.0/ZXSEFOLD(:))))
!
! avoid negative values due to computation precision
!
  ZXM(:) = MAX(ZXM(:),0.0)
!
! Daily active biomass assimilation
!
  ZASSIM(:) = PBIOMASS(:) - PBIOMASS_LAST(:) 
!
  PBIOMASS(:) = PBIOMASS(:) - ZXM(:)
!
! senesence of deep-structural biomass
!
  ZMORTBSTR2(:) = ZBIOMASSTR2(:)*(1.0-EXP(-1.0/PSEFOLD(:)))
!
END WHERE
!
WHERE( (OMASK(:)) .AND. (PBIOMASS(:) >= PBIOMASS_LAST(:)) )
!
! the growth allometric law is applied
! repartition of total biomass
!
   ZBIOMASSTOT(:) = MAX(PBIOMASS(:),(PBIOMASS(:)/ZCC_NITRO(:))**(1.0/(1.0-ZCA_NITRO(:))))
!
! above-ground structure biomass increment and storage
!
   ZBIOMASSTR(:)  = ZBIOMASSTOT(:)-PBIOMASS(:)
   ZMORTBSTR(:)   = ZBIOMASSTR(:)*(1.0-EXP(-1.0/PSEFOLD(:)))
   ZSTORAGE(:)    = ZBIOMASSTR(:)-PBIOMASSTR_LAST(:)+ZMORTBSTR(:)+PRESPBSTR(:)
!
END WHERE
!
WHERE( (OMASK(:)) .AND. (PBIOMASS(:) < PBIOMASS_LAST(:)) )
!
! the structural biomass dies exponetially at the lowest rate
!
   ZSTORAGE(:)    = 0.0
   ZMORTBSTR(:)   = PBIOMASSTR_LAST(:)*(1.0-EXP(-1.0/PSEFOLD(:)))
   ZBIOMASSTR(:)  = PBIOMASSTR_LAST(:)-ZMORTBSTR(:)-PRESPBSTR(:)
!
!  Avoid negative values of biomass
!  No test on ZMORTBSTR as it is not used after, or recalculated
!  No test on PRESPBSTR as it should be smaller than PBIOMASSTR_LAST,
!  otherwise there are irrealistic values of temperature 
!
   ZBIOMASSTR(:)  = MAX(ZBIOMASSTR(:),0.0)
!
   ZBIOMASSTOT(:) = PBIOMASS(:)+ZBIOMASSTR(:)
!
END WHERE
!
! flow to the deep structural biomass
!
WHERE(OMASK(:) )
   ZBIOMASSTR2(:) = ZBIOMASSTR2(:)-MIN(ZSTORAGE(:),0.0)
   ZSTORAGE(:)   = MAX(0.0,ZSTORAGE(:))
END WHERE
!
! Alternative formulation of mortality
! Active biomass mortality = structural storage
!
WHERE( ZSTORAGE(:) > ZXM(:) .AND. OMASK(:) )
!
   ZMORTBSTR(:)   = PBIOMASSTR_LAST(:)*(1.0 - EXP(-1.0/PSEFOLD(:)))
   ZBIOMASSTOT(:) = PBIOMASS_LAST(:) + PBIOMASSTR_LAST(:) + ZASSIM(:) - ZMORTBSTR(:) - PRESPBSTR(:)
   PBIOMASS(:)    = ZCC_NITRO(:)*(ZBIOMASSTOT(:)**(1.0-ZCA_NITRO(:)))
   ZBIOMASSTR(:)  = ZBIOMASSTOT(:) - PBIOMASS(:)
   ZXM(:)         = PBIOMASS_LAST(:) + ZASSIM(:) - PBIOMASS(:)
   ZSTORAGE(:)    = ZBIOMASSTR(:) - PBIOMASSTR_LAST(:) + ZMORTBSTR(:) + PRESPBSTR(:)
!
END WHERE
!
WHERE(OMASK(:) )
  ZMORTBACT(:)    = MAX(0.0, ZXM(:) - ZSTORAGE(:))
END WHERE
!
! emergency deep structural biomass
!
WHERE( (ZBIOMASSTOT(:) <= ZBIOMASSTOTLIM(:)) .AND. (ZXSEFOLD(:) > 1.0) &
     .AND. (OMASK(:)) )
!
  ZBIOMASSTR2(:)  = ZBIOMASSTR2(:) + ZMORTBACT(:)
!
END WHERE
!
WHERE(OMASK(:))
!
! Deep structural decline
!
  ZBIOMASSTR2(:) = ZBIOMASSTR2(:) - ZMORTBSTR2(:) - PRESPBSTR2(:)
! 
! Avoid negative values of biomass
! No test on ZMORTBSTR2 as it is not used after
! No test on PRESPBSTR2 as it should be smaller than PBIOMASSTR2_LAST,
! otherwise there are irrealistic values of temperature 
!
  ZBIOMASSTR2(:) = MAX(ZBIOMASSTR2(:),0.0)
!
! re-initialisation of biomass compartments values: X(day) <-- X(day-1)
!
  PBIOMASS_LAST(:)    = PBIOMASS(:)
  PBIOMASSTR_LAST(:)  = ZBIOMASSTR(:)
  PBIOMASSTR2_LAST(:) = ZBIOMASSTR2(:)
!
! re-initialisation of respiration ,mortality and assimilation terms
!
  PRESPBSTR(:)  = 0.0
  PRESPBSTR2(:) = 0.0
  PANFM(:)      = 0.0
!
END WHERE
!
! respiration of above-ground and deep structural biomass
!
PRESPBSTR(:)  = PRESPBSTR(:)  + PBIOMASSTR_LAST(:) *XRESPFACTOR_NIT &
     *2.0**((PTG(:,1)-XTT-25.)/10.0)*PTSTEP
PRESPBSTR2(:) = PRESPBSTR2(:) + PBIOMASSTR2_LAST(:)*XRESPFACTOR_NIT &
     *2.0**((PTG(:,2)-XTT-25.)/10.0)*PTSTEP
!
!
IF (LHOOK) CALL DR_HOOK('NITRO_DECLINE',1,ZHOOK_HANDLE)
END SUBROUTINE NITRO_DECLINE
