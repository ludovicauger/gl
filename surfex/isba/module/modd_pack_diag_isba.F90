!######################
MODULE MODD_PACK_DIAG_ISBA
!######################
!
!!****  *MODD_PACK_DIAG_ISBA - declaration of packed diagnostics for ISBA scheme
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004
!!      Modified       10/2004 by P. Le Moigne: add Halstead coefficient
!
!*       0.   DECLARATIONS
!             ------------
!
!
IMPLICIT NONE
!------------------------------------------------------------------------------
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RNSNOW    ! net radiative flux from snow (ISBA-ES:3-L)    (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HSNOW     ! sensible heat flux from snow (ISBA-ES:3-L)    (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HPSNOW    ! heat release from rainfall (ISBA-ES:3-L)      (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SMELTFLUX ! energy removed from soil/vegetation surface
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUXSNOW ! net surface energy flux into snowpack      
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_USTARSNOW ! friction velocity  over snow 
!                                               ! (ISBA-ES:3-L)                                 (m/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GRNDFLUX  ! soil/snow interface heat flux (ISBA-ES:3-L)   (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SRSFC     ! snowfall over snowpack (ISBA-ES:3-L)          (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RRSFC     ! rainfall over snowpack (ISBA-ES:3-L)          (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LESL      ! snowpack evaporation (ISBA-ES:3-L)            (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CDSNOW    ! snow drag coefficient (ISBA-ES:3-L)           (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CHSNOW    ! heat turbulent transfer coefficient 
!                                               ! (ISBA-ES:3-L)                                 (-)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWTEMP  ! snow temperature profile (ISBA-ES:3-L)        (K)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWLIQ   ! snow liquid water profile (ISBA-ES:3-L)       (m)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWDZ    ! snow layer thicknesses                        (m)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWHMASS ! heat content change due to mass
!                                               ! changes in snowpack: for budget
!                                               ! calculations only. (ISBA-ES:3-L)              (J/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RN_ISBA   ! net radiative flux from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_H_ISBA    ! sensible heat flux from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEG_ISBA  ! baresoil evaporation from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEGI_ISBA ! baresoil sublimation from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEV_ISBA  ! total evapotranspiration from vegetation over 
!                                               ! snow-free surface (ISBA-ES:3-L)               (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LETR_ISBA ! transpiration from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_USTAR_ISBA! friction velocity from snow-free 
!                                               ! surface (ISBA-ES:3-L)                         (m/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LER_ISBA  ! evaporation from canopy water interception 
!                                               ! store over snow-free surface (ISBA-ES:3-L)    (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LE_ISBA   ! latent heat flux from snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUX_ISBA! net energy flux into the snow-free surface 
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MELTADV   ! advective energy from snow melt water 
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CH        ! thermal diffusion coefficient                 (W/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CE        ! transfer coefficient for vapor                (W/s/K)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CD        ! drag coefficient                              (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CDN       ! neutral drag coefficient                      (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RI        ! Bulk-Richardson number                        (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HU        ! area averaged surface humidity coefficient    (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HUG       ! baresoil surface humidity coefficient         (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HV        ! Halstead coefficient                          (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PSN       ! fraction of the grid covered by snow          (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PSNG      ! fraction of the the bare ground covered by 
!                                               ! snow                                          (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PSNV      ! fraction of the the vegetation covered by snow(-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PSNV_A    ! fraction of the the vegetation covered by snow for EBA scheme(-)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBT      ! Total Albedo                                  (-)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RN        ! net radiation at surface                      (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_H         ! sensible heat flux                            (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEG       ! baresoil evaporation                          (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEGI      ! baresoil sublimation                          (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEV       ! total evapotranspiration from vegetation      (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LES       ! snow sublimation                              (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LER       ! evaporation from canopy water interception 
!                                               ! store                                         (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LETR      ! transpiration                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_EVAP      ! evapotranspiration                            (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUX     ! net soil-vegetation flux                      (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RESTORE   ! surface energy budget restore term            (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_DRAIN     ! soil drainage flux                            (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RUNOFF    ! sub-grid and supersaturation runoff           (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MELT      ! melting rate of the snow                      (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB ! snow-free global albedo                    (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB_VEG ! snow-free global  albedo of vegetation
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB_SOIL! snow-free soil albedo
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0_WITH_SNOW ! total roughness length (including snow)    (m)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0H_WITH_SNOW! roughness length for heat (including snow) (m)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0EFF     ! effective roughness length (with relief added)(m)
!
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_IACAN     ! PAR in the canopy at different gauss level    (micmolphot/m2/s)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CG        ! heat capacity of the ground
REAL, ALLOCATABLE, DIMENSION(:) :: XP_C1        ! coefficients for the moisure
REAL, ALLOCATABLE, DIMENSION(:) :: XP_C2        ! equation.
REAL, ALLOCATABLE, DIMENSION(:) :: XP_WGEQ      ! equilibrium volumetric water
!                                               ! content
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CT        ! area-averaged heat capacity
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RS        ! stomatal resistance                            (s/m)
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_T2M       ! Air temperature       at 2 meters              (K)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Q2M       ! Air spec. humidity    at 2 meters              (kg/kg)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HU2M      ! Air rela. humidity    at 2 meters              (-)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ZON10M    ! zonal Wind at 10 meters                        (m/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MER10M    ! meridian Wind at 10 meters                     (m/s)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_QS        ! humidity at surface                            (Kg/kg)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWI     ! soil wetness index profile                     (-)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_TSWI    ! total soil wetness index profile               (-)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TWSNOW     ! total snow reservoir (kg/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TDSNOW     ! total snow height (m)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SWD       ! downward short wave radiation    (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SWU       ! upward short wave radiation      (W/m2)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWBD    ! downward short wave radiation by spectral band   (W/m2)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWBU    ! upward short wave radiation by spectral band (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LWD       ! downward long wave radiation     (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LWU       ! upward long wave radiation       (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FMU       ! horizontal momentum flux zonal   (m2/s2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FMV       ! horizontal momentum flux meridian (m2/s2)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HORT      ! sub-grid Horton runoff from the SGH scheme   (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_DRIP      ! dripping from the vegetation reservoir       (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_IFLOOD    ! flood infiltration                           (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PFLOOD    ! precipitation intercepted by the floodplains (kg/m2/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LE_FLOOD  ! flood evaporation                            (W/m2)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FF        ! flood fraction over the surface
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FFG       ! flood fraction over the ground
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FFV       ! flood fraction over the vegetation
!
!------------------------------------------------------------------------------
!
END MODULE MODD_PACK_DIAG_ISBA

