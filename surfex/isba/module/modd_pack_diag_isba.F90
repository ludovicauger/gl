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
!!      Modified       11/2009 by S. Senesi: add precipitation intercepted by the vegetation (XP_RRVEG)
!!      Modified       04-09 by A.L. Gibelin  : Add carbon diagnostics
!
!*       0.   DECLARATIONS
!             ------------
!
!
IMPLICIT NONE
!------------------------------------------------------------------------------
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RNSNOW    ! net radiative flux from snow (ISBA-ES:3-L)    (W/m2)
!$OMP THREADPRIVATE(XP_RNSNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HSNOW     ! sensible heat flux from snow (ISBA-ES:3-L)    (W/m2)
!$OMP THREADPRIVATE(XP_HSNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HPSNOW    ! heat release from rainfall (ISBA-ES:3-L)      (W/m2)
!$OMP THREADPRIVATE(XP_HPSNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SMELTFLUX ! energy removed from soil/vegetation surface
!$OMP THREADPRIVATE(XP_SMELTFLUX)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUXSNOW ! net surface energy flux into snowpack      
!$OMP THREADPRIVATE(XP_GFLUXSNOW)
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_USTARSNOW ! friction velocity  over snow 
!$OMP THREADPRIVATE(XP_USTARSNOW)
!                                               ! (ISBA-ES:3-L)                                 (m/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GRNDFLUX  ! soil/snow interface heat flux (ISBA-ES:3-L)   (W/m2)
!$OMP THREADPRIVATE(XP_GRNDFLUX)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SRSFC     ! snowfall over snowpack (ISBA-ES:3-L)          (kg/m2/s)
!$OMP THREADPRIVATE(XP_SRSFC)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RRSFC     ! rainfall over snowpack (ISBA-ES:3-L)          (kg/m2/s)
!$OMP THREADPRIVATE(XP_RRSFC)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LESL      ! snowpack evaporation (ISBA-ES:3-L)            (W/m2)
!$OMP THREADPRIVATE(XP_LESL)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CDSNOW    ! snow drag coefficient (ISBA-ES:3-L)           (-)
!$OMP THREADPRIVATE(XP_CDSNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CHSNOW    ! heat turbulent transfer coefficient 
!$OMP THREADPRIVATE(XP_CHSNOW)
!                                               ! (ISBA-ES:3-L)                                 (-)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWTEMP  ! snow temperature profile (ISBA-ES:3-L)        (K)
!$OMP THREADPRIVATE(XP_SNOWTEMP)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWLIQ   ! snow liquid water profile (ISBA-ES:3-L)       (m)
!$OMP THREADPRIVATE(XP_SNOWLIQ)
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_SNOWDZ    ! snow layer thicknesses                        (m)
!$OMP THREADPRIVATE(XP_SNOWDZ)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWHMASS ! heat content change due to mass
!$OMP THREADPRIVATE(XP_SNOWHMASS)
!                                               ! changes in snowpack: for budget
!                                               ! calculations only. (ISBA-ES:3-L)              (J/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RN_ISBA   ! net radiative flux from snow-free surface 
!$OMP THREADPRIVATE(XP_RN_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_H_ISBA    ! sensible heat flux from snow-free surface 
!$OMP THREADPRIVATE(XP_H_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEG_ISBA  ! baresoil evaporation from snow-free surface 
!$OMP THREADPRIVATE(XP_LEG_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEGI_ISBA ! baresoil sublimation from snow-free surface 
!$OMP THREADPRIVATE(XP_LEGI_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEV_ISBA  ! total evapotranspiration from vegetation over 
!$OMP THREADPRIVATE(XP_LEV_ISBA)
!                                               ! snow-free surface (ISBA-ES:3-L)               (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LETR_ISBA ! transpiration from snow-free surface 
!$OMP THREADPRIVATE(XP_LETR_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_USTAR_ISBA! friction velocity from snow-free 
!$OMP THREADPRIVATE(XP_USTAR_ISBA)
!                                               ! surface (ISBA-ES:3-L)                         (m/s)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LER_ISBA  ! evaporation from canopy water interception 
!$OMP THREADPRIVATE(XP_LER_ISBA)
!                                               ! store over snow-free surface (ISBA-ES:3-L)    (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LE_ISBA   ! total latent heat flux from snow-free surface 
!$OMP THREADPRIVATE(XP_LE_ISBA)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEI_ISBA  ! sublimation latent heat flux from snow-free surface 
!$OMP THREADPRIVATE(XP_LEI_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUX_ISBA! net energy flux into the snow-free surface 
!$OMP THREADPRIVATE(XP_GFLUX_ISBA)
!                                               ! (ISBA-ES:3-L)                                 (W/m2) 
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MELTADV   ! advective energy from snow melt water 
!$OMP THREADPRIVATE(XP_MELTADV)
!                                               ! (ISBA-ES:3-L)                                 (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CH        ! thermal diffusion coefficient                 (W/s)
!$OMP THREADPRIVATE(XP_CH)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CE        ! transfer coefficient for vapor                (W/s/K)
!$OMP THREADPRIVATE(XP_CE)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CD        ! drag coefficient                              (-)
!$OMP THREADPRIVATE(XP_CD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CDN       ! neutral drag coefficient                      (-)
!$OMP THREADPRIVATE(XP_CDN)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RI        ! Bulk-Richardson number                        (-)
!$OMP THREADPRIVATE(XP_RI)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HU        ! area averaged surface humidity coefficient    (-)
!$OMP THREADPRIVATE(XP_HU)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HUG       ! baresoil surface humidity coefficient         (-)
!$OMP THREADPRIVATE(XP_HUG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HV        ! Halstead coefficient                          (-)
!$OMP THREADPRIVATE(XP_HV)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ALBT      ! Total Albedo                                  (-)
!$OMP THREADPRIVATE(XP_ALBT)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RN        ! net radiation at surface                      (W/m2)
!$OMP THREADPRIVATE(XP_RN)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_H         ! sensible heat flux                            (W/m2)
!$OMP THREADPRIVATE(XP_H)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEG       ! baresoil evaporation                          (W/m2)
!$OMP THREADPRIVATE(XP_LEG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEGI      ! baresoil sublimation                          (W/m2)
!$OMP THREADPRIVATE(XP_LEGI)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEV       ! total evapotranspiration from vegetation      (W/m2)
!$OMP THREADPRIVATE(XP_LEV)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LES       ! snow sublimation                              (W/m2)
!$OMP THREADPRIVATE(XP_LES)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LER       ! evaporation from canopy water interception 
!$OMP THREADPRIVATE(XP_LER)
!                                               ! store                                         (W/m2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LETR      ! transpiration                                 (W/m2)
!$OMP THREADPRIVATE(XP_LETR)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_EVAP      ! evapotranspiration                            (kg/m2/s)
!$OMP THREADPRIVATE(XP_EVAP)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEI       ! sublimation latent heat flux from snow-free surface (W/m2)
!$OMP THREADPRIVATE(XP_LEI)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GFLUX     ! net soil-vegetation flux                      (W/m2)
!$OMP THREADPRIVATE(XP_GFLUX)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RESTORE   ! surface energy budget restore term            (W/m2)
!$OMP THREADPRIVATE(XP_RESTORE)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_DRAIN     ! soil drainage flux                            (kg/m2/s)
!$OMP THREADPRIVATE(XP_DRAIN)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RUNOFF    ! sub-grid and supersaturation runoff           (kg/m2/s)
!$OMP THREADPRIVATE(XP_RUNOFF)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MELT      ! melting rate of the snow                      (kg/m2/s)
!$OMP THREADPRIVATE(XP_MELT)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB ! snow-free global albedo                    (-)
!$OMP THREADPRIVATE(XP_SNOWFREE_ALB)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB_VEG ! snow-free global  albedo of vegetation
!$OMP THREADPRIVATE(XP_SNOWFREE_ALB_VEG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SNOWFREE_ALB_SOIL! snow-free soil albedo
!$OMP THREADPRIVATE(XP_SNOWFREE_ALB_SOIL)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0_WITH_SNOW ! total roughness length (including snow)    (m)
!$OMP THREADPRIVATE(XP_Z0_WITH_SNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0H_WITH_SNOW! roughness length for heat (including snow) (m)
!$OMP THREADPRIVATE(XP_Z0H_WITH_SNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Z0EFF     ! effective roughness length (with relief added)(m)
!$OMP THREADPRIVATE(XP_Z0EFF)
!
REAL, ALLOCATABLE, DIMENSION(:,:)::XP_IACAN     ! PAR in the canopy at different gauss level    (micmolphot/m2/s)
!$OMP THREADPRIVATE(XP_IACAN)
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CG        ! heat capacity of the ground
!$OMP THREADPRIVATE(XP_CG)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_C1        ! coefficients for the moisure
!$OMP THREADPRIVATE(XP_C1)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_C2        ! equation.
!$OMP THREADPRIVATE(XP_C2)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_WGEQ      ! equilibrium volumetric water
!$OMP THREADPRIVATE(XP_WGEQ)
!                                               ! content
REAL, ALLOCATABLE, DIMENSION(:) :: XP_CT        ! area-averaged heat capacity
!$OMP THREADPRIVATE(XP_CT)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RS        ! stomatal resistance                            (s/m)
!$OMP THREADPRIVATE(XP_RS)
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TS        ! Surface temperature                            (K)
!$OMP THREADPRIVATE(XP_TS)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TSRAD     ! Radiative surface temperature                  (K)
!$OMP THREADPRIVATE(XP_TSRAD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_T2M       ! Air temperature       at 2 meters              (K)
!$OMP THREADPRIVATE(XP_T2M)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_Q2M       ! Air spec. humidity    at 2 meters              (kg/kg)
!$OMP THREADPRIVATE(XP_Q2M)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HU2M      ! Air rela. humidity    at 2 meters              (-)
!$OMP THREADPRIVATE(XP_HU2M)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ZON10M    ! zonal Wind at 10 meters                        (m/s)
!$OMP THREADPRIVATE(XP_ZON10M)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_MER10M    ! meridian Wind at 10 meters                     (m/s)
!$OMP THREADPRIVATE(XP_MER10M)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:)   :: XP_QS      ! humidity at surface                            (Kg/kg)
!$OMP THREADPRIVATE(XP_QS)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWI     ! soil wetness index profile                     (-)
!$OMP THREADPRIVATE(XP_SWI)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_TSWI    ! total soil wetness index profile               (-)
!$OMP THREADPRIVATE(XP_TSWI)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TWSNOW     ! total snow reservoir (kg/m2)
!$OMP THREADPRIVATE(XP_TWSNOW)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_TDSNOW     ! total snow height (m)
!$OMP THREADPRIVATE(XP_TDSNOW)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SWD       ! downward short wave radiation    (W/m2)
!$OMP THREADPRIVATE(XP_SWD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_SWU       ! upward short wave radiation      (W/m2)
!$OMP THREADPRIVATE(XP_SWU)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWBD    ! downward short wave radiation by spectral band   (W/m2)
!$OMP THREADPRIVATE(XP_SWBD)
REAL, ALLOCATABLE, DIMENSION(:,:) :: XP_SWBU    ! upward short wave radiation by spectral band (W/m2)
!$OMP THREADPRIVATE(XP_SWBU)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LWD       ! downward long wave radiation     (W/m2)
!$OMP THREADPRIVATE(XP_LWD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LWU       ! upward long wave radiation       (W/m2)
!$OMP THREADPRIVATE(XP_LWU)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FMU       ! horizontal momentum flux zonal   (m2/s2)
!$OMP THREADPRIVATE(XP_FMU)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_FMV       ! horizontal momentum flux meridian (m2/s2)
!$OMP THREADPRIVATE(XP_FMV)
!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_HORT      ! sub-grid Horton runoff from the SGH scheme   (kg/m2/s)
!$OMP THREADPRIVATE(XP_HORT)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_DRIP      ! dripping from the vegetation reservoir       (kg/m2/s)
!$OMP THREADPRIVATE(XP_DRIP)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_IFLOOD    ! flood infiltration                           (kg/m2/s)
!$OMP THREADPRIVATE(XP_IFLOOD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_PFLOOD    ! precipitation intercepted by the floodplains (kg/m2/s)
!$OMP THREADPRIVATE(XP_PFLOOD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LE_FLOOD  ! flood evaporation                            (W/m2)
!$OMP THREADPRIVATE(XP_LE_FLOOD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_LEI_FLOOD ! frozen flood evaporation                     (W/m2)
!$OMP THREADPRIVATE(XP_LEI_FLOOD)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_ICEFLUX
!$OMP THREADPRIVATE(XP_ICEFLUX)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RRVEG     ! precipitation intercepted by the vegetation   (kg/m2/s)
!$OMP THREADPRIVATE(XP_RRVEG)

!
!------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:) :: XP_GPP         ! Gross primary production
!$OMP THREADPRIVATE(XP_GPP)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RESP_AUTO   ! Autotrophic respiration
!$OMP THREADPRIVATE(XP_RESP_AUTO)
REAL, ALLOCATABLE, DIMENSION(:) :: XP_RESP_ECO    ! Ecosystem respiration
!$OMP THREADPRIVATE(XP_RESP_ECO)
!
!------------------------------------------------------------------------------
!
END MODULE MODD_PACK_DIAG_ISBA


