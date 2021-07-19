 MODULE konstants

  USE glkind, ONLY: jpim,jprb

  !
  ! Physical and other use glkind, only: jpim,jprb
  ! Physical and other useful constants
  !

  IMPLICIT NONE

  SAVE

  REAL(KIND=jprb), PARAMETER :: gravit    = 9.80665_jprb                ! Constant of gravity
  REAL(KIND=jprb), PARAMETER :: rearth    = 6.371229e6_jprb             ! (m) Radius of earth
  REAL(KIND=jprb), PARAMETER :: cp        = 1004.67_jprb                ! (J/(Kg*K) Specific heat for dry air
  REAL(KIND=jprb), PARAMETER :: levap     = 2.5e6_jprb                  ! (J/Kg) Latent heat of
                                                                        ! evaporation at 0 degree Celcius
  REAL(KIND=jprb), PARAMETER :: rho       = 1.225_jprb                  ! (Kg/M^3 ) Standard density of air Kg/M^3
  REAL(KIND=jprb), PARAMETER :: R         = 8.314511                    ! Universal gas constant
  REAL(KIND=jprb), PARAMETER :: RMV       = 18.0153_jprb      
  REAL(KIND=jprb), PARAMETER :: RMD       = 28.9644_jprb
  REAL(KIND=jprb), PARAMETER :: rair      = 2.8704E2_jprb
  REAL(KIND=jprb), PARAMETER :: cpair     = 1.0046E3_jprb
  REAL(KIND=jprb), PARAMETER :: epsilo    = 0.622_jprb
  REAL(KIND=jprb), PARAMETER :: tzero     = 273.16_jprb                 ! (K) Freezing point of water ( triple point )
  REAL(KIND=jprb), PARAMETER :: melt_heat = 3.34e5_jprb                 ! (J/Kg) latent heat of melting ice

  REAL(KIND=jprb)            :: pi        = 3.141593_jprb               ! PI
  REAL(KIND=jprb)            :: degm      = 111198.8_jprb               ! (m) Length of 1 degree of a 
                                                                        ! great circle
  REAL(KIND=jprb)            :: radi      = 1.7453292E-02_jprb          ! pi / 180._jprb

  REAL(KIND=jprb)            :: refpres   = 101325._jprb                ! Reference pressure (Pa)
  ! Aladin ISBA

  REAL(KIND=jprb)            :: gconv     = 1.e3_jprb                   ! Density of water
  REAL(KIND=jprb)            :: rd1       = 1.e-2_jprb                  ! First soil layer depth

  REAL(KIND=jprb)            :: tlapse    = 0.0065_jprb                 ! Adiabatic lapse rate

  REAL(KIND=jprb)            :: eps       = 1.e-10_jprb                 ! Epsilon

  REAL(KIND=jprb), ALLOCATABLE, &                                       ! Pressure and thickness information
                   TARGET    :: phalf(:,:,:),pfull(:,:,:), &
                                ps(:,:),zz(:,:,:),zt(:,:,:)

  REAL(KIND=jprb)            :: RATM      = 100000._jprb
  REAL(KIND=jprb)            :: RV, RD, RETV,RCPD, RKAPPA
#ifdef ECCODES_VERSION
 ! eccodes versions >= 2.20.0
 ! inverts the logic of preferLocalConcepts when encoding
 ! Set invert_prefer_local_version_low and _high to bracket the faulty versions.
 ! https://jira.ecmwf.int/browse/SUP-3363 refers.
 ! https://jira.ecmwf.int/browse/ECC-1200 refers.
  INTEGER(KIND=jpim)         :: invert_prefer_local_version_low=22000   
  INTEGER(KIND=jpim)         :: invert_prefer_local_version_high=22201
  INTEGER(KIND=jpim)         :: preferLC=-1, preferLCW=-1
#else
  INTEGER(KIND=jpim)         :: preferLC=1, preferLCW=1
#endif
  


  LOGICAL :: lprep_helpers = .TRUE.
  LOGICAL :: do_maxcat     = .TRUE.
  LOGICAL :: do_icing      = .TRUE.
  LOGICAL :: do_cape       = .TRUE.
  LOGICAL :: do_maxw       = .TRUE.
 
  CONTAINS

  !
  ! -----------------------------------------------------------------
  !

  SUBROUTINE ini_constants

     IMPLICIT NONE

     ! Recalulate pi if you are fuzzy

     pi   = 4._jprb*atan(1._jprb)

     degm = rearth * 2._jprb * pi / 360._jprb

     radi = pi / 180._jprb

     ! Constants used for CAPE calculations:
     RV=1000._jprb*R/RMV
     RD=1000._jprb*R/RMD
     RETV=RV/RD-1.0_jprb
     RCPD=3.5_jprb*RD
     RKAPPA=RD/RCPD

     RETURN

  END SUBROUTINE ini_constants

  !
  ! -----------------------------------------------------------------
  !

  SUBROUTINE clear_helpers

     IMPLICIT NONE

     IF ( ALLOCATED(phalf) ) DEALLOCATE(phalf)
     IF ( ALLOCATED(pfull) ) DEALLOCATE(pfull)
     IF ( ALLOCATED(ps) )    DEALLOCATE(ps)
     IF ( ALLOCATED(zz) )    DEALLOCATE(zz)
     IF ( ALLOCATED(zt) )    DEALLOCATE(zt)

     lprep_helpers = .TRUE.
     do_maxcat     = .TRUE.
     do_icing      = .TRUE.
     do_cape       = .TRUE.
     do_maxw       = .TRUE.

  END SUBROUTINE clear_helpers

  !
  ! -----------------------------------------------------------------
  !

 END MODULE konstants

