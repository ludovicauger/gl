MODULE height_conv
  !  #[ Description:
  !---------------------------------------------------------
  !  A set of functions for the conversion between geometric 
  !  height and geopotential height.
  !  written by: M. Rennie
  !
  !  Modifications:
  !  05-Dec-2011 M. Rennie  First version
  !---------------------------------------------------------
  !  #]
  !  #[ USE Definitions
  ! a module that defines some generic numerics tricks
<<<<<<< HEAD
  USE ParKind1, only: JPRB   ! For compatability with ECMWF-IFS build.
!!OV  USE Numerics, only: r8_
=======
  USE Numerics, only: r8_
>>>>>>> mf-CY46T1_bf.02
  USE aeolusconstants, only : pi

  !  #]
  !  #[ parameters and types used for height conversion
  implicit none     ! no implicit variable typing

  ! Some parameters needed for calculations

  ! constants relating to WGS-84 ellipsoid and gravity above ellipsoid 
  REAL(JPRB),    PARAMETER  :: ecc     = 0.081819      ! eccentricity
  REAL(JPRB),    PARAMETER  :: k_somig = 1.931853E-3   ! Somigliana's constant
  REAL(JPRB),    PARAMETER  :: g_equat = 9.7803253359  ! equatorial gravity (ms-2)
  REAL(JPRB),    PARAMETER  :: a_earth = 6378.137E3    ! semi-major axis of earth (m)
  REAL(JPRB),    PARAMETER  :: flatt   = 0.003352811   ! flattening
  REAL(JPRB),    PARAMETER  :: m_ratio = 0.003449787   ! gravity ratio  
  ! IFS parameter
  REAL(JPRB),    PARAMETER  :: g_stan  = 9.80665       ! standard gravity (ms-2) 

  !  #]
contains

  function r_eff(lat) result(r_res)
    !Calculate effective radius value

    !input variable
    REAL(JPRB),    INTENT(IN) :: lat       !latitude in radians
    !output variable
    REAL(JPRB)                :: r_res     !effective radius in m

    r_res = a_earth/(1.0_JPRB  + flatt + m_ratio -2.0_JPRB *flatt*(sin(lat))**2)
    
  end function r_eff

  function g_somig(lat) result(g_res)
    !Calculate gravitational acceleration using Somigliana's equation for an ellipsoid

    !input variable
    REAL(JPRB),    INTENT(IN) :: lat       !latitude in radians
    !output variable
    REAL(JPRB)                :: g_res     !gravitational acc

    g_res = g_equat*(1.0_JPRB  + k_somig*(sin(lat))**2)/(SQRT(1.0_JPRB  - (ecc**2)*(sin(lat))**2))
    
  end function g_somig

  function geom_to_geop(geom_hgt,lat) result(geop_hgt)
    !Convert geometric height (m) to geopotential height (m)

    !input variables
    REAL(JPRB),    INTENT(IN) :: lat       !latitude in degrees
    REAL(JPRB),    INTENT(IN) :: geom_hgt  !geometric height in m
    !local variables
    REAL(JPRB)                :: latrad    !latitude in radians
    REAL(JPRB)                :: g_res     !gravitational acceleration over ellipsoid, ms-2
    REAL(JPRB)                :: r_res     !earth effective radius, m    
    !output variable
    REAL(JPRB)                :: geop_hgt  !geopotential height, m

    latrad=lat*(pi/180.0_JPRB)  !convert latitude from degrees to radians

    g_res=g_somig(latrad)      !get gravitational acceleration for specified latitude
    r_res=r_eff(latrad)        !get Earth effective radius for specified latitude 

    !Calculate geopotential height given the geometric height
    geop_hgt = (g_res/g_stan)*(r_res*geom_hgt)/(r_res+geom_hgt)
    
  end function geom_to_geop

  function geop_to_geom(geop_hgt,lat) result(geom_hgt)
    !Convert geopotential height (m) to geometric height (m)

    !input variables
    REAL(JPRB),    INTENT(IN) :: lat       !latitude in degrees
    REAL(JPRB),    INTENT(IN) :: geop_hgt  !geopotential height in m
    !local variables
    REAL(JPRB)                :: latrad    !latitude in radians
    REAL(JPRB)                :: g_res     !gravitational acceleration over ellipsoid, ms-2
    REAL(JPRB)                :: r_res     !earth effective radius, m    
    !output variable
    REAL(JPRB)                :: geom_hgt  !geometric height, m

    latrad=lat*(pi/180.0_JPRB)  !convert latitude from degrees to radians

    g_res=g_somig(latrad)      !get gravitational acceleration for specified latitude
    r_res=r_eff(latrad)        !get Earth effective radius for specified latitude 

    !Calculate geometric height given the geopotential height
    geom_hgt = (r_res*geop_hgt)/((g_res/g_stan)*r_res - geop_hgt)   

  end function geop_to_geom

END MODULE height_conv
