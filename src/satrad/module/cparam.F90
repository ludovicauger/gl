!+ Parameters used in RTTOV suite
!
MODULE cparam
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! Set up parameters that define the maximum dimension of some arrays
  !  used in the RTTOV suite.
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code. .
  ! 2            21/08/2000  jpnssv increased from 1 to 6. Stephen English.
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  !
  USE YOMLUN2, ONLY: NULOUT

  IMPLICIT NONE
  
  ! Global parameters:
  INTEGER(KIND=JPIM), PARAMETER :: jpnoaa = 16       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jptovs = 20       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jpdmsp =  9       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jpmet  =  8       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jpgoes =  5       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jpgms  =  5       ! Max no. of sats in coef file
  INTEGER(KIND=JPIM), PARAMETER :: jpnsat = 60       ! Total max sats to be used
  INTEGER(KIND=JPIM), PARAMETER :: jplev  = 44       ! No. of pressure levels
  INTEGER(KIND=JPIM), PARAMETER :: jpnav  =  4       ! No. of profile variables
  INTEGER(KIND=JPIM), PARAMETER :: jpnsav =  5       ! No. of surface air variables
  INTEGER(KIND=JPIM), PARAMETER :: jpnssv =  6       ! No. of skin variables
  INTEGER(KIND=JPIM), PARAMETER :: jpncv  =  2       ! No. of cloud variables
#ifdef NECSX
  INTEGER(KIND=JPIM), PARAMETER :: jppf   =  256     ! Max no. profiles
#else
  INTEGER(KIND=JPIM), PARAMETER :: jppf   =  8       ! Max no. profiles
#endif
! INTEGER_M, PARAMETER :: jpch   = 47       ! Max. no. of tovs channels
  INTEGER(KIND=JPIM), PARAMETER :: jpch   = 8461     ! Max. no. of tovs channels
  INTEGER(KIND=JPIM), PARAMETER :: jphir  = 20       ! Max. no. of hirs channels
  INTEGER(KIND=JPIM), PARAMETER :: jpmsu  = 4        ! Max. no. of msu channels
  INTEGER(KIND=JPIM), PARAMETER :: jpamsu = 20       ! Max. no. of amsu channels
  INTEGER(KIND=JPIM), PARAMETER :: jpssu  =  3       ! Max. no. of ssu channels
  INTEGER(KIND=JPIM), PARAMETER :: jpvtpr = 16       ! Max. no. of vtpr channels
  INTEGER(KIND=JPIM), PARAMETER :: jpssmi = 7        ! Max. no. of ssm/i channels
  INTEGER(KIND=JPIM), PARAMETER :: jptmi = 9         ! Max. no. of tmi channels
  INTEGER(KIND=JPIM), PARAMETER :: jpavhrr = 3       ! Max. no. of avhrr channels
  INTEGER(KIND=JPIM), PARAMETER :: jpgoesim = 4      ! Max. no. of goes imager channels
  INTEGER(KIND=JPIM), PARAMETER :: jpgoessnd = 18    ! Max. no. of goes sounder channels
! INTEGER_M, PARAMETER :: jpchus = 228      ! Max. no. of channels used tovs
  INTEGER(KIND=JPIM), PARAMETER :: jpchus = 8461      ! Max. no. of channels used tovs
! INTEGER_M, PARAMETER :: jpchus = 47       ! Max. no. of channels used tovs
  INTEGER(KIND=JPIM), PARAMETER :: jpchpf = jppf*jpchus ! Max no. of profs * chans used
  INTEGER(KIND=JPIM), PARAMETER :: jpcofm = 15       ! Mixed gas coeffs (max
  INTEGER(KIND=JPIM), PARAMETER :: jpcofw = 15       ! Water vapour coeffs (max
  INTEGER(KIND=JPIM), PARAMETER :: jpcofo = 15       ! Ozone coeffs
  INTEGER(KIND=JPIM), PARAMETER :: jpst   = 10       ! Max no. of surface types
  INTEGER(KIND=JPIM), PARAMETER :: iu1    = 10       ! Unit for rt files
!  INTEGER_M, PARAMETER :: nulout = 6        ! Unit for error messages
  INTEGER(KIND=JPIM), PARAMETER :: jmwcldtop = 25    ! Upper level for lwp calcs
  !
  REAL(KIND=JPRB), PARAMETER :: pi   = 3.1415926535
  REAL(KIND=JPRB), PARAMETER :: deg2rad = PI/180.0 ! Degrees to radians conversion factor
  REAL(KIND=JPRB), PARAMETER :: rcnv = 6.03504E5     ! kg/kg--> ppmv
  REAL(KIND=JPRB), PARAMETER :: gravity = 9.81       ! m/s^2
  !
  ! Module arguments:

  ! Global scalars:F
  INTEGER(KIND=JPIM) :: njptovs     ! no. of sats in coef file
  INTEGER(KIND=JPIM) :: njpdmsp     ! no. of sats in coef file
  INTEGER(KIND=JPIM) :: njpmet      ! no. of sats in coef file
  INTEGER(KIND=JPIM) :: njpgoes     ! no. of sats in coef file
  INTEGER(KIND=JPIM) :: njpgms      ! no. of sats in coef file
  INTEGER(KIND=JPIM) :: njpnsat     ! Total max sats to be used
  INTEGER(KIND=JPIM) :: njplev      ! No. of pressure levels
  INTEGER(KIND=JPIM) :: njpnav      ! No. of profile variables
  INTEGER(KIND=JPIM) :: njpnsav     ! No. of surface air variables
  INTEGER(KIND=JPIM) :: njpnssv     ! No. of skin variables
  INTEGER(KIND=JPIM) :: njpncv      ! No. of cloud variables
  INTEGER(KIND=JPIM) :: njppf       ! Max no. profiles
  INTEGER(KIND=JPIM) :: njpch       ! Max. no. of tovs channels 
  INTEGER(KIND=JPIM) :: njphir      ! Max. no. of hirs channels
  INTEGER(KIND=JPIM) :: njpmsu      ! Max. no. of msu channels
  INTEGER(KIND=JPIM) :: njpssu      ! Max. no. of ssu channels
  INTEGER(KIND=JPIM) :: njpchus     ! Max. no. of channels used tovs
  INTEGER(KIND=JPIM) :: njpchpf     ! Max no. of profs * chans used
  INTEGER(KIND=JPIM) :: njpcofm     ! Mixed gas coeffs (max)
  INTEGER(KIND=JPIM) :: njpcofw     ! Water vapour coeffs (max)
  INTEGER(KIND=JPIM) :: njpcofo     ! Ozone coeffs (max)
  INTEGER(KIND=JPIM) :: njpst       ! Max no. of surface types
  INTEGER(KIND=JPIM) :: niu1        ! Unit for rt files 
  INTEGER(KIND=JPIM) :: nmwcldtop   ! Upper level for lwp calcs
  
  ! End of module arguments:

  !-----End of header----------------------------------------------------

END MODULE CPARAM

