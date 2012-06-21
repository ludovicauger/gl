!+ Parameters used in RTTOV suite
!
MODULE cparam
#include "tsmbkind.h" 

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
  INTEGER_M, PARAMETER :: jpnoaa = 16       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jptovs = 20       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jpdmsp =  9       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jpmet  =  7       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jpgoes =  5       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jpgms  =  5       ! Max no. of sats in coef file
  INTEGER_M, PARAMETER :: jpnsat = 16       ! Total max sats to be used
  INTEGER_M, PARAMETER :: jplev  = 43       ! No. of pressure levels
  INTEGER_M, PARAMETER :: jpnav  =  4       ! No. of profile variables
  INTEGER_M, PARAMETER :: jpnsav =  5       ! No. of surface air variables
  INTEGER_M, PARAMETER :: jpnssv =  6       ! No. of skin variables
  INTEGER_M, PARAMETER :: jpncv  =  2       ! No. of cloud variables
  INTEGER_M, PARAMETER :: jppf   =  8       ! Max no. profiles
! INTEGER_M, PARAMETER :: jpch   = 47       ! Max. no. of tovs channels
  INTEGER_M, PARAMETER :: jpch   = 2378     ! Max. no. of tovs channels
  INTEGER_M, PARAMETER :: jphir  = 20       ! Max. no. of hirs channels
  INTEGER_M, PARAMETER :: jpmsu  = 4        ! Max. no. of msu channels
  INTEGER_M, PARAMETER :: jpamsu = 20       ! Max. no. of amsu channels
  INTEGER_M, PARAMETER :: jpssu  =  3       ! Max. no. of ssu channels
  INTEGER_M, PARAMETER :: jpvtpr = 16       ! Max. no. of vtpr channels
  INTEGER_M, PARAMETER :: jpssmi = 7        ! Max. no. of ssm/i channels
  INTEGER_M, PARAMETER :: jptmi = 9         ! Max. no. of tmi channels
  INTEGER_M, PARAMETER :: jpavhrr = 3       ! Max. no. of avhrr channels
  INTEGER_M, PARAMETER :: jpgoesim = 4      ! Max. no. of goes imager channels
  INTEGER_M, PARAMETER :: jpgoessnd = 18    ! Max. no. of goes sounder channels
! INTEGER_M, PARAMETER :: jpchus = 228      ! Max. no. of channels used tovs
  INTEGER_M, PARAMETER :: jpchus = 324      ! Max. no. of channels used tovs
! INTEGER_M, PARAMETER :: jpchus = 47       ! Max. no. of channels used tovs
  INTEGER_M, PARAMETER :: jpchpf = jppf*jpchus ! Max no. of profs * chans used
  INTEGER_M, PARAMETER :: jpcofm = 15       ! Mixed gas coeffs (max
  INTEGER_M, PARAMETER :: jpcofw = 15       ! Water vapour coeffs (max
  INTEGER_M, PARAMETER :: jpcofo = 15       ! Ozone coeffs
  INTEGER_M, PARAMETER :: jpst   = 10       ! Max no. of surface types
  INTEGER_M, PARAMETER :: iu1    = 10       ! Unit for rt files
!  INTEGER_M, PARAMETER :: nulout = 6        ! Unit for error messages
  INTEGER_M, PARAMETER :: jmwcldtop = 25    ! Upper level for lwp calcs
  !
  REAL_B, PARAMETER :: pi   = 3.1415926535
  REAL_B, PARAMETER :: deg2rad = PI/180.0 ! Degrees to radians conversion factor
  REAL_B, PARAMETER :: rcnv = 6.03504E5     ! kg/kg--> ppmv
  REAL_B, PARAMETER :: gravity = 9.81       ! m/s^2
  !
  ! Module arguments:

  ! Global scalars:F
  INTEGER_M :: njptovs     ! no. of sats in coef file
  INTEGER_M :: njpdmsp     ! no. of sats in coef file
  INTEGER_M :: njpmet      ! no. of sats in coef file
  INTEGER_M :: njpgoes     ! no. of sats in coef file
  INTEGER_M :: njpgms      ! no. of sats in coef file
  INTEGER_M :: njpnsat     ! Total max sats to be used
  INTEGER_M :: njplev      ! No. of pressure levels
  INTEGER_M :: njpnav      ! No. of profile variables
  INTEGER_M :: njpnsav     ! No. of surface air variables
  INTEGER_M :: njpnssv     ! No. of skin variables
  INTEGER_M :: njpncv      ! No. of cloud variables
  INTEGER_M :: njppf       ! Max no. profiles
  INTEGER_M :: njpch       ! Max. no. of tovs channels 
  INTEGER_M :: njphir      ! Max. no. of hirs channels
  INTEGER_M :: njpmsu      ! Max. no. of msu channels
  INTEGER_M :: njpssu      ! Max. no. of ssu channels
  INTEGER_M :: njpchus     ! Max. no. of channels used tovs
  INTEGER_M :: njpchpf     ! Max no. of profs * chans used
  INTEGER_M :: njpcofm     ! Mixed gas coeffs (max)
  INTEGER_M :: njpcofw     ! Water vapour coeffs (max)
  INTEGER_M :: njpcofo     ! Ozone coeffs (max)
  INTEGER_M :: njpst       ! Max no. of surface types
  INTEGER_M :: niu1        ! Unit for rt files 
  INTEGER_M :: nmwcldtop   ! Upper level for lwp calcs
  
  ! End of module arguments:

  !-----End of header----------------------------------------------------

END MODULE CPARAM
