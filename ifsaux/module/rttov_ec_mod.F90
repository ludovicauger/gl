module rttov_ec_mod       

!     Purpose.
!     --------

!     Types used in the interface between IFS and SATRAD projects, e.g.
!     where RADTR_ML calls RTTOV_EC. Defaults are for ECMWF normal usage.

!     Author.
!     -------
!        A.Geer     ECMWF

!     Modifications.
!     --------------
!        Original: 2013-06-27
!     05/07/2014 Inclusion of cldstr_threshold (S. Migliorini)
!     ------------------------------------------------------------------

use parkind1 , only : jpim, jprb

implicit none

save

type rttov_ec_opts

  ! switch for cloud computations
  logical :: lcloud = .false.    

  ! when lcldstr_simple is false, only streams whose weight is larger than cldstr_threshold are considered
  Real(Kind=jprb) :: cldstr_threshold = -1.0_jprb

  ! switch for internal rttov interpolation 
  logical :: linterp = .true.    

  ! switch for tracers
  logical, dimension(4) :: ltracer = (/.false.,.false.,.false.,.false./)

  ! For complex cloudy IR, true uses 2-column, false uses full cloudy streams method
  logical :: lcldstr_simple = .true. 

end type rttov_ec_opts

! Key to the contents of the pav array 
type type_pav_key
  integer(kind=jpim) :: t       ! Temperature
  integer(kind=jpim) :: q       ! Humidity
  integer(kind=jpim) :: o3      ! Ozone
  integer(kind=jpim) :: l       ! Cloud liquid water
  integer(kind=jpim) :: i       ! Cloud ice water
  integer(kind=jpim) :: a       ! Cloud fraction
  integer(kind=jpim) :: co2    
  integer(kind=jpim) :: n2o
  integer(kind=jpim) :: ch4
  integer(kind=jpim) :: co
end type

type(type_pav_key), parameter :: ipav=type_pav_key(1,2,3,4,5,6,7,8,9,10)

end module rttov_ec_mod
