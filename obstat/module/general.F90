!----------------------------------------------------------------

module general       ! General definitions (file general.cfg)

! definition of classic rms plot pressures :
real, allocatable :: rmsp(:)      ! pressure bins central values

! definition of soft stat limited areas names :
character (len=9), allocatable :: careaname(:)    ! names of limited areas
real, allocatable :: zlimareaN(:)               ! N area limit
real, allocatable :: zlimareaS(:)               ! S area limit
real, allocatable :: zlimareaE(:)               ! E area limit
real, allocatable :: zlimareaW(:)               ! W area limit

! Plot attributes of Magics curves :
character (len=10), allocatable :: cplstyle(:)   ! Magics curve style param
character (len=15), allocatable :: cplcolour(:)  ! Magics curve colour param
integer, allocatable            :: iplthick(:)   ! Magics curve thickness param
! Plot attribues of Magics curves for AIRS data
character (len=10), allocatable :: cplstyle_airs(:)   ! Magics curve style param
character (len=15), allocatable :: cplcolour_airs(:)  ! Magics curve colour param
integer, allocatable            :: iplthick_airs(:)   ! Magics curve thickness param
! Plot attribues of Magics curves for GPS data
character (len=10), allocatable :: cplstyle_gps(:)   ! Magics curve style param
character (len=15), allocatable :: cplcolour_gps(:)  ! Magics curve colour param
integer, allocatable            :: iplthick_gps(:)   ! Magics curve thickness param

end module general

!----------------------------------------------------------------
 
