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

! define link between satellite pressure and layer, typically used for ozone
real, allocatable    :: satplower(:)  ! lower pressure bin range
real, allocatable    :: satpupper(:)  ! upper pressure bin range
integer, allocatable :: isatpbin(:)   ! layer for above pressure range
integer, allocatable :: isatpparam(:) ! Variable (ozone, humidity, temperature ..)
integer, allocatable :: isatpinstrid(:) ! Satellite instrument identifier
integer isatpnbids  ! Number of layer ranges for satellites specified in general.cfg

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

! Satellite Orbits definition
integer, allocatable             :: iorbitsatid(:)
integer, allocatable             :: iorbittime(:)
integer, allocatable             :: iorbitmode(:)
integer                          :: norbits
end module general

!----------------------------------------------------------------
 
