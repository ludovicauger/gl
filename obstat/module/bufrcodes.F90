!-----------------------------------------------------------------------

module bufrcodes      ! arrays defining meaning and mapping of known bufr and
                      ! odb codes. First column is bufr, second is odb

integer,            allocatable :: isubtypcode(:,:) ! report subtype codes
character (len=10), allocatable :: csubtyptyp(:)    ! their mapping to types
character (len=50), allocatable :: csubtypname(:)   ! their names

integer,            allocatable :: irepevbit(:)   ! report event bits positions
character (len=50), allocatable :: crepevname(:)  ! their names

integer,            allocatable :: istabit(:)     ! status bits positions
character (len=50), allocatable :: cstaname(:)    ! their names

integer,            allocatable :: iparcode(:,:)  ! datum type codes
character (len=5),  allocatable :: cpartag(:)     ! their short names
character (len=50), allocatable :: cparname(:)    ! their names

integer,            allocatable :: idatflval(:)   ! datum flags values
character (len=50), allocatable :: cdatflname(:)  ! their names

integer,            allocatable :: idatevbit(:)   ! datum event bits positions
character (len=50), allocatable :: cdatevname(:)  ! their names

integer,            allocatable :: iinstcode(:)   ! instrument/sensor codes
character (len=50), allocatable :: cinstname(:)   ! their names
integer,            allocatable :: idatastreamcode(:)   ! datastream codes
character (len=50), allocatable :: cdatastreamname(:)   ! their names

integer, allocatable :: iodb2bufrtyp(:)                           ! index of bufrtypes for each odbtype

! Definition associated to the reporttype
integer,            allocatable :: iireporttype(:)       ! data report types
integer,            allocatable :: reporttype_satid(:)   ! their platforms
integer,            allocatable :: reporttype_sensor(:)  ! their instruments
integer,            allocatable :: reporttype_codetype(:)! their code types
integer,            allocatable :: reporttype_group(:)   ! their obs groups
integer,            allocatable :: reporttype_bufrtyp(:) ! their bufr types
character (len=7),  allocatable :: reporttype_codename(:)! their code types names 
character (len=50), allocatable :: reporttype_desc(:)    ! their description 

end module bufrcodes

!-----------------------------------------------------------------------
 
