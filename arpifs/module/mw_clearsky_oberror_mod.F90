module mw_clearsky_oberror_mod
!
! Purpose.
! --------
!
! Define situation-dependent and satellite-dependent observation errors
! for clear-sky microwave observations.

! Author.
! -------
!
! H. Lawrence *ECMWF* 19-Dec-2014 

! Modifications.
! --------------

!----------------------------------------------------------------------------

use parkind1 , only : jpim, jprb
use yomhook  , only : lhook, dr_hook
use rttov_const, only: inst_id_amsua, platform_name,  nplatforms 
use yomancs  , only : rmdi
use yomlun    , only: nulout
use yomsats   , only: msensor_chancount
use yomcosjo  , only: roerr_rad1c
use yommp0    , only: myproc
use mpl_module, only: mpl_broadcast

implicit none

save
private

type t_amsua_oberr
  integer (kind=jpim) :: iseries 
  integer (kind=jpim) :: isatid
  real    (kind=jprb),POINTER :: oberr(:) ! noise term for observation error

end type t_amsua_oberr

type (t_amsua_oberr), allocatable :: amsua_oberr (:)  ! Sensor Information Array


public mw_clearsky_oberror_init, mw_clearsky_oberror_calc

contains

! -------------------------------------------------------------
! Initialise satellite-dependent observation errors
! -------------------------------------------------------------
subroutine mw_clearsky_oberror_init(kseries_amsua,krtid_amsua)

! Set default observation errors to values set in defrun
! Read AMSU-A observation error files and store observation error values to the amsua_oberr structure

! in/out variables
integer(kind=jpim), intent(in) :: kseries_amsua(:) ! array of satellite series ids for all AMSU-A's 
                                                   ! (=1 noaa, = 10 metop, =9 eos)
integer(kind=jpim), intent(in) :: krtid_amsua(:) ! array of satellite numbers for all AMSU-A's (=15 for noaa-15 etc.)

! local variables
 integer(kind=jpim) :: inamsua ! number of AMSUA instruments
integer (kind=jpim) :: inchan_amsua ! number of channels on AMSUA (= 15) 
integer(kind=jpim) :: iseries ! satellite series id for a given instrument, used in a loop
integer(kind=jpim) :: isatid  ! satellite number of a given instrument, used in a loop
integer(kind=jpim) :: i, j ! loop variables

! variables for constructing the filename
Character (len=2)  :: cl_satid ! satellite number converted to a string
Character (len=256):: cl_filename 

! variables for reading the files
integer(kind=jpim) :: ioerr ! variable set to 1 if ob error file can not be read, 0 if it can
Integer(Kind=jpim) :: ifileid ! integer allocated to the filename
CHARACTER(LEN=120) :: clrecord 
integer(kind=jpim) :: ios, itag
Integer(Kind=jpim) :: ichan_amsua ! an AMSU-A channel number, read from the file
real(kind=jprb)    :: zerr_noise ! corresponding noise value, read from the file

real(kind=jprb)    :: zhook_handle


if (lhook) call dr_hook('MW_CLEARSKY_OBERROR_INIT',0,zhook_handle)

ifileid = 78
inchan_amsua = msensor_chancount(inst_id_amsua) ! number of channels for AMSUA
inamsua = size(kseries_amsua) ! number of AMSUA instruments

! Assign observation error defaults from values defined in defrun

allocate(amsua_oberr(inamsua))

do i = 1, inamsua ! loop over all amsu-a instruments

  iseries = kseries_amsua(i)
  isatid = krtid_amsua(i)

   
  amsua_oberr(i)%iseries = iseries
  amsua_oberr(i)%isatid = isatid
  allocate(amsua_oberr(i)%oberr(inchan_amsua))
enddo


! read observation error files on processor 1

if(myproc.eq.1) then  

  write(nulout,'(A,i3,A)') 'Reading ', inamsua,' observation error files for AMSUA...'

  do i = 1, inamsua ! loop over all AMSU-A instruments

    iseries = kseries_amsua(i)
    isatid = krtid_amsua(i)
    amsua_oberr(i)%oberr(1:inchan_amsua) = roerr_rad1c(inst_id_amsua,1:inchan_amsua)

    ! construct filename for the given satellite

    ! Test isatid and convert to string 
    if( isatid < 10 .And. isatid > 0 ) then
      ! one digit
      write(cl_satid,'(i1)') isatid
    elseif( isatid >= 10 .And. isatid < 99 ) then
      ! two digits
      write(cl_satid,'(i2)') isatid
    else
      ! ERROR and exit
      write(nulout,"('invalid isatid: ', i4)") isatid
      write (nulout,*) ' Error in constructing Satellite Error File Name! Using defaults'
      cycle
    endif

    ! Test platform number
    if( iseries <= 0 .Or. iseries > nplatforms ) then
      ! ERROR and exit
      write(nulout,"('invalid platform number: ', i4)") iseries
      write (nulout,*) ' Error in constructing Satellite Error File Name! Using defaults'
      cycle
    endif

    ! if satid and series are ok create the file name "mw_clearsky_error_platformname_satellitenumber_amsua"
    cl_filename = 'mw_clearsky_error_' // &
          & Trim(platform_name(iseries)) // &
          & '_'                           // &
          & Trim(cl_satid)         // &
          & '_amsua'

    ! check the file exists   
    open (ifileid, file = trim(cl_filename), status = 'old', iostat = ioerr)

    if (ioerr /= 0) then
      write (nulout,*) ' No amsua observation error file ' // trim(cl_filename) // ' found! Using defaults'  
      cycle
    endif

    ! if file exists, open file and read input values to the amsua_oberr structure

    write(nulout,*) 'Reading AMSUA observation error file ', cl_filename
    read (ifileid,*) ! read header line
    ios=0
    do while (ios == 0)
      read(ifileid,'(a120)',iostat=ios) clrecord
      if(ios == 0) then
        read(clrecord,*,iostat=ios) ichan_amsua, zerr_noise
        amsua_oberr(i)%oberr(ichan_amsua) = zerr_noise
      endif
    enddo

    close(ifileid)

  enddo

endif

! broadcast new observation errors from processor 1 to other processors
do i = 1, inamsua ! loop over all amsu-a instruments
  itag = 34579 + i
  call mpl_broadcast(amsua_oberr(i)%oberr(:), ktag=itag,cdstring="MW_CLEARSKY_OBERROR_MOD:MW_CLEARSKY_OBERROR_INIT:oberr")
enddo

! display observation error noise terms for each AMSU-A instrument in the output

do i = 1, inamsua

  write(nulout,*) 'Chan Obs_error_noise_term'
  do j = 1, inchan_amsua
    write(nulout,'(i4,1x,f7.3)') j, amsua_oberr(i)%oberr(j)
  enddo
enddo

if (lhook) call dr_hook('MW_CLEARSKY_OBERROR_INIT',1,zhook_handle)
end subroutine mw_clearsky_oberror_init
! --------------------------------------------------------------

! -------------------------------------------------------------
! Compute the situation-dependent observation errors
! -------------------------------------------------------------
subroutine mw_clearsky_oberror_calc(kchan, kamsua, pls5, pci5, pts5, plwp_obs, ptausfc, psnow_depth, perr_final, perr_sit)

! calculate the situation-dependent terms of the observation errors for AMSU-A channels 5 - 8 and combine with noise terms

integer(kind=jpim), intent(in) :: kchan ! AMSU-A channel number of the input observation
integer(kind=jpim), intent(in) :: kamsua ! id for the AMSU-A instrument of the input observation (defined in surad.F90)
real(kind=jprb), intent(in)    :: pls5 ! land fraction
real(kind=jprb), intent(in)    :: pci5 ! sea-ice fraction
real(kind=jprb), intent(in)    :: pts5 ! skin temperature
real(kind=jprb), intent(in)    :: plwp_obs ! liquid water path
real(kind=jprb), intent(in)    :: ptausfc ! surface-to-space transmittance
real(kind=jprb), intent(in)    :: psnow_depth ! snow depth (cm)
real(kind=jprb), intent(out)   :: perr_final ! final observation error
real(kind=jprb), intent(out)   :: perr_sit ! situation-dependent observation error term including emissivity and cloud terms

real(kind=jprb)    :: zerr_surf, zerr_lwp ! emissivity and cloud liquid water path error terms
real(kind=jprb)    :: zerr_noise ! instrument noise term of the observation error
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('MW_CLEARSKY_OBERROR_CALC',0,zhook_handle)


perr_sit = 0.0_jprb ! situation-dependent terms are set to zero for channels 1-4, 6 - 14

zerr_noise = amsua_oberr(kamsua)%oberr(kchan)

! calculate situation-dependent observation error terms (emissivity and liquid water path errors) for channels 5 - 8
! see EUMETSAT fellowship report no. 34 for derivations

if ( kchan>=5 .and. kchan<9 ) then

  if( pls5 /= rmdi .and. pci5 /= rmdi ) then
  ! lsm and seaice not null

    ! lwp and surface emissivity error terms
    if(pls5 < 0.01_jprb .and. pci5 < 0.01_jprb) then
      if(pts5 >= 271.45_jprb) then
          ! open sea with no seaice

        zerr_surf = 0.015_jprb ! estimated uncertainty in emissivity for sea
                                    
        ! calculate liquid water path error
        ! relationship determined empirically from standard deviation of first guess departures
        if( plwp_obs /= rmdi .and. plwp_obs > 0.00_jprb ) then
          if(kchan==5) then
            zerr_lwp = 2.00_jprb*(plwp_obs**2) + 0.79_jprb*plwp_obs ! error due to undetected cloud/precipitation
          elseif(kchan==6) then
            zerr_lwp = 0.54_jprb*(plwp_obs**2) + 0.30_jprb*plwp_obs
          elseif(kchan==7) then
            zerr_lwp = 0.20_jprb*plwp_obs
          else
            zerr_lwp = 0.00_jprb
          endif
        else
          zerr_lwp = 0.00_jprb
        endif

      else
        ! open sea with possible undetected sea ice
        zerr_lwp = 0.00_jprb
        zerr_surf = 0.050_jprb ! estimated uncertainty in emissivity for seaice
      endif
    elseif(pci5 < 0.01_jprb .and. pls5 >= 0.01_jprb) then
      ! land and coast with no seaice
      zerr_lwp = 0.00_jprb
      if(psnow_depth /= rmdi .and. psnow_depth < 1.00_jprb) then
        zerr_surf = 0.022_jprb ! estimated uncertainty in emissivity for snow-free land
      else
        zerr_surf = 0.050_jprb  ! estimated uncertainty in emissivity for snow-covered land
      endif
    else
      ! seaice or seaice/sea mix or seaice/land mix
      zerr_lwp = 0.00_jprb
      zerr_surf = 0.05_jprb ! use estimated uncertainty in emissivity for seaice (highest value)
    endif

  else ! lsm or tsfc not available
    zerr_lwp = 0.00_jprb
    zerr_surf = 0.05_jprb ! use estimated uncertainty in emissivity for seaice (highest value)

  endif! lsm and tsfc not rmdi

  ! combine emissivity errors and lwp errors 
  ! emissivity error term derived from simplified radiative transfer equations eg see English et al IEEE TGRS 2008
  perr_sit = sqrt((zerr_surf*pts5*(ptausfc**2))**2 + zerr_lwp**2)

endif

! combine noise and situation-dependent terms

perr_final = sqrt(zerr_noise**2 + perr_sit**2)



if (lhook) call dr_hook('MW_CLEARSKY_OBERROR_CALC',1,zhook_handle)
end subroutine mw_clearsky_oberror_calc
! --------------------------------------------------------------

end module mw_clearsky_oberror_mod
