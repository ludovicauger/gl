!! $Id$

!>
!! @file conrad_dummy.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Jun 23 13:57:04 2011
!! 
!! @brief Simple example code, put outside conrad-core, to show how
!! one can link local readers to conrad-core.
!! 

!! @verbatim
!! Changelog
!! 2011-06-23 Initial (MartinG)
!! 2011-07-03 Update according to mandatory legacy wind setting
!!            (MartinG)
!! 2011-11-04 Changed name form dummy.F90 to
!!            conrad_dummy.F90 (MartinG)
!! @endverbatim
!<

!>
!! Program conrad_dummy writes dbz values to a Meteo-France BUFR file,
!! leaving radial wind values unset.
!! 
!<
program conrad_dummy

  ! Include the conrad internal data type we want to use:
  use conrad_types,only:conrad_cartesian_meta,conrad_flags

  ! Include some conrad constants:
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX

  ! Include core routines:
  use conrad,only:conradWrite,&
       &conrad_settings,&
       &conradReport,&
       &conradInit,conradOpenWrite,conradCloseWrite

  ! for status code constants etc
  use conrad_statuscodes 

  ! Include support libraries
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs

  implicit none

  ! We make a choice here, to work with *Cartesian* data structure
  ! and we call it *_Z to indicate that we intend to fill it with
  ! *reflectivity* data
  type(conrad_cartesian_meta) ::conrad_cartesian_Z
  character(len=255)          ::filename
  character(len=255)          ::s             !< dummy
  integer                     ::iret
  integer                     ::verbosity = INFO2 !< verbositylevel (1)
  character(LEN=10)           ::myname='DUMMY'
  type(conrad_settings)       ::conradSettings

  ! Initialize the conrad module
  conradSettings%verbosity    = verbosity
  conradSettings%outputformat = "MFBUFR"
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  ! Call the internal subroutine that actually fill in the data
  call fillDummyData(conrad_cartesian_Z)

  ! Print something:
  write(*,*)myname, "conrad_cartesian_Z%cartesian%n_of_slices",&
       &conrad_cartesian_Z%cartesian%n_of_slices
  write(*,*)myname, "conrad_cartesian_Z%cartesian%slices(1)%beamwidth",&
       conrad_cartesian_Z%cartesian%slices(1)%beamwidth

  ! Make a nice filename:  [YYYY,MM,DD,H,M,S]
  write(s, '(I4,I2.2,I2.2,I2.2,I2.2,I0.0)' )& !discard seconds
       & epochSecsToDatetime(conrad_cartesian_Z%product_epoch)
  filename='dummy_'// trim(s) //'.bfr' ! hotpixel_YYYYMMDDHHMM.bfr

  write(*,*) myname,"filename:",trim(filename)

  ! Let the conrad module open the file for writing
  call conradOpenWrite(filename,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradWrite(conrad_cartesian_Z,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

contains

  !> 
  !! Routine to fill the conrad types
  !! @param conrad_cartesian_Z Data type to be filled
  !! 
  !<
  subroutine fillDummyData(conrad_cartesian_Z)
    use datetime_conversion, only: datetimeToEpochSecs
    implicit none

    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian_Z
    character(LEN=14) ::subname='fillDummyData'

    type(conrad_flags)::flag
    integer,parameter:: nx=512,ny=512 !< Cartesian PPI pixel grid dim
    integer::buffersize=nx*ny
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable
    integer::slices = 1         !< slices to fill

    conrad_cartesian_Z%file_type                    = cmiss
    conrad_cartesian_Z%file_epoch                   = 0
    conrad_cartesian_Z%product_epoch                =&
         &datetimeToEpochSecs(&
         &2011,&
         &06,&
         &23,&
         &12,&
         &00,&
         &0)

    conrad_cartesian_Z%radarinfo%sitename = "My Dummy Radar"

    conrad_cartesian_Z%radarinfo%wmoid           = 1234
    conrad_cartesian_Z%radarinfo%base_alt        = 100.
    conrad_cartesian_Z%radarinfo%antenna_height = 20.
    conrad_cartesian_Z%radarinfo%radar_lat_sphere=  59.687
    conrad_cartesian_Z%radarinfo%radar_lon_sphere=   5.090
    conrad_cartesian_Z%radarinfo%radar_lat_wgs84 =  59.854
    conrad_cartesian_Z%radarinfo%radar_lon_wgs84 =   5.090

    if (.not.allocated(conrad_cartesian_Z%cartesian%slices)) then
       allocate(conrad_cartesian_Z%cartesian%slices(slices),stat=iret)
       if(iret /= 0) then
          write(*,*) myname,subname, "Allocation error: ",&
               &"conrad_cartesian_Z%cartesian%slices(slices)",&
               &slices,iret
          stop 1
       endif
    endif


    do sliceno=1,slices

       ! *** Allocate data arrays

       ! Allocate pixel value array
       if (.not.allocated(conrad_cartesian_Z%cartesian%slices(sliceno)%buffer)) then
          allocate(conrad_cartesian_Z%cartesian%slices(sliceno)%buffer(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_cartesian_Z%cartesian%slices(sliceno)%buffer(&
                  &buffersize)",slices,iret
             stop 1
          endif
       endif

       ! Allocate flag value array
       if (.not.allocated(conrad_cartesian_Z%cartesian%slices(sliceno)%flags)) then
          allocate(conrad_cartesian_Z%cartesian%slices(sliceno)%flags(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_cartesian_Z%cartesian%slices(sliceno)%flags&
                  &(buffersize)",slices,iret
             stop 1
          endif
       endif


       if (size(conrad_cartesian_Z%cartesian%slices) /= slices) then
          write(*,*) myname,subname,&
               &"conrad_cartesian_Z%cartesian%slices) /= slices"
          write(*,*) myname,subname,"This was not expected."
          stop 1
       endif

       conrad_cartesian_Z%cartesian%n_of_slices = slices
       conrad_cartesian_Z%cartesian%slices(sliceno)%datatype = "dbz"       

       conrad_cartesian_Z%cartesian%slices(sliceno)%x_size          = nx
       conrad_cartesian_Z%cartesian%slices(sliceno)%y_size          = ny
       conrad_cartesian_Z%cartesian%slices(sliceno)%flags_size      = &
            &conrad_cartesian_Z%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian_Z%cartesian%slices(sliceno)%y_size
       conrad_cartesian_Z%cartesian%slices(sliceno)%buffer_size     = &
            &conrad_cartesian_Z%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian_Z%cartesian%slices(sliceno)%y_size
       conrad_cartesian_Z%cartesian%slices(sliceno)%x_pix_size      =   940.
       conrad_cartesian_Z%cartesian%slices(sliceno)%y_pix_size      =   940.
       conrad_cartesian_Z%cartesian%slices(sliceno)%elevation_angle =     0.500
       conrad_cartesian_Z%cartesian%slices(sliceno)%alpha            =    0.500     
       conrad_cartesian_Z%cartesian%slices(sliceno)%beta            =   -32.000     
       conrad_cartesian_Z%cartesian%slices(sliceno)%pix_obs_min =&
            & CONRAD_OBS_N_MIN
       conrad_cartesian_Z%cartesian%slices(sliceno)%pix_obs_max =&
            & CONRAD_OBS_N_MAX
       
       conrad_cartesian_Z%cartesian%slices(sliceno)%radar_sensibility = rmiss
       conrad_cartesian_Z%cartesian%slices(sliceno)%radar_constant    = rmiss
       conrad_cartesian_Z%cartesian%slices(sliceno)%is_doppler_mode   = CTRUE
       conrad_cartesian_Z%cartesian%slices(sliceno)%mean_freq       = rmiss
       conrad_cartesian_Z%cartesian%slices(sliceno)%beamwidth       = 1.0
       conrad_cartesian_Z%cartesian%slices(sliceno)%zr_a            = rmiss
       conrad_cartesian_Z%cartesian%slices(sliceno)%zr_b            = rmiss
       conrad_cartesian_Z%cartesian%slices(sliceno)%start_epoch     =&
            &datetimeToEpochSecs(&
            &2011,&
            &06,&
            &23,&
            &12,&
            &00,&
            &1) !start one sec past
       conrad_cartesian_Z%cartesian%slices(sliceno)%end_epoch       =&
            &datetimeToEpochSecs(&
            &2011,&
            &06,&
            &23,&
            &12,&
            &00,&
            &11)!end eleven secs past


       ! Fill pixel values:
       ! Warning: In this test, put all pixel values to 81.
       ! (u = alpha*x + beta = 0.5*81.-32 = 8.5 dBZ)
       conrad_cartesian_Z%cartesian%slices(sliceno)%buffer(:)=81
       ! Fill flag data:
       ! Warning: In this test, put all pixels to rainy:
       flag%is_rain=CTRUE
       conrad_cartesian_Z%cartesian%slices(sliceno)%flags(:)=flag
    enddo

  end subroutine fillDummyData
end program conrad_dummy
