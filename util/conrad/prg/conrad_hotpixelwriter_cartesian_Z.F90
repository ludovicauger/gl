!! $Id$
!>
!! @file conrad_hotpixelwriter_cartesian_Z.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar  3 18:56:22 2011
!! 
!! @brief Example file for creating a Cartesian Meteo-France BUFR
!!  file containing radar reflectivity data.
!! 
!! @verbatim
!! Changelog
!! 2011-03-03 Initial (MartinG)
!! 2011-11-04 Changed name form hotpixelwriter_cartesian_Z.F90 to
!!            conrad_hotpixelwriter_cartesian_Z.F90 (MartinG)
!! 2012-03-09 Activated code that was commented out, leading to no
!!            hot pixel... (MartinG)
!! @endverbatim
!<

!>
!! Program conrad_hotpixelwriter_cartesian_Z
!! 
!<
program conrad_hotpixelwriter_cartesian_Z
  use conrad_types,only:conrad_cartesian_meta
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX
  use conrad,only:conradWrite,&
       &conrad_settings,&
       &conradReport,&
       &conradInit,conradOpenWrite,conradCloseWrite
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs
  use conrad_statuscodes        ! for status code constants etc
  implicit none
  
  ! We make a choice here, to work with *Cartesian* data structure
  ! and we call it *_Z to indicate that we intend to fill it with
  ! *reflectivity* data
  type(conrad_cartesian_meta) ::conrad_cartesian_Z
  character(len=255)          ::filename
  character(len=255)          ::s             !< dummy
  integer                     ::iret
  integer                     ::verbosity = INFO2 !< verbositylevel (1)
  character(LEN=10)           ::myname='HPW_Cart'
  type(conrad_settings)       ::conradSettings


  ! Internal subroutine that fill in the settings
  call fillConradSettings(conradSettings)

  call conradReport ! dbg

  ! Initialize the conrad module
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  ! Call the internal subroutine that actually fill in the data
  call fillConradTypes(conrad_cartesian_Z)

  ! Print something:
  write(*,*)myname, "conrad_cartesian_Z%cartesian%n_of_slices",&
       &conrad_cartesian_Z%cartesian%n_of_slices
  write(*,*)myname, "conrad_cartesian_Z%cartesian%slices(1)%beamwidth",&
       conrad_cartesian_Z%cartesian%slices(1)%beamwidth


  ! Make a nice filename:  [YYYY,MM,DD,H,M,S]
  write(s, '(I4,I2.2,I2.2,I2.2,I2.2,I0.0)' )& !discard seconds
       & epochSecsToDatetime(conrad_cartesian_Z%product_epoch)
  filename='hotpixel_'// trim(s) //'.bfr' ! hotpixel_YYYYMMDDHHMM.bfr

  write(*,*) myname,"filename:",trim(filename)

  ! Let the conrad module open the file for writing
  call conradOpenWrite(filename,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradWrite(conrad_cartesian_Z,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, getStatusMsg(iret)
     stop 1
  endif
  
contains

  !> 
  !! Fill conrad settings
  !! @param conradSettings conrad settings
  !! 
  !<
  subroutine fillConradSettings(conradSettings)
    type(conrad_settings),intent(inout)::conradSettings
    
    ! @note indicate what will be a good value for jwork, given nx, ny
    !conradSettings%jwork        = 4096000
    conradSettings%verbosity    = verbosity
    conradSettings%outputformat = "MFBUFR"
    conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  end subroutine fillConradSettings

  
  !> 
  !! Routine to fill the conrad struct
  !! @param conrad_cartesian_Z Data type to be filled
  !! 
  !<
  subroutine fillConradTypes(conrad_cartesian_Z)
    use datetime_conversion, only: datetimeToEpochSecs!,epochSecsToDatetime
    !use conrad_print
    use conrad_types,only:conrad_flags
    implicit none
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian_Z
    character(LEN=12) ::subname='fillConrad'

    type(conrad_flags):: flag
    
    integer,parameter:: nx=512,ny=512 !< Cartesian ppi pixel grid dim
    integer::buffersize=nx*ny
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable
    integer::slices = 1         !< slices to fill

    conrad_cartesian_Z%file_type                    = cmiss
    conrad_cartesian_Z%file_epoch                   = 0
    !conrad_cartesian_Z%area                         = "myfavoriteradar"
    !conrad_cartesian_Z%area                         = "bml"
    conrad_cartesian_Z%product_epoch                =&
         &datetimeToEpochSecs(&
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &0)
    !conrad_cartesian_Z%product_type                 = "ppi"
    !conrad_cartesian_Z%ss_or_mos                    = "ss"

    conrad_cartesian_Z%radarinfo%sitename = "My Favorite Radar"

    conrad_cartesian_Z%radarinfo%wmoid           = 1405 !01405
    !conrad_cartesian_Z%radarinfo%radar_alt       = 102.000
    conrad_cartesian_Z%radarinfo%base_alt        = 102. - 20.
    conrad_cartesian_Z%radarinfo%antenna_height = 20.
    conrad_cartesian_Z%radarinfo%radar_lat_sphere=  59.687
    conrad_cartesian_Z%radarinfo%radar_lon_sphere=   5.090
    conrad_cartesian_Z%radarinfo%radar_lat_wgs84 =  59.854
    conrad_cartesian_Z%radarinfo%radar_lon_wgs84 =   5.090

    !call verifAlloc(conrad_cartesian_Z%cartesian%slices)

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
       
       !> *** Allocate data arrays
       
       !> Allocate pixel value array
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
       
       !> Allocate flag value array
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
    conrad_cartesian_Z%cartesian%slices(sliceno)%x_pix_size      = 940.
    conrad_cartesian_Z%cartesian%slices(sliceno)%y_pix_size      = 940.
    conrad_cartesian_Z%cartesian%slices(sliceno)%elevation_angle =   0.500
    conrad_cartesian_Z%cartesian%slices(sliceno)%alpha           =   0.500     
    conrad_cartesian_Z%cartesian%slices(sliceno)%beta            = -32.000     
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
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &1) !start one sec past
    conrad_cartesian_Z%cartesian%slices(sliceno)%end_epoch       =&
         &datetimeToEpochSecs(&
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &11)!end eleven secs past


    ! Deal with the pixel values, eg. the reflectivity data:

    ! pixel value of 0 means missing data
    ! (see also flag section, for "nodata" flag)
    conrad_cartesian_Z%cartesian%slices(sliceno)%buffer(:) = 0

    !! 512*255.5=130816
    ! Use PR pixel value 200 (=> MF pixel value of 78.5)
    conrad_cartesian_Z%cartesian%slices(sliceno)%buffer(130816) = 200

    ! Deal with the flags (quality flags, classification flags):
    conrad_cartesian_Z%cartesian%slices(sliceno)%flags(:) = flag
    !! 512*255.5=130816
    flag%is_rain = CTRUE
    conrad_cartesian_Z%cartesian%slices(sliceno)%flags(130816) = flag

    ! Deal with radial winds (Vr) (unimplemented):
    !conrad_cartesian_Z%cartesian%slices(sliceno)%vr(:) = xxx
 enddo

end subroutine fillConradTypes


!!$  interface verifAlloc
!!$     subroutine verifAllocInt(vector,size)
!!$       integer,intent(inout)::vector
!!$       if (.not.allocated(vector)) then
!!$          allocate(conrad_cartesian_Z%cartesian%slices(sliceno)&
!!$               &%buffer(buffersize),stat=iret)
!!$          if(iret /= 0) then
!!$             write(*,*) myname, &
!!$                  &"Allocation error (conrad_cartesian_Z%cartesian%sli&
!!$                  &ces(sliceno)%buffer): ",iret
!!$             !irc=iret
!!$             return
!!$          endif
!!$       end if
!!$     end subroutine verifAllocInt
!!$  end interface

end program conrad_hotpixelwriter_cartesian_Z
