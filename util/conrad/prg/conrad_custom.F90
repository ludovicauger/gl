!! $Id$
!>
!! @file conrad_custom.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Fri Apr  1 19:04:21 2011
!! 
!! @brief Program to make custom BUFR files.
!!
!! This program is used to make custom BUFR layouts, ie. files of
!! varying number of subsets, vector lengths, slices (elevations), and
!! number of (empty) advection vectors. It supports the following
!! layouts (dbz=reflectivity, vr=radial wind):
!!  - Cartesian dbz (empty vr)
!!  - Cartesian vr (empty dbz)
!!  - Polar dbz (empty vr)
!!  - Polar vr (empty dbz)
!!  - Polar vr and dbz (combined data)
!!
!! @verbatim
!! Changelog
!! 2011-04-01 Initial (MartinG)
!! 2011-06-22 Added support for combined dbz and vr data in the same
!!            file (MartinG)
!! 2011-07-02 Added new initialization choosing radial wind encoding
!! 2011-10-20 Fixed bug in fillFlag (MartinG)
!! 2011-10-27 Code alpha to rmiss for non-legacy wind (MartinG)
!! 2011-11-04 Changed name form custom.F90 to
!!            conrad_custom.F90 (MartinG)
!! @endverbatim
!<

!>
!! program conrad_custom
!<
program conrad_custom
  use conrad_types,only:conrad_cartesian_meta,conrad_polar_meta,&
       &conrad_polar_comb_meta,conrad_flags
  use conrad_constants,only:imiss,rmiss,cmiss,CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX,&
       &CONRAD_DATATYPE_VR,CONRAD_DATATYPE_DBZ

  use conrad_kinds,only:kindOfInt,kindOfByteInt

  use conrad,only:conradWrite,&
       &conrad_settings,&
       &conradReport,&
       &conradInit,conradOpenWrite,conradCloseWrite
  use conrad_print,only:printConradProduct
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs
  use conrad_statuscodes        !< for status code constants etc
  implicit none

  !intrinsic::iargc
  !intrinsic::getarg
  integer(kind=4)::iargc

  !> Use either of these. Each will contain dBZ OR Vr values:
  type(conrad_cartesian_meta) ::conrad_cartesian
  type(conrad_polar_meta)     ::conrad_polar
  type(conrad_polar_comb_meta)::conrad_polar_comb


  character(len=255)          ::filename
  character(len=255)          ::s             !< dummy
  integer                     ::iret
  integer                     ::verbosity = INFO2 !< verbositylevel (1)
  character(LEN=10)           ::myname='CUSTOM'
  type(conrad_settings)       ::conradSettings
  integer                     ::nAdvVecs = 256

  integer                     ::numarg !< num of args
  character(len=255)           ::arg(32) !< cmdline arg
  integer                     ::i      !< loopvar

  integer:: nx=2,ny=1           !< Cartesian PPI pixel grid dim
  integer::slices = 1           !< slices to fill (elevations)
  character(len=4)::datatype
  character(len=9)::datalayout 
  integer(kind=kindOfByteInt) ::legacywind
  logical::debugmode=.false.    !< debug mode flag

  write(*,*) myname, "$Rev: 11219 $"
  ! Read input and output filenames from command line:
  write(*,*) myname, "Parsing command line args..."
  numarg = iargc() 
  do i = 1, numarg
     call getarg(i, arg(i))
     write ( *, '(2x,i3,2x,a20)' ) i, arg(i)
  enddo

  if(numarg < 2) then
     call usage
     stop 1
  endif

  if ((any(arg == "-h")) .or. (any(arg == "--help"))) then
     call usage
     stop 0
  endif

  write(*,*) myname, "numarg:", numarg

  if(numarg < 3 .or. numarg > 8) then
     write(*,*) myname, "Syntax error"
     call usage
     stop 1
  endif

  read(arg(1),*) nx ! nx = nint(arg(1))
  read(arg(2),*) ny ! ny = nint(arg(2))
  read(arg(3),*) slices ! slices = arg(3)

  nAdvVecs = 256
  if(numarg >= 4) read(arg(4),*) nAdvVecs 

  datatype = "dbz"
  if(numarg >= 5) datatype = trim(arg(5))

  datalayout = "cartesian"
  if(numarg >= 6) datalayout = trim(arg(6))

  legacywind = CFALSE
  if(numarg >= 7) then
     select case (trim(arg(7)))
     case("T") 
        legacywind=CTRUE
     case("F") 
        legacywind=CFALSE
     case("U") 
        legacywind=CUNSET
     case default
        write(*,*) myname,"Invalid option for legacy wind given.&
             & Valid values are 'T' (true) or 'F' (false).&
             & If option is not provided, legacy wind support is&
             & turned off, set to false."
        stop 1
     endselect
  endif
  if(numarg >= 8) then
     select case (trim(arg(8)))
     case("-d") 
        debugmode=.true.
     case default
        write(*,*) myname,"Unrecognized option: ",trim(arg(8))
        stop 1
     endselect
  endif

  write(*,*) myname,"nx:         ",nx
  write(*,*) myname,"ny:         ",ny
  write(*,*) myname,"slices:     ",slices
  write(*,*) myname,"nAdvVecs:   ",nAdvVecs
  write(*,*) myname,"datatype:   ",trim(datatype)
  write(*,*) myname,"legacywind: ",legacywind
  write(*,*) myname,"debugmode:  ",debugmode

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%outputformat = "MFBUFR"
  conradSettings%writeBUFRsettings%n_of_adv_vecs = nAdvVecs
  if(legacywind==CTRUE)then
     conradSettings%writeBUFRsettings%legacy_wind_encoding=CTRUE
  elseif(legacywind==CFALSE)then
     conradSettings%writeBUFRsettings%legacy_wind_encoding=CFALSE
  endif! default value of legacy_wind_encoding is CUNSET
  conradSettings%debugMode    = debugmode

  ! Initialize the conrad module
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  ! Call the internal subroutine that actually fill in the data
  if (datatype == 'vr' .or. datatype == 'dbz') then
     select case (datalayout)
     case('cartesian')
        call fillConradCartesianTypes(conrad_cartesian)
        call printConradProduct(conrad_cartesian)
     case('polar')
        call fillConradPolarTypes(conrad_polar)
        call printConradProduct(conrad_polar)
     case default
        write(*,*) myname,"Unknown datalayout: '",trim(datalayout),"'"
        stop 1
     endselect
  elseif(datatype == 'comb') then
     select case (datalayout)
     case('cartesian')
        write(*,*) myname,"Combined vr and dbz data for Cartesian prod&
             &uct not implemented"
        stop 1
     case('polar')
        call fillConradCombPolarTypes(conrad_polar_comb)
        !call printConradProduct(conrad_polar_comb)
     case default
        write(*,*) myname,"Unknown datalayout: '",trim(datalayout),"'"
        stop 1
     endselect
  else
     write(*,*) myname,"Unknown datatype: '",trim(datatype),"'"
     stop 1
  endif

  write(s, '("nx_",I4.4,"_ny_",I4.4,"_elevs_",I3.3,"_advvecs_",I4.4,&
       &"_",A,"_",A,"_legacywind",I2.2)')&
       &nx,ny,slices,nAdvVecs,trim(datatype),trim(datalayout),&
       &legacywind

  filename='custom_'// trim(s) //'.bfr' 

  write(*,*) myname,"filename: ",trim(filename)

  ! Let the conrad module open the file for writing
  call conradOpenWrite(filename,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  ! Write product to file
  if (datatype == 'vr' .or. datatype == 'dbz') then
     select case (datalayout)
     case('cartesian')
        call conradWrite(conrad_cartesian,iret)
     case('polar')
        call conradWrite(conrad_polar,iret)
     case default
        write(*,*) myname,"Unknown datalayout: '",trim(datalayout),"'"
        stop 1
     endselect
  elseif(datatype == 'comb') then
     select case (datalayout)
     !!case('cartesian')
     !!   call conradWrite(conrad_cartesian_comb,iret)
     case('polar')
        call conradWrite(conrad_polar_comb,iret)
     endselect
  else
     write(*,*) myname,"Unknown datatype: '",trim(datatype),"'"
     stop 1
  endif

  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  if (iret /= STATUSOK) write(*,*) myname, getStatusMsg(iret)
  if (iret /= STATUSOK) stop 1
  ! Write array to BUFR file, will use kunitw (see use statement at
  ! the top)
  !call values2bufr(values,subsets=512)

contains


  !> 
  !! Fills flag data. Note that some conrad flags also affects the
  !! coding of pixel values (eg. is_nodata)
  !<
  subroutine fillFlag(flag,length)
    type(conrad_flags),intent(inout)::flag(:) !< flag
    integer,intent(in)              ::length  !< length

    character(LEN=16) ::subname='fillFlag'
    integer::i
    type(conrad_flags)::blankflag
    write(*,*) myname,subname,"Filling flag values..."
    flag(:) = blankflag
    do i=1,length
       select case (mod(i+2,16))! shift flags a bit
       case(0) 
          flag(i)%is_drizzle     = CTRUE
       case(1) 
          flag(i)%is_rain        = CTRUE
       case(2) 
          flag(i)%is_largedrops  = CTRUE
       case(3) 
          flag(i)%is_rainhail    = CTRUE
       case(4) 
          flag(i)%is_sleet       = CTRUE
       case(5) 
          flag(i)%is_hail        = CTRUE
       case(6) 
          flag(i)%is_drysnow     = CTRUE
       case(7) 
          flag(i)%is_slush       = CTRUE
       case(8) 
          flag(i)%is_crystals    = CTRUE
       case(9) 
          flag(i)%is_rain        = CTRUE
       case(10)
          flag(i)%is_rain        = CTRUE
       case(11)
          flag(i)%is_rain        = CTRUE
       case(12)
          flag(i)%is_rain        = CTRUE
       case(13)
          flag(i)%is_rain        = CTRUE
       case(14)
          flag(i)%is_rain        = CTRUE
       case(15)
          flag(i)%is_nodata      = CTRUE
       endselect
       write(*,*) myname,subname,"flag(",i,")=", flag(i) 
    enddo
  end subroutine fillFlag

  !> 
  !! Fills pixel values. Note that some conrad flags also affects the
  !! coding of pixel values (eg. is_nodata)
  !<
  subroutine fillPixVals(buffer,length,nmin,nmax)
    integer(kind=kindOfInt),intent(inout)::buffer(:) !< buffer
    integer,intent(in)                   ::length    !< length
    integer,intent(in)                   ::nmin      !< min pixelvalue
    integer,intent(in)                   ::nmax      !< max pixelvalue

    integer::i
    character(LEN=16) ::subname='fillPixVals'

    write(*,*) myname,subname,"Filling pixel values... nmin=",nmin,&
         &"nmax=",nmax
    if(nmin < 0 .or. nmax > 255) stop 1
    !if(nmin < 0 .or. nmax > 255) then
    !   buffer(:)=1.
    !   return
    !endif

    do i=1,length
       !buffer(i) = 255 - mod(i,255)
       buffer(i) = nmax - mod(i-1,nmax-nmin+1)
       write(*,*) myname,subname,"buffer(",i,")=", buffer(i) 
    enddo
  end subroutine fillPixVals

  !> 
  !! Routine to fill the conrad struct
  !! 
  !<
  subroutine fillConradCartesianTypes(conrad_cartesian)
    use datetime_conversion, only: datetimeToEpochSecs!,epochSecsToDatetime
    implicit none

    !> data type to be filled
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    character(LEN=16) ::subname='fillConradCart'

    integer::buffersize
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable
    !integer::i

    buffersize=nx*ny

    conrad_cartesian%file_type                    = cmiss
    conrad_cartesian%file_epoch                   = 0
    !conrad_cartesian%area                         = "myfavoriteradar"
    !conrad_cartesian%area                         = "bml"
    conrad_cartesian%product_epoch                =&
         &datetimeToEpochSecs(&
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &0)

    conrad_cartesian%radarinfo%sitename = "My Favorite Radar"

    conrad_cartesian%radarinfo%wmoid           = 1405 !01405
    conrad_cartesian%radarinfo%base_alt        = 102. - 20.
    conrad_cartesian%radarinfo%antenna_height = 20.
    conrad_cartesian%radarinfo%radar_lat_sphere=  59.687
    conrad_cartesian%radarinfo%radar_lon_sphere=   5.090
    conrad_cartesian%radarinfo%radar_lat_wgs84 =  59.854
    conrad_cartesian%radarinfo%radar_lon_wgs84 =   5.090
    !call verifAlloc(conrad_cartesian%cartesian%slices)

    if (.not.allocated(conrad_cartesian%cartesian%slices)) then
       allocate(conrad_cartesian%cartesian%slices(slices),stat=iret)
       if(iret /= 0) then
          write(*,*) myname,subname, "Allocation error: ",&
               &"conrad_cartesian%cartesian%slices(slices)",&
               &slices,iret
          stop 1
       endif
    endif

    do sliceno=1,slices

       ! *** Allocate data arrays

       ! Allocate pixel value array
       if (.not.allocated(conrad_cartesian%cartesian%slices(sliceno)%buffer)) then
          allocate(conrad_cartesian%cartesian%slices(sliceno)%buffer(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_cartesian%cartesian%slices(sliceno)%buffer(&
                  &buffersize)",slices,iret
             stop 1
          endif
       endif

       ! Allocate flag value array
       if (.not.allocated(conrad_cartesian%cartesian%slices(sliceno)%flags)) then
          allocate(conrad_cartesian%cartesian%slices(sliceno)%flags(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_cartesian%cartesian%slices(sliceno)%flags&
                  &(buffersize)",slices,iret
             stop 1
          endif
       endif


       if (size(conrad_cartesian%cartesian%slices) /= slices) then
          write(*,*) myname,subname,&
               &"conrad_cartesian%cartesian%slices) /= slices"
          write(*,*) myname,subname,"This was not expected."
          stop 1
       endif

       conrad_cartesian%cartesian%n_of_slices = slices
       select case(datatype)
       case('dbz')
          conrad_cartesian%cartesian%slices(sliceno)%datatype = &
               &CONRAD_DATATYPE_DBZ
       case('vr')
          conrad_cartesian%cartesian%slices(sliceno)%datatype = &
               &CONRAD_DATATYPE_VR
       endselect
       conrad_cartesian%cartesian%slices(sliceno)%x_size          = nx
       conrad_cartesian%cartesian%slices(sliceno)%y_size          = ny
       conrad_cartesian%cartesian%slices(sliceno)%flags_size      = &
            &conrad_cartesian%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian%cartesian%slices(sliceno)%y_size
       conrad_cartesian%cartesian%slices(sliceno)%buffer_size     = &
            &conrad_cartesian%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian%cartesian%slices(sliceno)%y_size
       conrad_cartesian%cartesian%slices(sliceno)%x_pix_size      =   940.
       conrad_cartesian%cartesian%slices(sliceno)%y_pix_size      =   940.
       conrad_cartesian%cartesian%slices(sliceno)%elevation_angle =   &
            &  0.500*sliceno
       !conrad_cartesian%cartesian%slices(sliceno)%data_min        =   -31.500
       !conrad_cartesian%cartesian%slices(sliceno)%data_max        =    95.500
       !if(datatype=='vr' .and. legacywind==CFALSE)then
       if(conrad_cartesian%cartesian%slices(sliceno)%datatype==&
            &CONRAD_DATATYPE_VR)then
          if(legacywind==CTRUE) then
             conrad_cartesian%cartesian%slices(sliceno)%alpha = 0.5
             conrad_cartesian%cartesian%slices(sliceno)%beta  = -59.75
             conrad_cartesian%cartesian%slices(sliceno)%pix_obs_min = 1
             conrad_cartesian%cartesian%slices(sliceno)%pix_obs_max = &
                  & 239+1 ! since conrad min=1 and not 0
          else
             conrad_cartesian%cartesian%slices(sliceno)%alpha = 0.5
             conrad_cartesian%cartesian%slices(sliceno)%beta =-60.0-.5
             conrad_cartesian%cartesian%slices(sliceno)%pix_obs_min = 1
             conrad_cartesian%cartesian%slices(sliceno)%pix_obs_max = 241
          endif
       else
          conrad_cartesian%cartesian%slices(sliceno)%alpha = 0.5
          conrad_cartesian%cartesian%slices(sliceno)%beta  = -32.0
          conrad_cartesian%cartesian%slices(sliceno)%pix_obs_min =&
               & CONRAD_OBS_N_MIN
          conrad_cartesian%cartesian%slices(sliceno)%pix_obs_max =&
               & CONRAD_OBS_N_MAX
       endif
       conrad_cartesian%cartesian%slices(sliceno)%zr_a            = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%zr_b            = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%is_doppler_mode = CTRUE

       conrad_cartesian%cartesian%slices(sliceno)%start_epoch     =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &1) !start one sec past
       conrad_cartesian%cartesian%slices(sliceno)%end_epoch       =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &11)!end eleven secs past

       conrad_cartesian%cartesian%slices(sliceno)%radar_sensibility=rmiss
       conrad_cartesian%cartesian%slices(sliceno)%radar_constant   =rmiss       
       conrad_cartesian%cartesian%slices(sliceno)%mean_freq   =rmiss       
       conrad_cartesian%cartesian%slices(sliceno)%beamwidth  = 1.0

       call fillPixVals(conrad_cartesian%cartesian%slices(sliceno)%&
            &buffer(:),length=nx*ny,&
            &nmin=conrad_cartesian%cartesian%slices(sliceno)%&
            &pix_obs_min,&
            &nmax=conrad_cartesian%cartesian%slices(sliceno)%&
            &pix_obs_max)
       call fillFlag(conrad_cartesian%cartesian%slices(sliceno)%flags&
            &,length=nx*ny)
    enddo
  end subroutine fillConradCartesianTypes

  !> 
  !! Routine to fill the conrad struct
  !! 
  !<
  subroutine fillConradPolarTypes(conrad_polar)
    use datetime_conversion, only: datetimeToEpochSecs!,epochSecsToDatetime
    implicit none
    !> data type to be filled
    type(conrad_polar_meta),intent(inout)::conrad_polar
    character(LEN=16) ::subname='fillConradPolar'

    integer::buffersize
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable

    buffersize=nx*ny

    conrad_polar%file_type                    = cmiss
    conrad_polar%file_epoch                   = 0
    !conrad_polar%area                         = "myfavoriteradar"
    !conrad_polar%area                         = "bml"
    conrad_polar%product_epoch                =&
         &datetimeToEpochSecs(&
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &0)

    conrad_polar%radarinfo%sitename = "My Favorite Radar"

    conrad_polar%radarinfo%wmoid           = 1405 !01405
    conrad_polar%radarinfo%base_alt        = 102. - 20.
    conrad_polar%radarinfo%antenna_height = 20.
    conrad_polar%radarinfo%radar_lat_sphere=  59.687
    conrad_polar%radarinfo%radar_lon_sphere=   5.090
    conrad_polar%radarinfo%radar_lat_wgs84 =  59.854
    conrad_polar%radarinfo%radar_lon_wgs84 =   5.090

    !call verifAlloc(conrad_polar%polar%slices)

    if (.not.allocated(conrad_polar%polar%slices)) then
       allocate(conrad_polar%polar%slices(slices),stat=iret)
       if(iret /= 0) then
          write(*,*) myname,subname, "Allocation error: ",&
               &"conrad_polar%polar%slices(slices)",&
               &slices,iret
          stop 1
       endif
    endif


    do sliceno=1,slices

       ! *** Allocate data arrays

       ! Allocate pixel value array
       if (.not.allocated(conrad_polar%polar%slices(sliceno)%buffer)) then
          allocate(conrad_polar%polar%slices(sliceno)%buffer(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_polar%polar%slices(sliceno)%buffer(&
                  &buffersize)",slices,iret
             stop 1
          endif
       endif

       ! Allocate flag value array
       if (.not.allocated(conrad_polar%polar%slices(sliceno)%flags)) then
          allocate(conrad_polar%polar%slices(sliceno)%flags(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_polar%polar%slices(sliceno)%flags&
                  &(buffersize)",slices,iret
             stop 1
          endif
       endif


       if (size(conrad_polar%polar%slices) /= slices) then
          write(*,*) myname,subname,&
               &"conrad_polar%polar%slices) /= slices"
          write(*,*) myname,subname,"This was not expected."
          stop 1
       endif

       conrad_polar%polar%n_of_slices = slices
       select case(datatype)
       case('dbz')
       conrad_polar%polar%slices(sliceno)%datatype = &
               &CONRAD_DATATYPE_DBZ
       case('vr')
       conrad_polar%polar%slices(sliceno)%datatype = &
               &CONRAD_DATATYPE_VR
       endselect
       conrad_polar%polar%slices(sliceno)%n_of_bins          = nx
       conrad_polar%polar%slices(sliceno)%n_of_rays          = ny
       conrad_polar%polar%slices(sliceno)%flags_size      = &
            &conrad_polar%polar%slices(sliceno)%n_of_bins *&
            & conrad_polar%polar%slices(sliceno)%n_of_rays
       conrad_polar%polar%slices(sliceno)%buffer_size     = &
            &conrad_polar%polar%slices(sliceno)%n_of_bins *&
            & conrad_polar%polar%slices(sliceno)%n_of_rays
       conrad_polar%polar%slices(sliceno)%rangestep =  940. ![m]
       conrad_polar%polar%slices(sliceno)%anglestep = 1000. ![deg/1000]
       conrad_polar%polar%slices(sliceno)%elevation_angle =   &
            &  0.500*sliceno

       !if(datatype=='vr' .and. legacywind==CFALSE)then
       ! 120/255 = 0.470588235294118
       if(conrad_polar%polar%slices(sliceno)%datatype==&
            &CONRAD_DATATYPE_VR)then
          if(legacywind==CTRUE) then
             conrad_polar%polar%slices(sliceno)%alpha = 0.5
             conrad_polar%polar%slices(sliceno)%beta  = -59.75
             conrad_polar%polar%slices(sliceno)%pix_obs_min = 1
             ! since conrad min=1 and not 0:
             conrad_polar%polar%slices(sliceno)%pix_obs_max = 239+1
          else
             conrad_polar%polar%slices(sliceno)%alpha = 0.4
             conrad_polar%polar%slices(sliceno)%beta  = -60.
             conrad_polar%polar%slices(sliceno)%pix_obs_min = 1
             conrad_polar%polar%slices(sliceno)%pix_obs_max = 255
          endif
       else
          conrad_polar%polar%slices(sliceno)%alpha = 0.5
          conrad_polar%polar%slices(sliceno)%beta  = -32.
          conrad_polar%polar%slices(sliceno)%pix_obs_min =&
               & CONRAD_OBS_N_MIN
          conrad_polar%polar%slices(sliceno)%pix_obs_max =&
               & CONRAD_OBS_N_MAX
       endif

       conrad_polar%polar%slices(sliceno)%zr_a            = rmiss
       conrad_polar%polar%slices(sliceno)%zr_b            = rmiss
       conrad_polar%polar%slices(sliceno)%is_doppler_mode = CTRUE

       conrad_polar%polar%slices(sliceno)%start_epoch     =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &1) !start one sec past
       conrad_polar%polar%slices(sliceno)%end_epoch       =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &11)!end eleven secs past

       conrad_polar%polar%slices(sliceno)%radar_sensibility=rmiss
       conrad_polar%polar%slices(sliceno)%radar_constant   =rmiss       
       conrad_polar%polar%slices(sliceno)%mean_freq   =rmiss       
       conrad_polar%polar%slices(sliceno)%beamwidth  = 1.0
       call fillPixVals(conrad_polar%polar%slices(sliceno)%buffer&
            &,length=nx*ny,&
            &nmin=conrad_polar%polar%slices(sliceno)%pix_obs_min,&
            &nmax=conrad_polar%polar%slices(sliceno)%pix_obs_max)

       call fillFlag(conrad_polar%polar%slices(sliceno)%flags&
            &,length=nx*ny)
       
    enddo
  end subroutine fillConradPolarTypes


  !> 
  !! Routine to fill the conrad combined (dbz and vr) struct
  !! 
  !<
  subroutine fillConradCombPolarTypes(conrad_polar_comb)
    use datetime_conversion, only: datetimeToEpochSecs!,epochSecsToDatetime
    implicit none
    !> Data type to be filled
    type(conrad_polar_comb_meta),intent(inout)::conrad_polar_comb
    character(LEN=26) ::subname='fillConradCombPolarTypes'

    integer::buffersize
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable


    buffersize=nx*ny

    conrad_polar_comb%file_type                    = cmiss
    conrad_polar_comb%file_epoch                   = 0
    !conrad_polar_comb%area                         = "myfavoriteradar"
    !conrad_polar_comb%area                         = "bml"
    conrad_polar_comb%product_epoch                =&
         &datetimeToEpochSecs(&
         &2010,&
         &09,&
         &12,&
         &12,&
         &00,&
         &0)

    conrad_polar_comb%radarinfo%sitename = "My Favorite Radar"

    conrad_polar_comb%radarinfo%wmoid           = 1405 !01405
    conrad_polar_comb%radarinfo%base_alt        = 102. - 20.
    conrad_polar_comb%radarinfo%antenna_height = 20.
    conrad_polar_comb%radarinfo%radar_lat_sphere=  59.687
    conrad_polar_comb%radarinfo%radar_lon_sphere=   5.090
    conrad_polar_comb%radarinfo%radar_lat_wgs84 =  59.854
    conrad_polar_comb%radarinfo%radar_lon_wgs84 =   5.090

    !call verifAlloc(conrad_polar_comb%polar%slices)

    if (.not.allocated(conrad_polar_comb%polar_z%slices)) then
       allocate(conrad_polar_comb%polar_z%slices(slices),stat=iret)
       if(iret /= 0) then
          write(*,*) myname,subname, "Allocation error: ",&
               &"conrad_polar_comb%polar_z%slices(slices)",&
               &slices,iret
          stop 1
       endif
    endif

    if (.not.allocated(conrad_polar_comb%polar_vr%slices)) then
       allocate(conrad_polar_comb%polar_vr%slices(slices),stat=iret)
       if(iret /= 0) then
          write(*,*) myname,subname, "Allocation error: ",&
               &"conrad_polar_comb%polar_vr%slices(slices)",&
               &slices,iret
          stop 1
       endif
    endif


    do sliceno=1,slices

       ! *** Allocate data arrays

       ! Allocate pixel value array dbz
       if (.not.allocated(conrad_polar_comb%polar_z%slices(sliceno)%buffer)) then
          allocate(conrad_polar_comb%polar_z%slices(sliceno)%buffer(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_polar_comb%polar_z%slices(sliceno)%buffer(&
                  &buffersize)",slices,iret
             stop 1
          endif
       endif

       ! Allocate pixel value array vr
       if (.not.allocated(conrad_polar_comb%polar_vr%slices(sliceno)%buffer)) then
          allocate(conrad_polar_comb%polar_vr%slices(sliceno)%buffer(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_polar_comb%polar_vr%slices(sliceno)%buffer(&
                  &buffersize)",slices,iret
             stop 1
          endif
       endif

       ! Allocate flag value array dbz
       if (.not.allocated(conrad_polar_comb%polar_z%slices(sliceno)%flags)) then
          allocate(conrad_polar_comb%polar_z%slices(sliceno)%flags(buffersize),&
               &stat=iret)
          if(iret /= 0) then
             write(*,*) myname,subname, "Allocation error: ",&
                  &"conrad_polar_comb%polar_z%slices(sliceno)%flags&
                  &(buffersize)",slices,iret
             stop 1
          endif
       endif


       if (size(conrad_polar_comb%polar_z%slices) /= slices) then
          write(*,*) myname,subname,&
               &"conrad_polar_comb%polar_z%slices) /= slices"
          write(*,*) myname,subname,"This was not expected."
          stop 1
       endif


       if (size(conrad_polar_comb%polar_vr%slices) /= slices) then
          write(*,*) myname,subname,&
               &"conrad_polar_comb%polar_vr%slices) /= slices"
          write(*,*) myname,subname,"This was not expected."
          stop 1
       endif

       ! dbz
       conrad_polar_comb%polar_z%n_of_slices = slices
       conrad_polar_comb%polar_z%slices(sliceno)%datatype = &
            & CONRAD_DATATYPE_DBZ
       conrad_polar_comb%polar_z%slices(sliceno)%n_of_bins       = nx
       conrad_polar_comb%polar_z%slices(sliceno)%n_of_rays       = ny
       conrad_polar_comb%polar_z%slices(sliceno)%flags_size      = &
            &conrad_polar_comb%polar_z%slices(sliceno)%n_of_bins *&
            & conrad_polar_comb%polar_z%slices(sliceno)%n_of_rays
       conrad_polar_comb%polar_z%slices(sliceno)%buffer_size     = &
            &conrad_polar_comb%polar_z%slices(sliceno)%n_of_bins *&
            & conrad_polar_comb%polar_z%slices(sliceno)%n_of_rays
       conrad_polar_comb%polar_z%slices(sliceno)%rangestep =  940. ![m]
       conrad_polar_comb%polar_z%slices(sliceno)%anglestep = 1000. ![deg/1000]
       conrad_polar_comb%polar_z%slices(sliceno)%elevation_angle =   &
            &  0.500*sliceno
       conrad_polar_comb%polar_z%slices(sliceno)%alpha           =   0.5
       conrad_polar_comb%polar_z%slices(sliceno)%beta            = -32.0
       conrad_polar_comb%polar_z%slices(sliceno)%pix_obs_min =&
               & CONRAD_OBS_N_MIN
       conrad_polar_comb%polar_z%slices(sliceno)%pix_obs_max =&
               & CONRAD_OBS_N_MAX
       conrad_polar_comb%polar_z%slices(sliceno)%zr_a            = rmiss
       conrad_polar_comb%polar_z%slices(sliceno)%zr_b            = rmiss
       conrad_polar_comb%polar_z%slices(sliceno)%is_doppler_mode = CTRUE

       conrad_polar_comb%polar_z%slices(sliceno)%start_epoch     =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &1) !start one sec past
       conrad_polar_comb%polar_z%slices(sliceno)%end_epoch       =&
            &datetimeToEpochSecs(&
            &2010,&
            &09,&
            &12,&
            &12,&
            &00,&
            &11)!end eleven secs past
       
       conrad_polar_comb%polar_z%slices(sliceno)%radar_sensibility=rmiss
       conrad_polar_comb%polar_z%slices(sliceno)%radar_constant   =rmiss       
       conrad_polar_comb%polar_z%slices(sliceno)%mean_freq   =rmiss       

       ! vr
       conrad_polar_comb%polar_z%slices(sliceno)%beamwidth  = 1.0
       conrad_polar_comb%polar_vr%slices(sliceno)%beamwidth  = 1.0
       conrad_polar_comb%polar_vr%n_of_slices = slices
       conrad_polar_comb%polar_vr%slices(sliceno)%datatype = &
            & CONRAD_DATATYPE_VR
       conrad_polar_comb%polar_vr%slices(sliceno)%n_of_bins     = nx
       conrad_polar_comb%polar_vr%slices(sliceno)%n_of_rays     = ny
       conrad_polar_comb%polar_vr%slices(sliceno)%flags_size      = &
            &conrad_polar_comb%polar_vr%slices(sliceno)%n_of_bins *&
            & conrad_polar_comb%polar_vr%slices(sliceno)%n_of_rays
       conrad_polar_comb%polar_vr%slices(sliceno)%buffer_size     = &
            &conrad_polar_comb%polar_vr%slices(sliceno)%n_of_bins *&
            & conrad_polar_comb%polar_vr%slices(sliceno)%n_of_rays
       conrad_polar_comb%polar_vr%slices(sliceno)%rangestep &
            &= conrad_polar_comb%polar_z%slices(sliceno)%rangestep 
       conrad_polar_comb%polar_vr%slices(sliceno)%anglestep &
            &= conrad_polar_comb%polar_z%slices(sliceno)%anglestep 
       conrad_polar_comb%polar_vr%slices(sliceno)%elevation_angle&
            & = conrad_polar_comb%polar_z%slices(sliceno)%elevation_angle

       if(legacywind==CTRUE) then
          conrad_polar_comb%polar_vr%slices(sliceno)%alpha = .5
          conrad_polar_comb%polar_vr%slices(sliceno)%beta = -59.75
          conrad_polar_comb%polar_vr%slices(sliceno)%pix_obs_min = 1
          conrad_polar_comb%polar_vr%slices(sliceno)%pix_obs_max = &
               & 239+1 ! since conrad min=1 and not 0
       else
          conrad_polar_comb%polar_vr%slices(sliceno)%alpha = .4
          conrad_polar_comb%polar_vr%slices(sliceno)%beta = -60.
          conrad_polar_comb%polar_vr%slices(sliceno)%pix_obs_min = 1
          conrad_polar_comb%polar_vr%slices(sliceno)%pix_obs_max = 255
       endif
       conrad_polar_comb%polar_vr%slices(sliceno)%zr_a = rmiss
       conrad_polar_comb%polar_vr%slices(sliceno)%zr_b = rmiss
       conrad_polar_comb%polar_vr%slices(sliceno)%is_doppler_mode = CTRUE
       conrad_polar_comb%polar_vr%slices(sliceno)%start_epoch     =&
            & conrad_polar_comb%polar_z%slices(sliceno)%start_epoch 
       conrad_polar_comb%polar_vr%slices(sliceno)%end_epoch       =&
            &conrad_polar_comb%polar_z%slices(sliceno)%end_epoch 

       conrad_polar_comb%polar_vr%slices(sliceno)%radar_sensibility=&
            & conrad_polar_comb%polar_z%slices(sliceno)%radar_sensibility
       conrad_polar_comb%polar_vr%slices(sliceno)%radar_constant =&
            & conrad_polar_comb%polar_z%slices(sliceno)%radar_constant   
       conrad_polar_comb%polar_vr%slices(sliceno)%mean_freq  =&
            & conrad_polar_comb%polar_z%slices(sliceno)%mean_freq  

       ! fill with data
       call fillPixVals(conrad_polar_comb%polar_z%slices(sliceno)%buffer(:)&
            &,length=nx*ny,&
            &nmin=conrad_polar_comb%polar_z%slices(sliceno)%&
            &pix_obs_min,&
            &nmax=conrad_polar_comb%polar_z%slices(sliceno)%&
            &pix_obs_max)
       call fillPixVals(conrad_polar_comb%polar_vr%slices(sliceno)%buffer(:)&
            &,length=nx*ny,&
            &nmin=conrad_polar_comb%polar_vr%slices(sliceno)%&
            &pix_obs_min,&
            &nmax=conrad_polar_comb%polar_vr%slices(sliceno)%&
            &pix_obs_max)
       call fillFlag(conrad_polar_comb%polar_z%slices(sliceno)%flags&
            &,length=nx*ny)
       !NOTE: flags of polar_vr is not set, as it is not used by conrad

    enddo
  end subroutine fillConradCombPolarTypes


  !> 
  !! Print usage info
  !< 
 subroutine usage
    implicit none
    write(*,*) "Usage: &
         &custom [-h|--help]"
    write(*,*) "  <nx (=n_of_bins=vector length)>"
    write(*,*) "  <ny (=n_of_rays=subsets)>"
    write(*,*) "  <slices (=nbr of elevations)>"
    write(*,*) "  [<nAdvVecs (=nbr of advection vectors, default:256)>]"
    write(*,*) "  [<datatype &
         &(='dbz' (default), 'vr' or 'comb' (lowercase))>]"
    write(*,*) "  [<datalayout (='cartesian' (default) or 'polar')>]"
    write(*,*) "  [<legacywind ('T' to code radial winds in legacy&
         & mode,"
    write(*,*) "                &
         &'F' to code radial winds keeping CONRAD internal values&
         & (default), or"
   write(*,*) "                &
        &'U' to leave this value unset, to test how&
         & CONRAD copes with that...)>]"
   write(*,*) "  [-d (debug mode: dump internal data to files,&
        & default: false)]"
  end subroutine usage

end program conrad_custom
