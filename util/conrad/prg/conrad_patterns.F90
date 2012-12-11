!! $Id$
!>
!! @file conrad_patterns.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue Apr 12 10:07:59 2011
!! 
!! @brief Program to make test patterns.
!!
!! This is used to verify that all pixels are taken into account, and
!! appear at the right place.
!! 
!! 
!! @verbatim
!! Changelog
!! 2011-04-12 Initial (MartinG)
!! 2011-11-04 Changed name form patterns.F90 to
!!            conrad_patterns.F90 (MartinG)
!! @endverbatim
!<

!>
!! program conrad_patterns
!<
program conrad_patterns
  use conrad_types,only:conrad_cartesian_meta,conrad_polar_meta,&
       &conrad_flags
  use conrad_constants,only:imiss,rmiss,cmiss,CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX

  use conrad_kinds
  use conrad,only:conradWrite,&
       &conrad_settings,&
       &conradReport,&
       &conradInit,conradOpenWrite,conradCloseWrite
  use conrad_print,only:printConradProduct
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs
  use conrad_statuscodes        !< for status code constants etc
  use conrad_stats,only:conradStatistics
  use conrad_conv,only:replaceKeywords,getStartEndIdx,&
       & getReplacementKeys

  implicit none
  !intrinsic::iargc
  intrinsic::getarg
  integer(kind=4)::iargc

  !> Use either of these. Each will contain dBZ OR Vr values:
  type(conrad_cartesian_meta) ::conrad_cartesian
  !type(conrad_polar_meta)     ::conrad_polar

  character(len=255)          ::filename
  integer                     ::iret
  integer                     ::verbosity = INFO2 !< verbositylevel (1)
  character(LEN=10)           ::myname='PATTERNS'
  type(conrad_settings)       ::conradSettings

  integer                     ::numarg !< num of args
  character(len=255)          ::arg(32) !< cmdline arg
  integer                     ::i      !< loopvar

  integer::ndimx=512,ndimy=512   !< Cartesian PPI pixel grid dim
  integer,parameter::slices = 12 !< slices to fill (elevations)
  !real,parameter::elevs(slices)&
  !&= (/0.5,1.0,1.4,2.,3.,4.,5.,6.,7.,8.,9.,10./)
  character(len=3)::datatype = "dbz"
  !character(len=9)::datalayout 
  character(len=255)::pattern
  integer::datetime(6)
  integer(kind=kindOfInt)::wmoid
  real(kind=kindOfReal)::latsphere,lonsphere,basealt
  write(*,*) myname, "$Rev$"

  ! *** Parse command line options
  write(*,*) myname, "Parsing command line args..."
  numarg = iargc() 
  do i = 1, numarg
     call getarg(i, arg(i))
     write ( *, '(2x,i3,2x,a20)' ) i, arg(i)
  enddo

  if(numarg < 1) then
     call usage
     stop 1
  endif

  if ((any(arg == "-h")) .or. (any(arg == "--help"))) then
     call usage
     stop 0
  endif

  write(*,*) myname, "numarg:", numarg

  if(numarg < 7 .or. numarg > 8) then
     write(*,*) myname, "Syntax error"
     call usage
     stop 1
  endif

  ! <pattern name> <WMOID> <lat> <lon> <alt> <YYYYMMDD> <HHMMSS>

  ! <pattern name>
  pattern=trim(arg(1))
  ! <WMOID> 
  read(arg(2),*) wmoid
  ! <lat> 
  read(arg(3),*) latsphere
  ! <lon> 
  read(arg(4),*) lonsphere
  ! <basealt> 
  read(arg(5),*) basealt
  ! <YYYYMMDD>
  read(arg(6),'(I4.4,I2.2,I2.2)') datetime(1:3)
  ! <HHMMSS>  
  read(arg(7),'(I2.2,I2.2,I2.2)') datetime(4:6)
  ! [<filename>]
  filename="%Y%m%d%H_%WMOID.bfr"
  if(numarg>=8) filename=trim(arg(8))


  write(*,*) myname, "pattern: ",trim(pattern)
  write(*,*) myname, "wmoid:",wmoid
  write(*,*) myname, "latsphere:",latsphere
  write(*,*) myname, "lonsphere:",lonsphere
  write(*,*) myname, "basealt:",basealt
  write(*,*) myname, "datetime:",datetime
  write(*,*) myname, "filename: ",trim(filename)

  ! *** Use conrad

  call fillConradSettings(conradSettings)
  ! Initialize the conrad module
  
  call conradInit(conradSettings)

  ! Print some info
  call conradReport


  call fillConradCartesianTypesP(conrad_cartesian)

  call replaceKeywords(filename,conrad_cartesian)
  write(*,*) myname, "filename: ",trim(filename)

  select case(pattern)
     case("singleobs")
        do i=1,slices
           call cleanSlice(conrad_cartesian,sliceno=i)
        enddo
        call fillSingleobs(conrad_cartesian,nxpos=255,nypos=255,&
             &sliceno=1,pixval=100)
     case("singleprofile")
        do i=1,slices
           call cleanSlice(conrad_cartesian,sliceno=i)
           call fillSingleobs(conrad_cartesian,nxpos=255,nypos=255,&
                &sliceno=i,pixval=100)
        enddo
     case("threepoints")
        do i=1,slices
           call cleanSlice(conrad_cartesian,sliceno=i)
        enddo
        call fillThreepoints(conrad_cartesian,sliceno=1)
     case("uniforminc")
        do i=1,slices
           call cleanSlice(conrad_cartesian,sliceno=i)
        enddo
        call fillUniformInc(conrad_cartesian,sliceno=1)
     case default
        write(*,*) myname, "Unrecognized pattern: ",trim(pattern)
        write(*,*) myname, "Aborting."
        stop 1
  endselect

  call conradStatistics(conrad_cartesian)
  do i=1,slices
     call batorCheckCartesian(conrad_cartesian,i)
  enddo

  call conradOpenWrite(filename,iret)
  write(*,*) myname, getStatusMsg(iret)
  if (iret /= STATUSOK) stop 1

  call conradWrite(conrad_cartesian,iret)
  write(*,*) myname, getStatusMsg(iret)
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  if (iret /= STATUSOK) write(*,*) myname, getStatusMsg(iret)
  if (iret /= STATUSOK) stop 1

  call conradStatistics(conrad_cartesian)
  do i=1,slices
     call batorCheckCartesian(conrad_cartesian,i)
  enddo

contains

  !> 
  !! Routine to fill the conrad struct
  !! 
  !<
  subroutine fillConradCartesianTypesP(conrad_cartesian)
    use datetime_conversion, only: datetimeToEpochSecs!,epochSecsToDatetime
    !use conrad_print
    !use conrad_types,only:conrad_flags
    implicit none
    !> Data type to be filled
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    character(LEN=16) ::subname='fillConradCart'

    !type(conrad_flags):: flag


    integer::buffersize
    integer::iret               !< return value holder 
    integer::sliceno            !< loop variable
    
    buffersize=ndimx*ndimy

    conrad_cartesian%file_type                    = cmiss
    conrad_cartesian%file_epoch                   = &
         &datetimeToEpochSecs(datetime)
    conrad_cartesian%product_epoch                =&
         &datetimeToEpochSecs(datetime)

    conrad_cartesian%radarinfo%sitename = "My Favorite Radar"

    conrad_cartesian%radarinfo%wmoid           = wmoid
    conrad_cartesian%radarinfo%base_alt        = basealt - .5
    conrad_cartesian%radarinfo%antenna_height = .5
    conrad_cartesian%radarinfo%radar_lat_sphere=  latsphere
    conrad_cartesian%radarinfo%radar_lon_sphere=  lonsphere
    conrad_cartesian%radarinfo%radar_lat_wgs84 =  rmiss
    conrad_cartesian%radarinfo%radar_lon_wgs84 =  rmiss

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
       conrad_cartesian%cartesian%slices(sliceno)%datatype = datatype
       conrad_cartesian%cartesian%slices(sliceno)%elevation_angle =   &
            &  0.500*sliceno + (sliceno-1)*.7
       conrad_cartesian%cartesian%slices(sliceno)%start_epoch     =&
            &datetimeToEpochSecs(datetime)
       conrad_cartesian%cartesian%slices(sliceno)%end_epoch       =&
            &datetimeToEpochSecs(datetime)
       conrad_cartesian%cartesian%slices(sliceno)%alpha            =    0.500     
       conrad_cartesian%cartesian%slices(sliceno)%beta            =   -32.000     
       conrad_cartesian%cartesian%slices(sliceno)%pix_obs_min =&
            & CONRAD_OBS_N_MIN
       conrad_cartesian%cartesian%slices(sliceno)%pix_obs_max =&
            & CONRAD_OBS_N_MAX
       conrad_cartesian%cartesian%slices(sliceno)%radar_sensibility = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%radar_constant    = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%azimuth_speed    = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%is_doppler_mode  = CTRUE
       conrad_cartesian%cartesian%slices(sliceno)%mean_freq  = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%beamwidth  = 1.0
       conrad_cartesian%cartesian%slices(sliceno)%zr_a       = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%zr_b       = rmiss
       conrad_cartesian%cartesian%slices(sliceno)%x_size     = ndimx
       conrad_cartesian%cartesian%slices(sliceno)%y_size     = ndimy
       conrad_cartesian%cartesian%slices(sliceno)%x_pix_size =   940.
       conrad_cartesian%cartesian%slices(sliceno)%y_pix_size =   940.

       conrad_cartesian%cartesian%slices(sliceno)%flags_size = &
            &conrad_cartesian%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian%cartesian%slices(sliceno)%y_size
       conrad_cartesian%cartesian%slices(sliceno)%buffer_size = &
            &conrad_cartesian%cartesian%slices(sliceno)%x_size *&
            & conrad_cartesian%cartesian%slices(sliceno)%y_size
    enddo
  end subroutine fillConradCartesianTypesP

  !> 
  !! 
  !! @param conrad_cartesian conrad product
  !! @param sliceno slice number
  !! 
  !! Picture layout for the Cartesian version, in case of 512*512.
  !! Indicis of the buffer array is put according to placement in
  !! image. North is up.
  !! Note that BATOR may have a cut-off (radial range), so that
  !! ie. buffer(1) will not be considered
  !!
  !! @verbatim
  !! 1,            2,      3,.......,512
  !! 512*1+1,      512*1+2,.........,512*1+512
  !! 512*2+1,      512*2+2,.........,512*2+512
  !! .
  !! .
  !! .
  !! 512*(512-1)+1,512*(512-1)+2,...,512*(512-1)+512
  !! @endverbatim
  !!
  !!For pix_size 940 m: (512/2)*940~=240km. 160km/940m~=170
  !! Create the following pattern:
  !! @verbatim
  !!
  !! |^^^^^^^^^^^^^^^^|
  !! |                |
  !! |                |
  !! |                |
  !! |   z            |
  !! |                |
  !! |                |
  !! |                |
  !! |       x        |
  !! |                |
  !! |                |
  !! |       y        |
  !! |                |
  !! |                |
  !! |                |
  !! |                |
  !! |                |
  !! ^^^^^^^^^^^^^^^^^^
  !! 
  !! x=120  u_x=.5*120-32=28 [dBZ] (alpha=.5,beta=-32)
  !! y=100  u_y=.5*100-32=18 [dBZ] (alpha=.5,beta=-32)
  !! z=110  u_y=.5*110-32=23 [dBZ] (alpha=.5,beta=-32)
  !! @endverbatim
  !<
  subroutine fillThreepoints(conrad_cartesian,sliceno)
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    integer(kind=kindOfInt),intent(in)::sliceno

    type(conrad_flags)::flag
    type(conrad_flags)::blankflag

    character(LEN=16) ::subname='fillThreepoints'

    integer(kind=kindOfInt)::pixvalx
    integer(kind=kindOfInt)::pixvaly
    integer(kind=kindOfInt)::pixvalz

    integer(kind=kindOfInt)::pixposx
    integer(kind=kindOfInt)::pixposy
    integer(kind=kindOfInt)::pixposz

    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Filling data on slice ",sliceno

    pixvalx=120
    pixvaly=100
    pixvalz=110

    ! Pass thinning (BATOR: ifreq=5):
    ! i_x = (255,255) => (255-1)*512+255= 130303
    pixposx = 130303
    conrad_cartesian%cartesian%slices(sliceno)%buffer(pixposx) = pixvalx
    flag = blankflag
    flag%is_rain = CTRUE
    conrad_cartesian%cartesian%slices(sliceno)%flags(pixposx) = flag

    ! Pass thinning (BATOR: ifreq=5):
    ! i_y = (255,255+150) => (255-1+150)*512+255=207103
    pixposy = 207103
    conrad_cartesian%cartesian%slices(sliceno)%buffer(pixposy) = pixvaly
    flag = blankflag
    flag%is_largedrops = CTRUE
    conrad_cartesian%cartesian%slices(sliceno)%flags(pixposy) = flag

    ! Pass thinning (BATOR: ifreq=5):
    ! i_z = (255-170/2,255-170/2) 
    !=> (255-1-170/2)*512+(255-170/2)= 86698
    pixposz = 86698
    conrad_cartesian%cartesian%slices(sliceno)%buffer(pixposz) = pixvalz
    flag = blankflag
    flag%is_rainhail = CTRUE
    conrad_cartesian%cartesian%slices(sliceno)%flags(pixposz) = flag

  end subroutine fillThreepoints


  !> 
  !! Fill product with test data
  !<
  subroutine fillUniformInc(conrad_cartesian,sliceno)
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    integer(kind=kindOfInt),intent(in)::sliceno

    type(conrad_flags)::flag
    type(conrad_flags)::blankflag

    character(LEN=16) ::subname='fillUniformInc'

    integer::i

    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Filling data on slice ",sliceno

    ! Note: Meteo-France BUFR doesn't support all dBZ values (as
    ! conrad does)
    !do i=1,conrad_cartesian%cartesian%slices(sliceno)%buffer_size
    !   conrad_cartesian%cartesian%slices(sliceno)%buffer(i) =&
    !        & int(255. * (real(i)/real(conrad_cartesian%cartesian%slices(sliceno)%buffer_size)))
    !
    !   !write(*,*) "dbg",conrad_cartesian%cartesian%slices(sliceno)%buffer(i)
    !   flag = blankflag
    !   flag%is_rain = CTRUE
    !   conrad_cartesian%cartesian%slices(sliceno)%flags(i) = &
    !        &flag
    !enddo


    ! Set to Meteo-France "standard" values (BATOR)
    conrad_cartesian%cartesian%slices(sliceno)%alpha =   1.
    conrad_cartesian%cartesian%slices(sliceno)%beta  = -10.5     
    
    ! @todo Check if these really are the values you want here:
    conrad_cartesian%cartesian%slices(sliceno)%pix_obs_min =&
         & CONRAD_OBS_N_MIN
    conrad_cartesian%cartesian%slices(sliceno)%pix_obs_max =&
         & CONRAD_OBS_N_MAX
    
    do i=1,conrad_cartesian%cartesian%slices(sliceno)%buffer_size
       conrad_cartesian%cartesian%slices(sliceno)%buffer(i) =&
            & int(80. * (real(i)/real(conrad_cartesian%cartesian%slices(sliceno)%buffer_size)))

       !write(*,*) "dbg",conrad_cartesian%cartesian%slices(sliceno)%buffer(i)
       flag = blankflag
       flag%is_rain = CTRUE
       conrad_cartesian%cartesian%slices(sliceno)%flags(i) = &
            &flag
    enddo
  end subroutine fillUniformInc


  !> 
  !! Fill product with test data
  !<
  subroutine fillSingleobs(conrad_cartesian,nxpos,nypos,sliceno,pixval)
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    integer(kind=kindOfInt),intent(in)::nxpos
    integer(kind=kindOfInt),intent(in)::nypos
    integer(kind=kindOfInt),intent(in)::sliceno
    integer(kind=kindOfInt),intent(in)::pixval

    character(LEN=16) ::subname='fillSingleobs'

    type(conrad_flags)::flag

    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Filling data on slice ",sliceno

    if(verbosity>=INFO) write(*,*) myname,subname,"Setting single obs pixel..."
    !Set active pixel:
    conrad_cartesian%cartesian%slices(sliceno)%buffer((nypos-1)*ndimx+nxpos)&
         & = pixval
    flag%is_rain = CTRUE
    conrad_cartesian%cartesian%slices(sliceno)%flags((nypos-1)*ndimx+nxpos) = flag

  end subroutine fillSingleobs

  !> 
  !! Clean slice
  !<
  subroutine cleanSlice(conrad_cartesian,sliceno)
    type(conrad_cartesian_meta),intent(inout)::conrad_cartesian
    integer(kind=kindOfInt),intent(in)::sliceno
    type(conrad_flags)::blankflag

    character(LEN=16) ::subname='cleanSlice'
    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Cleaning slice number ",sliceno

    !Clean slice:
    conrad_cartesian%cartesian%slices(sliceno)%buffer(:) = imiss
    conrad_cartesian%cartesian%slices(sliceno)%flags(:) = blankflag
  end subroutine cleanSlice

  !> 
  !! Fill product with test data
  !<
  subroutine patternssxx
    type(conrad_flags)::flag
    type(conrad_flags)::blankflag
    integer::sliceno            !< loop variable
    integer::i

    do sliceno=1,slices
       do i=1,ndimx*ndimy
          conrad_cartesian%cartesian%slices(sliceno)%buffer(i)&
               & = 100 + mod(i+(sliceno-1),255)
          write(*,*) "conrad_cartesian%cartesian%slices(sliceno)%buffer&
               &(",i,")=", &
               &conrad_cartesian%cartesian%slices(sliceno)%buffer(i) 
       enddo

       do i=1,ndimx*ndimy
          flag = blankflag
          if(mod(i,16) == 0+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 1+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 2+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 3+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 4+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 5+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 6+(sliceno-1)) flag%is_nodata  = CTRUE
          if(mod(i,16) == 7+(sliceno-1)) flag%is_drizzle     = CTRUE
          if(mod(i,16) == 8+(sliceno-1)) flag%is_rain        = CTRUE
          if(mod(i,16) == 9+(sliceno-1)) flag%is_largedrops  = CTRUE
          if(mod(i,16) ==10+(sliceno-1)) flag%is_rainhail    = CTRUE
          if(mod(i,16) ==11+(sliceno-1)) flag%is_sleet       = CTRUE
          if(mod(i,16) ==12+(sliceno-1)) flag%is_hail        = CTRUE
          if(mod(i,16) ==13+(sliceno-1)) flag%is_drysnow     = CTRUE
          if(mod(i,16) ==14+(sliceno-1)) flag%is_slush       = CTRUE
          if(mod(i,16) ==15+(sliceno-1)) flag%is_crystals    = CTRUE
          conrad_cartesian%cartesian%slices(sliceno)%flags(i) = flag
       enddo
    enddo
  end subroutine patternssxx


  !> 
  !! Check to see if active pixels will pass thinning in BATOR
  !! (cy36h1.3)
  !<
  subroutine batorCheckCartesian(conrad_cartesian,sliceno)
    type(conrad_cartesian_meta),intent(in)::conrad_cartesian
    integer(kind=kindOfInt),intent(in)::sliceno
    integer::i,j,iobs,nx,ny
    integer::ifreq = 5
    integer::ipass,ifail
    character(LEN=16) ::subname='batorCheck'

    ipass=0
    ifail=0

    nx=conrad_cartesian%cartesian%slices(sliceno)%x_size
    ny=conrad_cartesian%cartesian%slices(sliceno)%y_size  

    do j=1,ny
       do i=1,nx
          iobs=i + (j-1)*nx
          if(conrad_cartesian%cartesian%slices(sliceno)%&
               &buffer(iobs) /= imiss) then
             if ((mod(j,ifreq) /= 0).or.(mod(i,ifreq) /= 0)) then
                ifail=ifail+1
                if(verbosity>=INFO2) write(*,*) myname,subname,&
                     & "Failed: i,j,iobs",i,j,iobs
             else
                ipass=ipass+1
                if(verbosity>=INFO2) write(*,*) myname,subname,&
                     & "Passed: i,j,iobs",i,j,iobs
             endif
          endif
       enddo
    enddo
    
    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Slice ",sliceno,", non-missing pixels failed:",ifail
    if(verbosity>=INFO) write(*,*) myname,subname,&
         &"Slice ",sliceno,", non-missing pixels passed:",ipass
  end subroutine batorCheckCartesian
  !> 
  !! Routine to fill conrad settings.
  !! @param conradSettings conrad settings
  !<
  subroutine fillConradSettings(conradSettings)
    type(conrad_settings),intent(inout)::conradSettings
    conradSettings%verbosity    = verbosity
    conradSettings%outputformat = "MFBUFR"
    conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
    conradSettings%writeBUFRsettings%n_of_adv_vecs = 0
  end subroutine fillConradSettings

  !> 
  !! Print usage info
  !< 
 subroutine usage
    implicit none
    write(*,*) "Usage: &
         &patterns [-h|--help] &
         &<pattern name> <WMOID> <latsphere> <lonsphere> &
         &<basealtitude (m)> <YYYYMMDD> <HHMMSS> &
         &[<filename>]"
    write(*,*) "The output filename will be WMOID_YYYYMMDDHH.bfr if &
         &not explicitly provided."
    write(*,*) "Valid pattern names are: singleobs, singleprofile, threepoints."
  end subroutine usage

end program conrad_patterns
