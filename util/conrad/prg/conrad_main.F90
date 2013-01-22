!>
!! @file conrad_main.F90
!! @author Martin Ridal <martin.ridal@smhi.se>
!! @date October 2011
!! 
!! @brief Conrad main program to deal with local files from all
!! countries
!! 
!! @verbatim
!! Changelog
!! 2011-10-xx Initial
!! 2012-04-02 Added (preliminary) support for Norway, and set proper
!!            indentation (MartinG)
!! @endverbatim
!! 
!<

!>
!! program conrad_main
!! 
!<

program conrad_main

  use conrad_types
  use conrad,only: conradInit,conradReport,conrad_settings,&
       & conradOpenWrite,conradWrite,conradCloseWrite,&
       & conradOpenRead,conradRead,conradCloseRead
  use conrad_statuscodes
  use conrad_kinds
  !use read_smhiradar,only:read_smhi
  !use params_mod, only:maxelevs

#ifdef CONRAD_RC
  use datetime_conversion, only:epochSecsToDatetime!,datetimeToEpochSecs
  !> The rc->conrad converter library:
  use RC_2conrad,only: rc2conrad , p2cverbosity, read_rc
#endif



  implicit none

  character(LEN=11)            :: myname='Conrad_main'
  integer, parameter           :: maxelevs = 12
  integer                      :: noelevs, iret
  character(len=260)           :: innamelist                  ! path/name of input file
  character(len=200)           :: wrkdir                      ! path to the users tmp directory
  character(len=24)            :: country                     ! country identifier read from namelist
  logical                      :: polarcoord
  logical                      :: radialwind
  logical                      :: reflectivity
  logical                      :: legacy_wind

  ! IRE definitions
#ifdef METIE
  logical                      :: loutfile
  integer                      :: verbosity = 1
  character(len=255)           :: inputfilename
#endif

  type(conrad_settings)        :: conradSettings              ! Settings for the conrad lib

#ifdef CONRAD_RC

type(conrad_cartesian_meta) ::conrad_cartesian_Z
  character(len=255)          ::filename ,outfile
!  character(len=255)          ::s             !< dummy
!  integer                     ::numarg            !< num of args
  character(len=80)           ::arg(32)           !< cmdline arg
  character(len=255)          ::s             !< dummy
!  integer                     ::iret
  integer ::data_type
#endif

  type(conrad_polar_meta)      :: polardata

  character(len=64)            :: outputformat
  character(len=255)           :: bufrfilename


  namelist  /userinput/                &
       noelevs,                  &
       polarcoord,               &
       radialwind,               &
       reflectivity,             &
       wrkdir,                   &
       legacy_wind,              &
       country,                  &
       outputformat,             &
       bufrfilename


  ! Read the input namelist
  !write(innamelist,1109) trim(tmpdir)
  !  1109 format(a,'inputnam.dat')
  noelevs=0
  wrkdir='/tmp'
  country='NONE'
  outputformat = 'MFBUFR'
  bufrfilename= 'out.bfr'
  innamelist = 'inputnam.dat'
  open(unit=90,file=trim(innamelist))
  read(90,userinput)
  write(6,userinput)
  close(unit=90)

#ifndef USE_ODIM
  if (trim(outputformat) .EQ. "OPERABUFR") then
     write(*,*)myname, ': Please recompile with ODIM output code'
     write(*,*)myname, ': Add -DUSE_ODIM to CENTREFLAGS in your config file'
     write(*,*)myname, ': NOT YET WORKING WITH xlf/xlc ON ecgate'
     stop 1
  endif
#endif

  if (legacy_wind) then
     conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  else
     conradSettings%writeBUFRsettings%legacy_wind_encoding = CFALSE
  endif

#ifdef CONRAD_RC
! This is not really necesary, but just in case ...
   conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
#endif

  ! First fill default settings
  conradSettings%verbosity    = INFO
  conradSettings%outputformat = trim(outputformat)
 

  select case (country)
  case('NONE')
     write(*,*) myname,'Variable "country" not set in namelist. Aborting.'
     stop 1
  case('SE')
#ifdef USE_HDF5
     ! Allocate field sizes
     if (polarcoord) then
        if (reflectivity .and. .not.radialwind) then
           allocate(polardata%polar%slices(noelevs))
           call read_smhi(noelevs,wrkdir,polardata,"dbzh",bufrfilename)
        elseif (radialwind .and. .not.reflectivity) then   
           allocate(polardata%polar%slices(noelevs))
           call read_smhi(noelevs,wrkdir,polardata,"vrad",bufrfilename)
        elseif (reflectivity .and. radialwind) then
           write(*,*) myname,' The combined product for wind and reflectivity is not available anymore.'
           write(*,*) myname,' Choose one at the time.'
           stop 1
        else 
           write(*,*) myname,' No variable specified (wind or reflectivity). Nothing to do.'
           stop 1
        endif
     else 
        write(*,*) myname,' Allocate the cartesian structs here'
        stop 1
     endif
#else
     write(*,*)myname, ': Please recompile with HDF5 libraries'
     write(*,*)myname, ': Add -DUSE_HDF5 to CENTREFLAGS in your config file'
     stop 1
#endif


  case ('IRE')
#ifdef METIE
     inputfilename='radar.bufr'
     loutfile=.false.
     call decodemetieopera(inputfilename,loutfile,bufrfilename,verbosity,polardata)
#else
     write(*,*)myname, ': Please recompile with METIE libraries'
     write(*,*)myname, ': Add -DMETIE to CENTREFLAGS in your config file'
     stop 1
#endif

case('NL')
#ifdef USE_HDF5
   ! Allocate field sizes
   if (polarcoord) then
      if (reflectivity .and. .not.radialwind) then
         allocate(polardata%polar%slices(noelevs))
         call read_knmi(noelevs,wrkdir,polardata,"dbzh")
      elseif (radialwind .and. .not.reflectivity) then   
         allocate(polardata%polar%slices(noelevs))
         call read_knmi(noelevs,wrkdir,polardata,"vrad")
      elseif (reflectivity .and. radialwind) then
         write(*,*) myname,' The combined product for wind and reflectivity is not available anymore.'
         write(*,*) myname,' Choose one at the time.'
         stop
      else 
         write(*,*) myname,' No variable specified (wind or reflectivity). Nothing to do.'
         stop
      endif
   else 
      write(*,*) myname,' Allocate the cartesian structs here'
      stop
   endif
   
#else
   write(*,*)myname, ': Please recompile with HDF5 libraries'
   write(*,*)myname, ': Add -DUSE_HDF5 to CENTREFLAGS in your config file'
   stop 1
#endif

  case('FIN')
#ifdef USE_HDF5
     ! Allocate field sizes
     if (reflectivity .and. .not.radialwind) then
        allocate(polardata%polar%slices(noelevs))
        call read_fmiopera(noelevs,wrkdir,polardata,"dbz")
     elseif (radialwind .and. .not.reflectivity) then   
        allocate(polardata%polar%slices(noelevs))
        call read_fmiopera(noelevs,wrkdir,polardata,"vra")
     elseif (reflectivity .and. radialwind) then
        write(*,*) myname,' The combined product for wind and reflectivity is not available anymore.'
        write(*,*) myname,' Choose one at the time.'
        stop 1
     else 
        write(*,*) myname,' No variable specified (wind or reflectivity). Nothing to do.'
        stop 1
     endif
#else
     write(*,*)myname, ': Please recompile with HDF5 libraries'
     write(*,*)myname, ': Add -DUSE_HDF5 to CENTREFLAGS in your config file'
     stop 1
#endif

  case('NO')
#ifdef PRORAD
     conradSettings%inputformat  = "PRORADXML"
     ! Initialize the conrad module (after country specific settings are done)
     call conradInit(conradSettings)

     if (reflectivity .and. .not.radialwind) then
        write(*,*) myname,' ',trim(country),' Reflectivity chosen'
     elseif (radialwind .and. .not.reflectivity) then
        write(*,*) myname,' ',trim(country),' Radial wind chosen'
     elseif (radialwind .and. reflectivity) then
        write(*,*) myname,' ',trim(country),' Combined radial wind and&
             & reflectivity not supported.'
        write(*,*) myname,' ',trim(country),"(Moving on nevertheless)"
        !stop 1
     endif
     write(*,*) myname,' ',trim(country)," But hey, we'll just read&
          & and convert whatever files are given,&
          & regardless of the contents"
     call conradOpenRead('UNKNOWN',iret)
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
     
     call conradRead(polardata,iret)
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
     
     call conradCloseRead(iret)
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
#else
     write(*,*)myname, ' To read Norwegian radar data, please recompile&
          & with PRORAD libraries.'
     write(*,*)myname, ' Add -DPRORAD to CENTREFLAGS in your config file.'
     stop 1
#endif

#ifdef CONRAD_RC
case('CONRAD_RC')
   if (reflectivity .and. .not.radialwind) then
     data_type = 1

   elseif (radialwind .and. .not.reflectivity) then
     data_type = 2

   elseif (reflectivity .and. radialwind) then
         write(*,*) myname,' The combined product for wind and reflectivity is not available anymore.'
         write(*,*) myname,' Choose one at the time.'
         stop
   endif

   write(*,*) myname, "Converting rc->conrad..."

write(*,*) "data_type: ", data_type


   call rc2conrad( conrad_cartesian_Z, data_type, iret)
   if (iret.gt.0) then
     stop
   endif

   ! Make a filename.
   write(s, '(I4,I2.2,I2.2,I2.2,I2.2,I2.2,A1,I5)' )& 
        & epochSecsToDatetime(conrad_cartesian_Z%product_epoch),&
        &"_",conrad_cartesian_Z%radarinfo%wmoid
   if (data_type.eq.1) then
   s= trim(s)//'_DBZ'
   else if (data_type.eq.2) then
   s= trim(s)//'_VEL'
   endif
   filename= trim(s) //'.bfr' ! hotpixel_YYYYMMDDHHMM.bfr

   bufrfilename = filename

   write(*,*) myname,"filename:",trim(filename)
#endif


  endselect

  ! Initialize the conrad module (after country specific settings are done)
  call conradInit(conradSettings)

  ! Open, write, and close the output BUFR file:
  call conradOpenWrite(bufrfilename,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  select case (country)
  case('SE')
     call conradWrite(polardata,iret)
     write(*,*) myname, iret
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
  case ('IRE')
     call conradWrite(polardata,iret)
     write(*,*) myname, iret
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
  case ('NL')
    call conradWrite(polardata,iret)
    write(*,*) myname, iret
    write(*,*) myname, trim(getStatusMsg(iret))
    if (iret /= STATUSOK) stop 1
  case ('FIN')
     call conradWrite(polardata,iret)
     write(*,*) myname, iret
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
#ifdef CONRAD_RC

case('CONRAD_RC')
  call conradWrite(conrad_cartesian_Z,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop

#endif

  case ('NO') ! Why do we repeat these lines in a select statement?
     call conradWrite(polardata,iret)
     write(*,*) myname, trim(getStatusMsg(iret))
     if (iret /= STATUSOK) stop 1
  endselect

  call conradCloseWrite(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1


end program conrad_main



