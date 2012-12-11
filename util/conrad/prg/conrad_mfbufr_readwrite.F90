!! $Id$
!>
!! @file conrad_mfbufr_readwrite.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar 10 21:14:07 2011
!! 
!! @brief Example file for reading a Meteo-France BUFR file, fill in
!! the internal structures, and write out another Meteo-France BUFR
!! (possibly with reduced content, due to the fact that the
!! Meteo-France BUFR format and the internal CONRAD structure do not
!! (yet) fully overlap)
!! 
!! @verbatim
!! Changelog
!! 2011-03-10 Initial (MartinG)
!! 2011-07-02 Update according to mandatory legacy wind setting
!!            (MartinG)
!! 2011-11-04 Changed name form mfbufr-readwrite.F90 to
!!            conrad_mfbufr_readwrite.F90 (MartinG)
!! @endverbatim
!<

!>
!! program conrad_mfbufr_readwrite
!<
program conrad_mfbufr_readwrite
  ! Stuff from conrad libs: 
  use conrad_types,only:conrad_cartesian_meta
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 

  use conrad,only:&
       &conradInit,conradReport,&
       &conradOpenWrite,conradWrite,conradCloseWrite,&
       &conrad_settings
  use conrad_statuscodes        !< for status code constants etc

  !! Stuff from the reader library. Note: This case is a bit special,
  !! since the reader routines are in fact in conrad as well. In the
  !!  general case, these will be an external library
  use conrad,only:conradOpenRead,conradRead,conradCloseRead

  ! Tweaks for the BUFR library:
  use conrad_mfbufr,only:MFBUFRReInit
  use conrad_mfbufr_conv,only:getCenterIdFromCountryCode

  ! Stuff from the utility lib
  use datetime_conversion,only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_stats,only:conradStatistics

  use conrad_conv,only:conradReflVals2dBZ,conradFlags2int  ! for debug

  ! For debug:
  use conradfileio,only:array2matrixfile

  implicit none


  intrinsic::iargc
  intrinsic::getarg
  integer(kind=4)::iargc


  ! We make a choice here, to work with *Cartesian* data structures
  ! and label them with *_Z and *_Vr to indicate that we intend to
  ! fill it with *reflectivity* and *radial wind* data, respectively.
  type(conrad_cartesian_meta) ::conrad_cartesian_Z
  !type(conrad_cartesian_meta) ::conrad_cartesian_Vr
  character(len=255)          ::infile,outfile,statsfile
  integer                     ::i             !< dummy
  integer                     ::iret
  integer                     ::numarg        !< num of args
  character(len=255)          ::arg(32)       !< cmdline arg
  integer                     ::verbosity = INFO2 !< verbositylevel
  character(len=20)           ::myname='mfbufr_readwrite'
  !> Settings for the conrad lib
  type(conrad_settings)       ::conradSettings 

  ! debug stuff
  logical::debugmode=.false.    !< debug mode flag
  character(len=255)          ::s        !< dummy
  character(len=255)          ::dumpname !< filename for data dump
  integer::datetime(6)
  integer::nx,ny                !< image pixel dimensions

  ! Read input and output filenames from command line:
  write(*,*) myname, "Parsing command line args..."
  numarg = iargc()
  do i = 1, numarg
     call getarg(i, arg(i))
     write ( *, '(2X,I3,2X,A)' ) i, trim(arg(i))
  enddo

  if(numarg < 2 .or. numarg > 4) then
     write(*,*) "Usage: &
          &conrad_mfbufr_readwrite [-d (debug mode data dump)] &
          &[-D (print debug info)] <input bufr file> <output bufr file>"
     write(*,*) "       ",&
          &"If debug mode flag is given, it must precede filename arguments."
     stop 1
  endif

  if (any(arg == "-d")) then
     write(*,*) myname, "debug mode data dump"
     debugmode=.true.
  endif

  if (any(arg == "-D")) then
     write(*,*) myname, "debug info will be printed"
     verbosity=DEBUG
  endif

  infile = arg(numarg-1)
  outfile= arg(numarg)
  write(*,*) myname, "infile:",trim(infile)
  write(*,*) myname, "outfile:",trim(outfile)

  ! Fill in the settings
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "MFBUFR"
  conradSettings%outputformat = "MFBUFR"
  conradSettings%debugMode    = debugmode
  ! Initialize the conrad module, see also MFBUFRReInit below
  ! Conrad does not yet support reading BUFR files in any other
  ! format than legacy
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  ! Open, read, and close the input BUFR file:
  call conradOpenRead(infile,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradRead(conrad_cartesian_Z,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseRead(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1


  ! We now have the BUFR file read in and converted to conrad types
  ! in conrad_cartesian_Z. 
  ! Print some stuff:
  do i=1,conrad_cartesian_Z%cartesian%n_of_slices
     write(*,*) myname, "Elevation ",i,":",&
          &conrad_cartesian_Z%cartesian%slices(i)%elevation_angle
     write(*,*) myname, "alpha ",i,":",&
          &conrad_cartesian_Z%cartesian%slices(i)%alpha
     
     if(debugmode)then
        write(*,*) myname,&
            &"debugMode active: Dumping values to file..."

        write(s,'(f5.2)') conrad_cartesian_Z%cartesian%slices(i)%elevation_angle
        ! make leading zeros (f5.2 -> 5-len_trim...):
        if (conrad_cartesian_Z%cartesian%slices(i)%elevation_angle>=0)&
             &s=repeat('0',5-len_trim(adjustl(s)))//trim(adjustl(s))

        datetime=epochSecsToDatetime(conrad_cartesian_Z%product_epoch)
        nx=conrad_cartesian_Z%cartesian%slices(i)%x_size
        ny=conrad_cartesian_Z%cartesian%slices(i)%y_size

        ! Dump pixel values:
        write(dumpname,&
             &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A,"_conrad_dump.pix")')&
             &datetime(1:4),&
             &conrad_cartesian_Z%radarinfo%wmoid,&
             &trim(s)
        write(*,*) myname, "Dump file: ", trim(dumpname)
        call array2matrixfile(&
             &conrad_cartesian_Z%cartesian%slices(i)%buffer(:nx*ny),&
             &dumpname,nx)

        ! Dump flag values:
        write(dumpname,&
             &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A,"_conrad_dump.flag")')&
             &datetime(1:4),&
             &conrad_cartesian_Z%radarinfo%wmoid,&
             &trim(s)
        write(*,*) myname, "Dump file: ", trim(dumpname)
        call array2matrixfile(conradflags2int(&
             &conrad_cartesian_Z%cartesian%slices(i)%flags(:nx*ny)),&
             &dumpname,nx)
        datetime=epochSecsToDatetime(conrad_cartesian_Z%product_epoch)

        ! Dump dbz values:
        write(dumpname,&
             &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A,"_conrad_dump.dbz")')&
             &datetime(1:4),&
             &conrad_cartesian_Z%radarinfo%wmoid,&
             &trim(s)
        write(*,*) myname, "Dump file: ", trim(dumpname)
        call array2matrixfile(conradReflVals2dBZ(&
             &conrad_cartesian_Z%cartesian%slices(i)%buffer(:nx*ny),&
             &conrad_cartesian_Z%cartesian%slices(i)%flags(:nx*ny),&
             &conrad_cartesian_Z%cartesian%slices(i)%alpha,&
             &conrad_cartesian_Z%cartesian%slices(i)%beta),&
             &dumpname,nx)

     endif!debugmode
  enddo
  
  ! Quirk for originating center:
  ! Fetch originating center value, based on area name and re-
  ! initialized MFBUFR write module (note: all values of
  ! writeBUFRsettings are re-initialized here):
  ! Two first chars of areaname should be country code
  conradSettings%writeBUFRsettings%originatingCenter = &
       & getCenterIdFromCountryCode(&
       &    conrad_cartesian_Z%radarinfo%areaname(1:2),iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif
  !conradSettings%writeBUFRsettings%n_of_adv_vecs = 0
  ! Conrad does not yet support reading BUFR files in any other
  ! format than legacy
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  conradSettings%debugMode = debugmode
  conradSettings%writeBUFRsettings%originatingSubCenter = 0
  call MFBUFRReInit(conradSettings%writeBUFRsettings,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  
  ! Write some statistics to file
  statsfile=trim(outfile) // ".stats"
  call conradStatistics(conrad_cartesian_Z, statsfile,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1
  
  ! Open, write, and close the output BUFR file:
  call conradOpenWrite(outfile,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradWrite(conrad_cartesian_Z,iret)
  write(*,*) myname, iret
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1
  
end program conrad_mfbufr_readwrite
