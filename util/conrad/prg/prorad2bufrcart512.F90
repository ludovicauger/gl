!! $Id$
!>
!! @file prorad2bufrcart512.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Mar 30 13:30:38 2011
!! 
!! @brief Program to convert PRORAD XML files (met.no) to 
!! Meteo-France BUFR Cartesian 512x512 files
!! 
!! @verbatim
!! Changelog
!! 2011-03-30 Initial (MartinG)
!! 2012-03-09 Renamed this file from prorad2bufr to
!!            prorad2bufrcart512 (MartinG)
!! @endverbatim
!<

!>
!! program prorad2bufrcart512
!<

program prorad2bufrcart512
#ifdef PRORAD

  ! Stuff from conrad libs: 
  use conrad_kinds
  use conrad_types,only:conrad_cartesian_meta
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 
  use conrad,only:&
       &conradInit,conradReport,&
       &conradOpenWrite,conradWrite,conradCloseWrite,&
       &conrad_settings,conradReset
  use conrad_print,only:printConradProduct
  use conrad_statuscodes        ! for status code constants etc

  ! Stuff from the PRORAD XML reader library. 
  use prorad_api!prorad_xml_read,prorad_types_mod
  use prorad_processing_api,only:prorad_polarslice_to_ppi,prorad_sort_polar

  ! The prorad->conrad converter library:
  use conrad_proradxml_conv,only:prorad2conrad,cpcverbosity,proradFlags2int
  use conrad_proradxml_workarounds,only:ensureWMOID,ensureEssentials,&
       &cpwverbosity

  ! Tweaks for the BUFR library:
  use conrad_mfbufr,only:MFBUFRReInit
  use conrad_mfbufr_conv,only:getCenterIdFromCountryCode

  ! Utility modules
  use datetime_conversion,only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_stats,only:conradStatistics

  use conrad_conv,only:conradVrVals2velocity,conradReflVals2dBZ,&
       & conradFlags2int,&
       & replaceKeywords,getStartEndIdx,&
       & getReplacementKeys
  use conradfileio,only:array2matrixfile

  implicit none

  !intrinsic::iargc
  intrinsic::getarg
  integer(kind=4)::iargc

  ! We make a choice here, to work with *Cartesian* data structures
  type(conrad_cartesian_meta) ::conrad_cartesian !< conrad product

  character(len=255)          ::infile   !< input filename
  character(len=255)          ::outfile  !< output filename
  character(len=255)          ::dumpname !< filename for data dump
  character(len=255)          ::filename !< filename

  integer                     ::i,ii              !< dummy
  integer                     ::iret              !< return value
  logical                     ::lstat             !< logical return status
  integer                     ::numarg            !< num of args
  character(len=255)          ::arg(32)           !< cmdline arg
  integer                     ::verbosity =  INFO !< verbositylevel 
  character(len=20)           ::myname='prorad2bufrcart512' !< program name
  type(conrad_settings)       ::conradSettings !< Settings for the
  !!conrad lib

  type(prorad_radarprod_meta_st)::prorad_polar_vol !< "raw" input
  type(prorad_radarprod_meta_st),allocatable::prorad(:) !< converted input

  integer::range                !< intermediate range calculation for interpolation
  real(kind=kindOfReal)::dx,dy  !< interpolated resolution
  integer::ielev                !< elevation iterator
  logical::debugmode            !< debug mode flag

  !integer::iunit ! for debug output

  debugmode=.false.

  !!Transfer verbositylevel to proradxml2conrad library (note: the
  !!conrad library and friends use the verbosity found in
  !!conradSettings)
  cpcverbosity=verbosity
  cpwverbosity=verbosity

  write(*,*) myname, "$Rev: 11219 $"
  ! Read input and output filenames from command line:
  !write(*,*) myname, "Parsing command line args..."
  numarg = iargc()
  do i = 1, numarg
     call getarg(i, arg(i))
     !write ( *, '(2x,i3,2x,a20)' ) i, arg(i)
  enddo

  if(numarg < 2) then
     call usage
  endif

  if (any(arg == "-h") .or. any(arg == "--help")) call usage

  if (any(arg == "-d")) then
     write(*,*) myname, "debug mode"
     debugmode=.true.
  endif

  !if(numarg /= 2) then
  if(numarg > 3) then
     write(*,*) myname, "Syntax error."
     call usage
  endif

  !write(*,*) myname, "numarg:", numarg
  !infile = "2009110912_07083.bfr"  
  !infiles(1:numarg-1) = arg(1:numarg-1)
  infile = arg(numarg-1)
  outfile = arg(numarg)! last argument
  !write(*,*) myname, "infiles:",infiles(:numarg-1)
  write(*,*) myname, "infile:",trim(infile)
  write(*,*) myname, "outfile:",trim(outfile)

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "NONE" ! input treated manually here
  conradSettings%outputformat = "MFBUFR"
  conradSettings%debugMode = debugmode
  ! Note: Initialize conradSettings%writeBUFRsettings directly to
  ! conrad_mfbufr module later, when originating center is known, see
  ! MFBUFRReINit below
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  filename=trim(infile)
  ! Open, read, and close the input prorad xml file:
  if(verbosity>=INFO) write(*,*) myname,"Opening ",trim(filename)
  ! The prorad lib segfaults if the file doesn't exist (MartinG 2011),
  !  therefore explicitly check here 
  inquire(FILE=filename, EXIST=lstat) 
  if(.not.lstat) then
     write(*,*) myname,"File doesn't exist: ",trim(filename)
     stop 1
  endif
  call prorad_xml_read(filename,prorad_polar_vol,iret)
  if(verbosity>=INFO) write(*,*) myname,&
       & "prorad_xml_read, status = ", iret
  if (iret /= 0) stop 1

  ! Determine product type:
  
  ! We now have the prorad product as polar volume
  ! Sort slices
  if(verbosity>=INFO) write(*,*) myname, "Sorting..."
  call prorad_sort_polar(prorad_polar_vol%polar_st)

  if (allocated(prorad_polar_vol%polar_st%slices)) then
     write(*,*) myname,'The file ',trim(filename),&
          &' contains polar product'
  else
     write(*,*) myname,'The file ',trim(filename),&
          &' does not contain polar volume product'
     stop 56
  endif

  if(verbosity>=INFO) then
     write(*,*) myname, "prorad_polar_vol%product_epoch ",prorad_polar_vol%product_epoch
     write(*,*) myname, "prorad_polar_vol%product_type ",trim(prorad_polar_vol%product_type)
     write(*,*) myname, "prorad_polar_vol%polar_st%slices(1)%datatype ",trim(prorad_polar_vol%polar_st%slices(1)%datatype)
     write(*,*) myname, "prorad_polar_vol%polar_st%n_of_slices ",prorad_polar_vol%polar_st%n_of_slices
  endif

  ! Next, convert to Cartesian slices
  if(.not.allocated(prorad)) then
     allocate(prorad(prorad_polar_vol%polar_st%n_of_slices),stat=iret)
     if(iret /= 0) then
        if(verbosity>=CRITICAL)write(*,*) myname,&
             & "Allocation error (proradconrad%cartesian%slices): "&
             &,prorad_polar_vol%polar_st%n_of_slices,iret
        stop 1
     endif
  else
     if(verbosity>=INFO2) write(*,*) myname,&
          &"Allocated slices array: ",&
          & prorad_polar_vol%polar_st%n_of_slices
  endif


  ! Determine dx,dy based on first elev only: Successive elevs
  ! will be interpolated if neccessary.
  if(verbosity>=INFO2) then
     write(*,*) myname, "Fetching dx, dy..."
     write(*,*) myname, "prorad_polar_vol%polar_st%slices(1)%n_of_bins&
          & ",prorad_polar_vol%polar_st%slices(1)%n_of_bins
     write(*,*) myname, "prorad_polar_vol%polar_st%slices(1)%rangestep&
          & ",prorad_polar_vol%polar_st%slices(1)%rangestep
  endif
  range=int(prorad_polar_vol%polar_st%slices(1)%n_of_bins&
       &*prorad_polar_vol%polar_st%slices(1)%rangestep,&
       &kind=kindOfInt)
  if(verbosity>=INFO) write(*,*) myname, "range: ",range
  dx = 2.0 * real(range/512.,kind=kindOfReal)
  dy = dx
  if(verbosity>=INFO) write(*,*) myname, " dx, dy: ",dx,dy

  do ielev=1,prorad_polar_vol%polar_st%n_of_slices
     write(*,*) myname, "Processing elevation ",ielev
     write(*,*) myname,&
          & "prorad_polar_vol%polar_st%slices(ielev)%rangestep:",&
          &prorad_polar_vol%polar_st%slices(ielev)%rangestep

     call proradPolarSlice2CartesianSlice(prorad,ielev,dx,dy,iret)

     write(*,*) myname, "prorad(ielev)%cartesian_st%x_pix_size:",&
          &prorad(ielev)%cartesian_st%x_pix_size

     ! First make sure we set WMOID for Norwegian radars, even if
     ! missing:
     ! @TODO: avoid this hack:
     call ensureWMOID(prorad(ielev))

     if(verbosity>=INFO2) then
        write(*,*) myname, "sitename: ",&
             & trim(prorad(ielev)%radarinfo_st%sitename)
        write(*,*) myname, " area: ",&
             & trim(prorad(ielev)%area)
        write(*,*) myname, " product_type: ",&
             & trim(prorad(ielev)%product_type)
        write(*,*) myname, " datatype: ",&
             & trim(prorad(ielev)%cartesian_st%datatype)
        write(*,*) myname, " wmoid: ",&
             & prorad(ielev)%radarinfo_st%wmoid
     endif

     if (prorad(ielev)%radarinfo_st%wmoid <= 0.) then
        write(*,*) myname, "Failed to fetch WMOID. Aborting."
        stop 3
     endif
  enddo

  ! Convert prorad Cartesian ppi slices to conrad product:
  write(*,*) myname, "Converting prorad->conrad..."
  call prorad2conrad(prorad,conrad_cartesian,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call ensureEssentials(conrad_cartesian,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  ! File is now read and converted to conrad types
  ! in conrad_cartesian

  ! Print some stuff:
  call printConradProduct(conrad_cartesian)

  !!call printConradProduct(conrad_cartesian%cartesian%slices(1))
  if(verbosity>=DEBUG) then
     do i=1,conrad_cartesian%cartesian%n_of_slices
        if(verbosity>=LOOP1) then
           write(*,*) myname, "i:",i
           write(*,*) myname, "elevation_angle,alpha,beta of slice ",i,":",&
                &conrad_cartesian%cartesian%slices(i)%elevation_angle,&
                &conrad_cartesian%cartesian%slices(i)%alpha,&
                &conrad_cartesian%cartesian%slices(i)%beta
           call printConradProduct(conrad_cartesian%cartesian%slices(i))
        endif
        if(verbosity>=LOOP2)then
           !> Print flag if seaclutter is true
           do ii=1,conrad_cartesian%cartesian%slices(i)%flags_size
              if(conrad_cartesian%cartesian%slices(i)%flags(ii)%&
                   &is_seaclutter == CTRUE) then
                 write(*,*) myname,"Slice",i,"position",ii
                 call printConradProduct(&
                      &conrad_cartesian%cartesian%slices(i)%flags(ii))
              endif
           enddo
           !! !> Print flag if seaclutter is true
           !! do ii=1,conrad_cartesian%cartesian%slices(i)%buffer_size
           !! 
           !! enddo
        endif
     enddo
  endif

  ! debug: dump prorad to file:
  if(debugmode)then
     do ielev=1,prorad_polar_vol%polar_st%n_of_slices
        dumpname=outfile
        ! convert replacement keywords:
        call replaceKeywords(dumpname, conrad_cartesian)
        ! *_{mfbufr[_in,_out],conrad,prorad}_dump.{pix,dbz,v}
        select case(prorad(ielev)%cartesian_st%datatype)
        case('v')
           call setDumpName(dumpname,real(prorad(ielev)%cartesian_st%&
                &ppi_elevation,kind=4),"_prorad_dump.vpix")
        case('dbz')
           call setDumpName(dumpname,real(prorad(ielev)%cartesian_st%&
                &ppi_elevation,kind=4),"_prorad_dump.zpix")
        case default
           write(*,*) myname,&
                & "Unknown datatype: &
                &prorad(ielev)%cartesian_st%datatype: ",&
                &trim(prorad(ielev)%cartesian_st%datatype)
           stop 1
        endselect
        write(*,*) myname,"Dump file: ", trim(dumpname)
        ! Get metadata from conrad product for filname of prorad product
        call array2matrixfile(real(prorad(ielev)%cartesian_st%buffer,&
             &kind=kindOfReal),dumpname,prorad(ielev)%cartesian_st%x_size)

        dumpname=outfile
        call setDumpName(dumpname,real(prorad(ielev)%cartesian_st%&
             &ppi_elevation,kind=4),"_prorad_dump.flag")
        write(*,*) myname,"Dump file: ", trim(dumpname)
        call array2matrixfile(proradflags2int(prorad(ielev)%cartesian_st%&
             &flags),dumpname,prorad(ielev)%cartesian_st%x_size)
     enddo
  endif

  ! debug: dump conrad to file:
  if(debugmode)then
     do ielev=1,conrad_cartesian%cartesian%n_of_slices
        write(*,*) myname,&
             &"dbgdbg conrad_cartesian%cartesian%slices(ielev)%x_size",&
             &conrad_cartesian%cartesian%slices(ielev)%x_size

        dumpname=outfile
        call replaceKeywords(dumpname, conrad_cartesian)
        call setDumpName(dumpname,&
             &real(conrad_cartesian%cartesian%slices(ielev)%&
             &elevation_angle,kind=4),"_conrad_dump.flag")
        write(*,*) myname,"Dump file: ", trim(dumpname)
        call array2matrixfile(conradflags2int(conrad_cartesian&
             &%cartesian%slices(ielev)%flags),&
             &dumpname,conrad_cartesian%cartesian%slices(ielev)%x_size)


        select case(conrad_cartesian%cartesian%slices(ielev)%datatype)
        case('dbz') 
           dumpname=outfile
           call replaceKeywords(dumpname, conrad_cartesian)
           call setDumpName(dumpname,&
                &real(conrad_cartesian%cartesian%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.zpix")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(&
                &real(conrad_cartesian%cartesian%slices(ielev)%buffer,kind=kindOfReal),&
                &dumpname,conrad_cartesian%cartesian%slices(ielev)%x_size)

           dumpname=outfile
           call replaceKeywords(dumpname, conrad_cartesian)
           call setDumpName(dumpname,real(prorad(ielev)%cartesian_st%&
                &ppi_elevation,kind=4),"_conrad_dump.dbz")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(conradReflVals2dBZ(&
                &conrad_cartesian%cartesian%slices(ielev)%buffer,&
                &conrad_cartesian%cartesian%slices(ielev)%flags,&
                &conrad_cartesian%cartesian%slices(ielev)%alpha,&
                &conrad_cartesian%cartesian%slices(ielev)%beta),&
                &dumpname,prorad(ielev)%cartesian_st%x_size)
        case('vr')
           dumpname=outfile
           call replaceKeywords(dumpname, conrad_cartesian)
           call setDumpName(dumpname,&
                &real(conrad_cartesian%cartesian%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.vpix")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(&
                &real(conrad_cartesian%cartesian%slices(ielev)%buffer,kind=kindOfReal),&
                &dumpname,conrad_cartesian%cartesian%slices(ielev)%x_size)

           dumpname=outfile
           call replaceKeywords(dumpname, conrad_cartesian)
           call setDumpName(dumpname,real(prorad(ielev)%cartesian_st%&
                &ppi_elevation,kind=4),"_conrad_dump.vr")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(conradVrVals2velocity(&
                &conrad_cartesian%cartesian%slices(ielev)%buffer,&
                &conrad_cartesian%cartesian%slices(ielev)%flags,&
                &conrad_cartesian%cartesian%slices(ielev)%alpha,&
                &conrad_cartesian%cartesian%slices(ielev)%beta),&
                &dumpname,prorad(ielev)%cartesian_st%x_size)
        endselect
     enddo
  endif

  ! Fetch originating center value, based on area name and re-
  ! initialized MFBUFR write module (note: all values of
  ! writeBUFRsettings are re-initialized here):
  conradSettings%writeBUFRsettings%originatingCenter = &
       & getCenterIdFromCountryCode(conrad_cartesian%radarinfo%areaname,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif
  conradSettings%writeBUFRsettings%n_of_adv_vecs = 0
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE
  conradSettings%debugMode = debugmode
  conradSettings%writeBUFRsettings%originatingSubCenter = 0
  call MFBUFRReInit(conradSettings%writeBUFRsettings,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  ! Check if output filename contains replacement strings:
  call replaceKeywords(outfile, conrad_cartesian)

  if(verbosity>=INFO) write(*,*) myname,&
       &"Outputfile: ",trim(outfile)
  
  ! Open, write, and close the output BUFR file:
  call conradOpenWrite(outfile,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  call conradWrite(conrad_cartesian,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     call deAlloc(iret)
     call conradCloseWrite(iret)! cleanup before exit
     stop 1
  endif

  call conradCloseWrite(iret)
  if (iret /= STATUSOK)then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  ! All done, report the output file so it can be grabbed by the
  ! wrapper script in order to further deal with the output:
  write(*,*) trim(outfile)

  ! Write statistics to file
  call writeStatsToFile(iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))

  call deAlloc(iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))

!!$  call conradReset
!!$  write(*,*) myname, trim(getStatusMsg(iret))
!!$  if (iret /= STATUSOK) stop 1

contains
  
  !> 
  !! Deallocate stuff
  !<
  subroutine deAlloc(iret)
    integer,optional,intent(out)::iret
    if(allocated(conrad_cartesian%cartesian%slices))deallocate(conrad_cartesian%cartesian%slices)
    if(allocated(prorad_polar_vol%polar_st%slices)) deallocate(prorad_polar_vol%polar_st%slices)
    if(allocated(prorad))deallocate(prorad)
    if(present(iret))iret=0
    return
  end subroutine deAlloc

  subroutine writeStatsToFile(status)
    integer,intent(out)::status    
    character(len=255)::temp
    integer::i1,i2
    character(len=20)::subname="writeStatsToFile"
    integer::iunit = 13
    ! Set log output name 
    temp=outfile
    
    call getStartEndIdx(temp, ".bfr",i1,i2)
    if(i1 /= 0) then
       temp=temp(:i1-1) // ".stats" // temp(i2+1:)
    else
       temp=trim(temp) // ".stats" ! In case ".bfr" is not in the name
    endif
    write(*,*) myname,subname,"Writing stats to ",trim(temp)

    open(iunit, FILE = temp, STATUS = 'REPLACE')
    call conradStatistics(conrad_cartesian,unit=iunit,status=iret)
    write(*,*) myname, trim(getStatusMsg(iret))
    status = iret
    return
  end subroutine writeStatsToFile

  !> 
  !! Quick'n'dirty string replacement of filename
  !! @param filename 
  !! @param elev
  !! 
  !<
  subroutine setDumpName(filename, angle, ext)
    character(len=255),intent(inout) ::filename
    real(kind=4), intent(in)::angle
    character(len=*),intent(in) ::ext

    character(len=20)::subname="setDumpName"
    character(len=255)::    temp,s
    integer::i1,i2

    !write(*,*) myname,subname,"filename: '",trim(filename),"'"
    temp=filename
    
    s="_%EE"//ext
    call getStartEndIdx(temp, ".",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) !// temp(i2+1:)

    write(s,'(f5.2)') angle
    ! make leading zeros (f5.2 -> 5-len_trim...):
    if (angle>=0) s = repeat('0', 5-len_trim(adjustl(s)))//trim(adjustl(s))
    call getStartEndIdx(temp, "%EE",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    if(verbosity>=DEBUG) write(*,*) myname,subname,"'",trim(temp),"'"
    filename= temp
    return
  end subroutine setDumpName
  
  !> 
  !! Print usage info and exit
  !<
  subroutine usage
    implicit none
    write(*,*) "Usage: &
         &prorad2bufrcart512 [-h|--help] [-d] &
         &<input prorad xml file> &
         &<output bufr file>"
    write(*,*) "       &
         &options arguments must precede file arguments"
    write(*,*) "       &
         &These strings will be substitued in the outname: ",&
         & getReplacementKeys()
    write(*,*) "Examples:"
    write(*,*) "       &
         &prorad2bufrcart512 file.zxml %Y%m%d%H_%WMOID.bfr"
    stop 1
  end subroutine 

  
  !> 
  !! Converts a slice of prorad polar data to an array of Cartesian
  !! PPIs
  !! @param prorad prorad product
  !! @param ielev elevation index
  !! @param dx requested pixel size in x direction
  !! @param dy requested pixel size in y direction
  !! @param status return code (0=ok)
  !! 
  !<
  subroutine proradPolarSlice2CartesianSlice(prorad,ielev,dx,dy,status)
    type(prorad_radarprod_meta_st),intent(inout)::prorad(:)    
    integer,intent(in)::ielev               !< elevation index
    real(kind=kindOfReal),intent(in)::dx,dy !< interpolated resolution

    integer,intent(out)::status             !< return value
    integer::iret

    character(len=32)::subname ="proradPolarSlice2CartesianSlice"

    write(*,*) myname, "Calling prorad_polarslice_to_ppi: ",&
         &"sliceno,ni,nj,dx,dy",&
         &ielev,512,512,dx,dy
    call prorad_polarslice_to_ppi(prorad(ielev)%cartesian_st,&
         !&sliceno,ni,nj,dx,dy,iret)
         &ielev,512,512,dx,dy,iret)
    if(iret /= 0) then
       write(*,*) myname, subname, &
            &"Error from prorad_polarslice_to_ppi: ",iret
       stop 1
    endif
    status=iret
    
    prorad(ielev)%file_type    = prorad_polar_vol%file_type     
    prorad(ielev)%file_epoch   = prorad_polar_vol%file_epoch    
    prorad(ielev)%area         = prorad_polar_vol%area          
    prorad(ielev)%product_epoch= prorad_polar_vol%product_epoch 
    prorad(ielev)%product_type = "ppi" ! Set explicitly
    prorad(ielev)%ss_or_mos    = prorad_polar_vol%ss_or_mos     
    prorad(ielev)%radarinfo_st = prorad_polar_vol%radarinfo_st

    return
  end subroutine proradPolarSlice2CartesianSlice

#endif
end program prorad2bufrcart512
