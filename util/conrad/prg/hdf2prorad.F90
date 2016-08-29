!! $Id$
!! Copyright (C) 2010-2012, met.no.
!! 
!! This file is part of CONRAD.
!!
!! CONRAD is free software: you can redistribute it and/or modify
!! it under the terms of the GNU General Public License as published by
!! the Free Software Foundation, either version 2 of the License, or
!! (at your option) any later version.
!!
!! CONRAD is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU General Public License for more details.
!!
!! You should have received a copy of the GNU General Public License
!! along with CONRAD.  If not, see <http://www.gnu.org/licenses/>.

!>
!! @file hdf2prorad.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue Mar  6 15:12:21 2012
!! 
!! @brief Test program for converting HDF5 data to PRORAD XML
!! 
!! @verbatim
!! Changelog
!! 2012-03-06 Initial (MartinG)
!! 2012-03-08 Renamed this file from smhihdf2prorad to hdf2prorad
!!            (MartinG)
!! @endverbatim
!! 
!<

!>
!! program hdf2prorad
!! 
!<
program hdf2prorad
#ifdef USE_HDF5
#ifdef PRORAD
  ! Stuff from conrad libs: 
  use conrad_kinds
  use conrad_types,only:conrad_polar_meta!conrad_cartesian_meta
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 
  use conrad,only:conrad_settings,conradReset,&
       &conradInit,conradReport,&
       &conradOpenWrite,conradWrite,conradCloseWrite,&
       &conradOpenRead,conradRead,conradCloseRead
  use conrad_print,only:printConradProduct
  use conrad_statuscodes        ! for status code constants etc

  ! Stuff from the PRORAD XML reader library. 
  use prorad_api!prorad_xml_read,prorad_types_mod
  use prorad_processing_api,only:prorad_polarslice_to_ppi,prorad_sort_polar

  ! The prorad<->conrad converter library:
  use conrad_proradxml_conv,only:prorad2conrad,cpcverbosity
  use conrad_proradxml_workarounds,only:ensureWMOID,ensureEssentials,&
       &ensureAreaName,cpwverbosity
  use conrad_proradxml,only:cpverbosity,cpworkarounds

  ! Utility modules
  use datetime_conversion,only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_stats,only:conradStatistics

  use conrad_conv,only:conradReflVals2dBZ,&
       & conradVrVals2velocity,conradFlags2int,&
       & replaceKeywords,getStartEndIdx,&
       & getReplacementKeys
  use conradfileio,only:array2matrixfile

  !use read_smhiradar,only:read_smhi

  implicit none

  !intrinsic::iargc
  intrinsic::getarg
  integer(kind=4)::iargc

  ! Polar data structures
  type(conrad_polar_meta) ::conrad_polar !< conrad product

  character(len=255)          ::infile   !< input filename
  character(len=255)          ::outfile  !< output filename
  character(len=255)          ::filename !< filename

  integer                     ::i              !< dummy
  !integer                     ::ii              !< dummy
  integer                     ::iret              !< return value
  !logical                     ::lstat             !< logical return status
  integer                     ::numarg            !< num of args
  character(len=255)          ::arg(32)           !< cmdline arg
  integer                     ::verbosity =  DEBUG !< verbositylevel 
  character(len=20)           ::myname='hdf2prorad'
  type(conrad_settings)       ::conradSettings !< Settings for the
  !!conrad lib

  !type(prorad_radarprod_meta_st)::prorad_polar_vol !< "raw" input

  !integer::range                !< intermediate range calculation for interpolation
  !integer::ielev                !< elevation iterator
  logical::debugmode            !< debug mode flag

  integer                      ::noelevs !< number of elevations
  character(len=255)           ::intype !< input file type
  character(len=255)           ::product !< product type, vrad or dbzh
  character(len=255)           ::wrkdir='.'
  character(len=255)           ::s !< tmp string

  debugmode=.false.
  arg(:)  = ""
  intype  = "NONE"
  product = "NONE"
  noelevs = 0

  write(*,*) myname, "$Rev: 11219 $"
  ! Read input and output filenames from command line:
  !write(*,*) myname, "Parsing command line args..."
  numarg = iargc()
  if(numarg < 2) then
     call usage
  endif
  do i = 1, numarg
     call getarg(i, arg(i))
     write(*, '(2x,i3,2x,a20)' ) i, arg(i)
  enddo

  do i = 1, numarg
     select case (arg(i))
     case ("-e")
        call getarg(i+1,s)
        read(s,*) noelevs
     case ("-t")
        call getarg(i+1,s)
        intype=trim(s)
     case ("-p")
        call getarg(i+1,s)
        product=trim(s)
     endselect
  enddo

  if(intype == "NONE") then
     write(*,*) "ERROR: Input type not set. Aborting."
     stop 1
  endif
  if(product == "NONE") then
     write(*,*) "ERROR: Product type not set. Aborting."
     stop 1
  endif
  
  if(noelevs < 1) then
     write(*,*) "ERROR: Number of elevations not set. Aborting."
     stop 1
  endif

  if (any(arg == "-h") .or. any(arg == "--help")) call usage

  if (any(arg == "-d")) then
     write(*,*) myname, "debug mode"
     debugmode=.true.
  endif

  if(numarg > 10) then
     write(*,*) myname, "Syntax error."
     call usage
  endif

  infile = arg(numarg-1)
  outfile = arg(numarg)! last argument
  write(*,*) myname, "infile:  ",trim(infile)
  write(*,*) myname, "outfile: ",trim(outfile)
  write(*,*) myname, "noelevs: ",noelevs
  write(*,*) myname, "intype:  ",trim(intype)
  write(*,*) myname, "product: ",trim(product)

  if(trim(product) /= "dbzh" .and. trim(product) /= "vrad")then
     write(*,*) "Error: Unknown product: ",trim(product)
     stop 1
  endif

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "NONE"
  conradSettings%outputformat = "PRORADXML"
  conradSettings%debugMode = debugmode
  call conradInit(conradSettings)

  !!Transfer verbositylevel to proradxml2conrad library (note: the
  !!conrad library and friends use the verbosity found in
  !!conradSettings)
  !cpcverbosity=verbosity
  cpcverbosity=LOOP2
  cpwverbosity=verbosity
  cpverbosity=LOOP2

  ! We need to activate workarounds in the proradxml module, since
  ! the Norwegian data currently lacks wmoid, and since prorad relies
  ! on the "area name" field:
  cpworkarounds = .true.
  ! Print some info
  call conradReport

  filename=trim(infile)

  if(filename(1:15) /= "radar_inputscan")then
     write(*,*) "subroutine read_smhiradar requires inputname to be &
          & radar_inputscanXX, where XX is numeric"
     stop 1
  endif

! Open, read and close input HDF5 file
  
  allocate(conrad_polar%polar%slices(noelevs))
  select case(trim(intype))
  case("smhi")
     ! We don't need bufrfilename here...
     call read_smhi(noelevs,wrkdir,conrad_polar,product,s)
#if 0
  case("smhiopera")
     ! We don't need bufrfilename here...
     call read_smhiopera(noelevs,wrkdir,conrad_polar,product,s)
#endif
  case("fmi")
     if(trim(product) == "dbzh")then
        call read_fmiopera(noelevs,wrkdir,conrad_polar,"dbz")
     elseif(trim(product) == "vrad")then
        call read_fmiopera(noelevs,wrkdir,conrad_polar,"vra")
     else
        write(*,*) "Error: Unknown product: ",trim(product)
        stop 1
     endif
  case default
     write(*,*) "Error: Unknown input format: ",trim(intype)
     stop 1
  endselect

  !if (iret /= STATUSOK) stop 1

  ! We have now got the product 'conrad_polar'

  ! Print some stuff:
  call printConradProduct(conrad_polar)
  call printConradProduct(conrad_polar%polar%slices(1))
  if(verbosity>=DEBUG) then
     do i=1,conrad_polar%polar%n_of_slices
        if(verbosity>=LOOP1) then
           write(*,*) myname, "i:",i
           write(*,*) myname, "elevation_angle,alpha,beta of slice ",i,":",&
                &conrad_polar%polar%slices(i)%elevation_angle,&
                &conrad_polar%polar%slices(i)%alpha,&
                &conrad_polar%polar%slices(i)%beta
           call printConradProduct(conrad_polar%polar%slices(i))
        endif
     enddo
  endif

  !Prorad supports dbz range [1..255]. SMHI use [1..254], which fits
  !inside prorad's range. OK.
  !!  write(*,*) myname, "RESHAPING!"
  !!  call conradPixelReshape(conrad_polar,1,255)
  
  ! Deal with the conrad structures
  !! Workaround for Norwegian radars, since wmoid is not in the product.
  !! @sa prorad2prorad and the "workarounds" option.
  call ensureWMOID(conrad_polar,iret)
  if(iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     write(*,*) myname, "Failed to fetch WMOID. Aborting."
     stop 3
  endif
  call ensureAreaName(conrad_polar,iret)
  if(iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     write(*,*) myname, "Failed to fetch AreaName. Aborting."
     stop 3
  endif

  if(debugmode) call dumpConrad(conrad_polar)

  ! Check if output filename contains replacement strings:
  call replaceKeywords(outfile, conrad_polar)

  if(verbosity>=INFO) write(*,*) myname,&
       &"Outputfile: ",trim(outfile)
  
  ! Open, write and close output PRORAD XML file
  call conradOpenWrite(outfile,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  call conradWrite(conrad_polar,iret)
  if (iret /= STATUSOK)write(*,*)myname,trim(getStatusMsg(iret))
  if (iret > STATUSOK)then ! allow for warnings (negative)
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


contains
  
  !> 
  !! Deallocate stuff
  !<
  subroutine deAlloc(iret)
    integer,optional,intent(out)::iret
    if(allocated(conrad_polar%polar%slices))deallocate(conrad_polar%polar%slices)
    if(present(iret))iret=0
  end subroutine deAlloc

  subroutine writeStatsToFile(status)
    integer,intent(out)::status    
    character(len=255)::temp
    integer::i1,i2
    character(len=20)::subname="writeStatsToFile"
    integer::iunit = 13
    ! Set log output name 
    temp=outfile
    
    call getStartEndIdx(temp, ".zxml",i1,i2)
    if(i1 /= 0) then
       temp=temp(:i1-1) // ".stats" // temp(i2+1:)
    else
       call getStartEndIdx(temp, ".xml",i1,i2)
       if(i1 /= 0) then
          temp=temp(:i1-1) // ".stats" // temp(i2+1:)
       else
          temp=trim(temp) // ".stats" ! 
       endif
    endif
    write(*,*) myname,subname,"Writing stats to ",trim(temp)

    open(iunit, FILE = temp, STATUS = 'REPLACE')
    call conradStatistics(conrad_polar,unit=iunit,status=iret)
    write(*,*) myname, trim(getStatusMsg(iret))
    status = iret
    close(iunit)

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
  !! dump data contents to file for debugging and/or plotting
  !! @param conrad 
  !! 
  !! @return 
  !<
  subroutine dumpConrad(conrad)
    type(conrad_polar_meta),intent(in) ::conrad    

    integer::ielev                !< elevation iterator
    character(len=255)          ::dumpname !< filename for data dump


     do ielev=1,conrad%polar%n_of_slices
        write(*,*) myname,&
             &"dbg: conrad%polar%slices(ielev)%n_of_bins",&
             &conrad%polar%slices(ielev)%n_of_bins
        write(*,*) myname,&
             &"dbg: conrad%polar%slices(ielev)%n_of_rays",&
             &conrad%polar%slices(ielev)%n_of_rays

        dumpname=outfile
        call replaceKeywords(dumpname, conrad)
        call setDumpName(dumpname,&
             &real(conrad%polar%slices(ielev)%&
             &elevation_angle,kind=4),"_conrad_dump.flag")
        write(*,*) myname,"Dump file: ", trim(dumpname)
        call array2matrixfile(conradflags2int(conrad&
             &%polar%slices(ielev)%flags),&
             & fname=dumpname,&
             & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
             & collength=conrad%polar%slices(ielev)%n_of_rays)

        select case(conrad%polar%slices(ielev)%datatype)
        case('dbz') 
           dumpname=outfile
           call replaceKeywords(dumpname, conrad)
           call setDumpName(dumpname,&
                &real(conrad%polar%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.zpix")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(&
                &real(conrad%polar%slices(ielev)%buffer,kind=kindOfReal),&
                & fname=dumpname,&
                & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
                & collength=conrad%polar%slices(ielev)%n_of_rays)

           dumpname=outfile
           call replaceKeywords(dumpname, conrad)
           call setDumpName(dumpname,&
                &real(conrad%polar%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.dbz")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(conradReflVals2dBZ(&
                &conrad%polar%slices(ielev)%buffer,&
                &conrad%polar%slices(ielev)%flags,&
                &conrad%polar%slices(ielev)%alpha,&
                &conrad%polar%slices(ielev)%beta),&
                & fname=dumpname,&
                & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
                & collength=conrad%polar%slices(ielev)%n_of_rays)
        case('vr')

           dumpname=outfile
           call replaceKeywords(dumpname, conrad)
           call setDumpName(dumpname,&
                &real(conrad%polar%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.vpix")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(&
                &real(conrad%polar%slices(ielev)%buffer,kind=kindOfReal),&
                & fname=dumpname,&
                & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
                & collength=conrad%polar%slices(ielev)%n_of_rays)

           dumpname=outfile
           call replaceKeywords(dumpname, conrad)

           call setDumpName(dumpname,&
                &real(conrad%polar%slices(ielev)%&
                &elevation_angle,kind=4),"_conrad_dump.vr")
           write(*,*) myname,"Dump file: ", trim(dumpname)
           call array2matrixfile(conradVrVals2velocity(&
                &conrad%polar%slices(ielev)%buffer,&
                &conrad%polar%slices(ielev)%flags,&
                &conrad%polar%slices(ielev)%alpha,&
                &conrad%polar%slices(ielev)%beta),&
                & fname=dumpname,&
                & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
                & collength=conrad%polar%slices(ielev)%n_of_rays)
        endselect
     enddo
   end subroutine dumpConrad
  
  !> 
  !! Print usage info and exit
  !<
  subroutine usage
    implicit none
    write(*,*) "Usage: &
         &hdf2prorad [-h|--help] [-d] &
         &-t <input type: 'smhi', 'smhiopera' or 'fmi'> &
         &-p <product type: 'vrad' or 'dbzh'> &
         &-e <noelevs> &
         &<input HDF5 file> &
         &<output prorad xml file>"
    write(*,*) "       &
         &options arguments must precede file arguments"
    write(*,*) "       &
         &These strings will be substituted in the outname: ",&
         & getReplacementKeys()
    write(*,*) "Examples:"
    write(*,*) "       &
         &hdf2prorad file.h5 %Y%m%d%H_%WMOID.zxml"
    stop 1
  end subroutine usage

#else
    write(*,*) 'Please recompile with PRORAD libraries'
    write(*,*) 'Add -DPRORAD to CENTREFLAGS in your config file'
    stop 1
#endif
#else
    write(*,*) 'Please recompile with HDF5 libraries'
    write(*,*) 'Add -DUSE_HDF5 to CENTREFLAGS in your config file'
    stop 1
#endif

end program hdf2prorad
