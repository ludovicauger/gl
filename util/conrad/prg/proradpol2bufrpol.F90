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
!! @file proradpol2bufrpol.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue Feb 14 12:42:53 2012
!! 
!! @brief Program to convert PRORAD XML files (met.no) to 
!! Meteo-France polar volume BUFR files
!! 
!! @verbatim
!! Changelog
!! 2012-02-14 Initial (MartinG)
!! @endverbatim
!<

!>
!! program proradpol2bufrpol
!<

program proradpol2bufrpol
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

!!$  ! Stuff from the PRORAD XML reader library. 
!!$  use prorad_api!prorad_xml_read,prorad_types_mod
!!$  use prorad_processing_api,only:prorad_polarslice_to_ppi,prorad_sort_polar
!!$
  ! The prorad<->conrad converter library:
  !!use conrad_proradxml_conv,only:prorad2conrad,cpcverbosity
  use conrad_proradxml_workarounds,only:ensureWMOID,ensureEssentials,&
       &cpwverbosity

  ! Utility modules
  use datetime_conversion,only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_stats,only:conradStatistics

  use conrad_conv,only:conradReflVals2dBZ,&
       & conradVrVals2velocity,conradFlags2int,&
       & replaceKeywords,getStartEndIdx,getReplacementKeys,&
       & makeSameNumberOfRangeBins,makeSameNumberOfRays,&
       & combineMax,combineInterpolate,combineUseCenterline
  use conradfileio,only:array2matrixfile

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
  integer                     ::verbosity =  INFO2 !< verbositylevel 
  character(len=20)           ::myname='proradpol2bufrpol'
  type(conrad_settings)       ::conradSettings !< Settings for the
  !!conrad lib

  !integer::range                !< intermediate range calculation for interpolation
  !integer::ielev                !< elevation iterator
  logical::debugmode            !< debug mode flag
  integer::i1,i2

  debugmode=.false.

  !!Transfer verbositylevel to proradxml2conrad library (note: the
  !!conrad library and friends use the verbosity found in
  !!conradSettings)
!!$  cpcverbosity=verbosity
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

  if(numarg > 3) then
     write(*,*) myname, "Syntax error."
     call usage
  endif

  infile = arg(numarg-1)
  outfile = arg(numarg)! last argument
  write(*,*) myname, "infile:",trim(infile)
  write(*,*) myname, "outfile:",trim(outfile)

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "PRORADXML"
  conradSettings%outputformat = "MFBUFR"
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CFALSE
  conradSettings%debugMode = debugmode
  call conradInit(conradSettings)

  ! Print some info
  call conradReport

  filename=trim(infile)

  ! Open, read and close input PRORAD XML file
  call conradOpenRead(filename,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradRead(conrad_polar,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseRead(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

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

  !write(*,*) myname, "WARNING: Nuking most of the volume."
  !conrad_polar%polar%n_of_slices = 1

  ! Deal with the conrad structures
  !! Workaround for Norwegian radars, since wmoid is not in the product.
  !! @sa prorad2prorad and the "workarounds" option.
  call ensureWMOID(conrad_polar,iret)
  if(iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     write(*,*) myname, "Failed to fetch WMOID. Aborting."
     stop 3
  endif

  call ensureEssentials(conrad_polar,iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))
  if (iret > STATUSOK)  stop 1! allow for warnings


  ! Check if output filename contains replacement strings:
  call replaceKeywords(outfile, conrad_polar)

  if(verbosity>=INFO) write(*,*) myname,&
       &"Outputfile: ",trim(outfile)
  
  if(debugmode) call dumpConrad(conrad_polar,outfile)

  write(*,*) myname,"1 n_of_bins: ", conrad_polar%polar%slices(:)%n_of_bins
  write(*,*) myname,"1 n_of_rays: ", conrad_polar%polar%slices(:)%n_of_rays

  call makeSameNumberOfRays(conrad_polar,combineUseCenterline,iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))
  if (iret > STATUSOK)  stop 1

  if (debugmode .and. iret /= WARNNOCHANGESMADE)then
     call getStartEndIdx(outfile, ".",i1,i2)
     call dumpConrad(conrad_polar, &
          & outfile(:i1-1) // "_reshaped1." // outfile(i2+1:))
  endif

  write(*,*) myname,"2 n_of_bins: ", conrad_polar%polar%slices(:)%n_of_bins
  write(*,*) myname,"2 n_of_rays: ", conrad_polar%polar%slices(:)%n_of_rays

  call makeSameNumberOfRangeBins(conrad_polar,iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))
  if (iret > STATUSOK)  stop 1

  if (debugmode .and. iret /= WARNNOCHANGESMADE)then
     call getStartEndIdx(outfile, ".",i1,i2)
     call dumpConrad(conrad_polar, &
          & outfile(:i1-1) // "_reshaped2." // outfile(i2+1:))
  endif

  write(*,*) myname,"2 n_of_bins: ", conrad_polar%polar%slices(:)%n_of_bins
  write(*,*) myname,"2 n_of_rays: ", conrad_polar%polar%slices(:)%n_of_rays

  ! Open, write and close output PRORAD XML file
  call conradOpenWrite(outfile,iret)
  if (iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  call conradWrite(conrad_polar,iret)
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
    
    call getStartEndIdx(temp, ".bufr",i1,i2)
    if(i1 /= 0) then
       temp=temp(:i1-1) // ".stats" // temp(i2+1:)
    else
       call getStartEndIdx(temp, ".bfr",i1,i2)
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
  subroutine dumpConrad(conrad,filename)
    type(conrad_polar_meta),intent(in) ::conrad    

    integer::ielev                !< elevation iterator
    character(*)::filename
    character(len=255)          ::dumpname !< filename for data dump


     do ielev=1,conrad%polar%n_of_slices
        write(*,*) myname,&
             &"dbgdbg conrad%polar%slices(ielev)%n_of_bins",&
             &conrad%polar%slices(ielev)%n_of_bins
        write(*,*) myname,&
             &"dbgdbg conrad%polar%slices(ielev)%n_of_rays",&
             &conrad%polar%slices(ielev)%n_of_rays

        dumpname=filename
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
           dumpname=filename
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

           dumpname=filename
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

           dumpname=filename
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

           dumpname=filename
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
         &proradpol2bufrpol [-h|--help] [-d] &
         &<input prorad (z)xml file> &
         &<output bufr file>"
    write(*,*) "       &
         &options arguments must precede file arguments"
    write(*,*) "       &
         &These strings will be substitued in the outname: ",&
         &getReplacementKeys()
    write(*,*) "Examples:"
    write(*,*) "       &
         &proradpol2bufrpol file.xml %AREANAME_%DATATYPE_%Y%m%d%H_%WMOID.bfr"
    stop 1
  end subroutine usage
#else
    write(*,*) 'Please recompile with PRORAD libraries'
    write(*,*) 'Add -DPRORAD to CENTREFLAGS in your config file'
    stop 1
#endif

end program proradpol2bufrpol
