!! $Id$

!! Copyright (C) 2011-2012 met.no.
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
!! @file conrad_proradxml.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Feb 13 20:08:47 2012
!! 
!! @brief File containing IO calls to PRORAD XML file format
!! 
!! 
!<
!>
!! @brief This module contains the PRORAD XML interface, used 
!! by conrad main module
!!
!! @verbatim
!! Changelog
!! 2012-02-10 Initial (MartinG)
!! 2012-03-05 Included PRORAD XML write support (MartinG)
!! 2012-05-14 Check azimuth angles and sort elevation angles (MartinG)
!! @endverbatim
!<

module conrad_proradxml
#ifdef PRORAD
  use conrad_types
  use conrad_statuscodes
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX
  use conrad_vars,only:COUT,CERR
  use conrad_sanitychecks,only:productSanityCheck,conradNotImplemented
  use conrad_config,only:conrad_settings!,conrad_BUFR_settings
  use conrad_formats,only:FORMAT_MFBUFR_T,FORMAT_PRORADXML_T

  use prorad_api!prorad_xml_read,prorad_types_mod
  use prorad_processing_api,only:prorad_polarslice_to_ppi,&
       &prorad_sort_polar,prorad_sort_elevations

  ! The prorad<->conrad converter library:
  !use conrad_proradxml,only:
  use conrad_proradxml_conv,only:prorad2conrad,conrad2prorad,cpcverbosity
  use conrad_proradxml_workarounds,only:ensureWMOID,ensureEssentials,&
       &cpwverbosity

  implicit none
  private 
  save

  public::PRORADXMLInit
  public::PRORADXMLOpenWrite
  public::PRORADXMLCloseWrite
  public::PRORADXMLWritePolarAllElevs
  public::PRORADXMLWriteAllElevs
  public::PRORADXMLOpenRead
  public::PRORADXMLCloseRead
  public::PRORADXMLReadAllElevs
  public::PRORADXMLReadPolarAllElevs

  public::cpworkarounds

  interface PRORADXMLWriteAllElevs
     module procedure PRORADXMLWritePolarAllElevs
  end interface

  interface PRORADXMLReadAllElevs
     module procedure PRORADXMLReadPolarAllElevs
  end interface

  character(LEN=20),private ::modname = 'CONRAD_PRORADXML' !< module name

  logical,private ::isInitialized = .false. !< initialized or not
  logical         ::cpworkarounds = .false. !< use workarounds or not

  type(conrad_settings),private::settings !< Settings for conrad_mfbufr
  integer,public :: cpverbosity = INFO !< verbositylevel

  character(len=255)          ::inputfilename      !< filename
  character(len=255)          ::outputfilename     !< filename
  integer::iunitw = 15                             !< file write unit
  integer::iunitr                                  !< file read unit

contains
  ! ------------------------------------------------------------------
  ! 2.3 Private read/write routines for PRORAD XML (PRORADXML)
  ! ------------------------------------------------------------------
  
  !> 
  !! Module initialization. Must be called once.
  !! @param f implicit routine selection
  !! @param conradSettings The conrad settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine PRORADXMLInit(f,conradSettings,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    type(conrad_settings),intent(in)::conradSettings
    integer,intent(out)::status

    character(LEN=20) ::subname='PRORADXMLInit'

    COUT=conradSettings%COUT
    CERR=conradSettings%CERR

    write(COUT,*) modname,subname, "This is conrad_proradxml $Rev: 11219 $"

    if (isInitialized) then
       write(COUT,*) modname,subname,&
            & "Module already initialized."
       status = ERRALREADYINITIALIZED
       return
    endif
    
    ! Ok: Defaults are kept:
    settings=conradSettings


    select case(settings%inputformat)
    case("PRORADXML")
       ! ok, do nothing
    case default
       ! ok, do nothing
    endselect

    select case(settings%outputformat)
    case("PRORADXML")
       ! ok, do nothing
    case default
       !!write(CERR,*) modname,subname,&
       !!     &"Unexpected output format for this module: ",&
       !!     trim(settings%outputformat),". Aborting."
       !!status = ERRNOTINIT
       !!return
    endselect

    ! Transfer verbosity level to sub-modules:
    cpverbosity  = settings%verbosity ! conrad_proradxml
    cpcverbosity = settings%verbosity ! conrad_proradxml_conv
    cpwverbosity = settings%verbosity ! conrad_proradxml_workarounds
    if(cpverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Format: ", trim(f%ident)

    isInitialized = .true.
    status = STATUSOK
  end subroutine PRORADXMLInit

  !> 
  !! Open PRORADXML file for writing
  !! @param filename PRORADXML filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine PRORADXMLOpenWrite(f,filename,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    character(len=255),intent(in)::filename
    integer,intent(out)::status
    integer::iret

    character(LEN=20) ::subname='PRORADXMLOpenWrite'

    status = STATUSOK

    if(cpverbosity>=INFO) write(COUT,*) modname,subname,"Opening ",&
         &trim(filename)
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Open file for writing
    !@todo implement this
    outputfilename=trim(filename)
    open(iunitw, FILE = outputfilename, STATUS = 'REPLACE',IOSTAT=iret)
    if(iret/=0) then
       if(cpverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Opening failed on ",trim(outputfilename), iret
       status=ERROPENERROR
       return
    endif
  end subroutine PRORADXMLOpenWrite

  !> 
  !! Close PRORADXML file
  !! @param filename PRORADXML filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine PRORADXMLCloseWrite(f,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    integer,intent(out)::status
    character(len=20) ::subname='PRORADXMLCloseWrite'

    integer::iret               !<status code

    status = STATUSOK

    if(cpverbosity>=INFO) write(COUT,*) modname,subname,"Closing ",&
         &trim(outputfilename)
    if(.false.)write(COUT,*) f%ident !avoid compiler warning
    
    close(iunitw, IOSTAT=iret)
    if(iret/=0) then
       if(cpverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Closing failed on ",trim(outputfilename), iret
       status=ERRCLOSEERROR
       return
    endif

  end subroutine PRORADXMLCloseWrite

  !> 
  !! Internal
  !! @param filename filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine PRORADXMLOpenRead(f,filename,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    character(len=255),intent(in)::filename
    integer,intent(out)::status

    character(len=20) ::subname='PRORADXMLOpenRead'
    integer           ::iret
    logical           ::lstat   !< logical return
    !status
    ! Open file for writing
    ! @todo Implement this

    iret=STATUSOK
    if(cpverbosity>=INFO) write(COUT,*) modname,subname,"Opening ",&
         &trim(filename)
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! The prorad lib segfaults if the file doesn't exist (MartinG 2011),
    ! therefore explicitly check here 
    inquire(FILE=filename, EXIST=lstat) 
    if(.not.lstat) then
       if(cpverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "File doesn't exist: ",trim(filename)
       if(cpverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Opening failed on ",trim(filename)
       status = ERROPENERROR
       return
    endif

    inputfilename=trim(filename)
    status = STATUSOK
    
  end subroutine PRORADXMLOpenRead

  !> 
  !! Internal
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine PRORADXMLCloseRead(f,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    integer,intent(out)::status
    character(LEN=20) ::subname='PRORADXMLCloseRead'

    integer::iret               !<status code

    status = STATUSOK

    if(cpverbosity>=INFO) write(COUT,*) modname,subname,"Closing ",&
         &trim(inputfilename)
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    close(iunitr, IOSTAT=iret)
    if(iret/=0) then
       if(cpverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Closing failed on ",trim(inputfilename), iret
       status=ERRCLOSEERROR
       return
    endif
    
  end subroutine PRORADXMLCloseRead

  !> 
  !! Internal
  !! Routine for writing all elevations of the conrad product to
  !! PRORADXML.
  !! @param conrad conrad product (dbz or vr)
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine PRORADXMLWritePolarAllElevs(f,conrad,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    type(conrad_polar_meta),intent(in) ::conrad
    integer,intent(out)::status
    integer::iret
    character(len=20) ::subname='PRORADXMLWritePolar'
    type(prorad_radarprod_meta_st)::prorad_polar_vol

    if(cpverbosity>=INFO)write(COUT,*)modname,subname,&
         &"Start subroutine"

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    status = STATUSOK

    ! convert prorad -> conrad
    call conrad2prorad(conrad,prorad_polar_vol,status,workarounds=cpworkarounds)
    if(status /= STATUSOK) then
       if(cpverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            & trim(getStatusMsg(status))
    endif
    if(status > STATUSOK) return ! Allow warnings (negative)
    if(cpverbosity>=INFO2)write(COUT,*)modname,subname,&
         & "Calling prorad C library for writing ",&
         &trim(outputfilename)
    call prorad_xml_write(outputfilename,prorad_polar_vol,iret)
    if(cpverbosity>=INFO2) write(COUT,*) modname,subname,&
         & "prorad_xml_write, status = ", iret
    if (iret /= 0) then
       status = ERRWRITEERROR
       return
    endif
  end subroutine PRORADXMLWritePolarAllElevs

  !> 
  !! Internal
  !! Routine for reading all elevations of the prorad  product to conrad.
  !! @param conrad conrad product (dbz or vr)
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine PRORADXMLReadPolarAllElevs(f,conrad,status)
    type(FORMAT_PRORADXML_T)::f      !< implicit routine selection
    type(conrad_polar_meta),intent(out) ::conrad
    integer,intent(out)::status
    integer::iret
    character(len=20) ::subname='PRORADXMLReadPolar'
    type(prorad_radarprod_meta_st)::prorad_polar_vol
    integer::i,j                !< counters
    logical::sorted

    if(.false.)write(COUT,*) f%ident !avoid compiler warning
    status = STATUSOK
    if(cpverbosity>=INFO2)write(COUT,*)modname,subname,&
         & "Calling prorad C library for reading ",trim(inputfilename)
    call prorad_xml_read(inputfilename,prorad_polar_vol,iret)
    if(cpverbosity>=INFO2) write(COUT,*) modname,subname,&
         & "prorad_xml_read, status = ", iret
    if (iret /= 0) then
       status = ERRREADERROR
       return
    endif
    
    ! Determine product type:
    if (allocated(prorad_polar_vol%polar_st%slices)) then
       if(cpverbosity>=INFO2) write(COUT,*) modname,subname,&
            &'The file ',trim(inputfilename),&
            &' contains polar product'
    else
       if(cpverbosity>=INFO2) write(COUT,*) modname,subname,&
            &'The file ',trim(inputfilename),&
            &' does not contain polar volume product'
       status = ERRUNKNOWNPRODUCT
       return
    endif
    

    if(cpverbosity>=INFO) write(COUT,*) modname,subname, &
         &"Checking if product azimuth angles are sorted..."
    sorted=.true.
    do i=1,prorad_polar_vol%polar_st%n_of_slices
       do j=1,prorad_polar_vol%polar_st%slices(i)%startangles_size-1
          !!write(*,*) modname,subname, "dbg: ",i,&
          !!     &prorad_polar_vol%polar_st%slices(i)%startangles(j),&
          !!     &prorad_polar_vol%polar_st%slices(i)%startangles(j+1)
          ! Note: Equal azimuth angles may occur, therefore "<="
          if(.not.prorad_polar_vol%polar_st%slices(i)%startangles(j)&
               & <= prorad_polar_vol%polar_st%slices(i)%startangles(j+1)&
               &)then
             if(cpverbosity>=CRITICAL) write(COUT,*)modname,subname,&
                  &"Product not sorted:&
                  & Azimuth angles are not in ascending order&
                  &for slice ",i,".&
                  & Aborting."
             if(cpverbosity>=INFO2) write(COUT,*)modname,subname,&
                  &"a,b:",prorad_polar_vol%polar_st%slices(i)%&
                  &startangles(j),prorad_polar_vol%polar_st%slices(i)%&
                  &startangles(j+1)
             if(cpverbosity>=INFO2) write(COUT,*)modname,subname,&
                  &"Azimuth angles for slice ",i,": ",&
                  &prorad_polar_vol%polar_st%slices(i)%startangles
             sorted=.false.
             status = ERRLAYOUTINCONSISTENCY
             return
             ! Sort slices
             !!    if(cpverbosity>=INFO) write(COUT,*) modname,subname, "Sorting..."
             !! Commented out because of segfault, and not strictly
             !! needed anymore, since prorad does this internally
             !! (MartinG 2012-05-10):
             !!    call prorad_sort_polar(prorad_polar_vol%polar_st)
          endif
       enddo
    enddo
    if(cpverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Azimuth angles OK"
    
    if(cpverbosity>=INFO) write(COUT,*) modname,subname, &
         &"Checking if product elevation angles are sorted..."
    sorted=.true.
    do i=1,prorad_polar_vol%polar_st%n_of_slices-1
       if(.not.prorad_polar_vol%polar_st%slices(i)%elevation_angle&
            & <= prorad_polar_vol%polar_st%slices(i+1)%elevation_angle)then
          if(cpverbosity>=INFO2) write(COUT,*)modname,subname,&
               &"Product not sorted:&
               & Elevation angles are not in ascending order."
          if(cpverbosity>=INFO2) write(COUT,*)modname,subname,&
               &"Elevation angles: ",&
               &prorad_polar_vol%polar_st%slices(:)%elevation_angle
          sorted=.false.
          !status = ERRLAYOUTINCONSISTENCY
          !return
       endif
    enddo
    if(.not.sorted) then
       if(cpverbosity>=INFO2) write(COUT,*)modname,subname,&
            &"Sorting elevation angles..."
       call prorad_sort_elevations(prorad_polar_vol%polar_st,iret)
       if (iret /= 0) then
          status = ERRUNKNOWNERROR
          return
       endif
       sorted=.true.
    endif

    if(cpverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Elevation angles OK"
   
    ! convert prorad -> conrad

    !call prorad2conrad(prorad_polar_vol,conrad,status,workarounds=.true.)
    call prorad2conrad(prorad_polar_vol,conrad,status)
    if(status /= STATUSOK) return
    
  end subroutine PRORADXMLReadPolarAllElevs

#endif
end module conrad_proradxml
