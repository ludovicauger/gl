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
!! @file conrad.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar  3 19:39:02 2011
!! 
!! @brief File containing the main conrad module
!<

!>
!! @brief This module contains the interface for converting radar
!! data file formats. 
!!
!! It is the core part of the CONRAD library, and support writing of
!! output formats can be found in conrad_<format>.F90. Eg. Meteo-
!! France radar data BUFR files through the routines in
!! conrad_mfbufr.F90 (also using iomfbufr.F90).
!! In order to create a Meteo-France BUFR file, one
!! should initiate this module (conradInit), fill in the conrad types,
!! open the output file for writing (conradOpenWrite), write
!! (conradWrite), and close the file (conradCloseWrite).
!!
!! Since type inheritance and some other features are not supported
!! by the F95+ standard, some methods are written rather over
!! verbosely. Specifically, it is not allowed to do
!! @verbatim
!! type(ABSTRACT_TYPE_T)::outputformat
!! type(FORMAT_MFBUFR_T)::FORMAT_MFBUFR
!! type(FORMAT_PRORADXML_T)::FORMAT_PRORADXML
!!
!! select case(format)
!!   case("MFBUFR")
!!     outputformat = FORMAT_MFBUFR
!!   case("OTHERFORMAT")
!!     ...
!! end select
!! ...
!! call write_interface(outputformat,filename,status)
!! @endverbatim
!!
!! @verbatim
!! Changelog
!! 2011-03-03 Initial version (MartinG)
!! 2011-07-02 Added support for custom coding of radial winds
!!            (MartinG)
!! 2012-02-06 Removed passing of "originatingSubCenter" (MartinG)
!! 2012-02-10 Broke off MFBUFR specific routines to conrad_mfbufr.F90,
!!            settings in conrad_config.F90 and added semi type
!!            checking as provided through conrad_formats.F90 (MartinG)
!! 2012-02-14 Add PRORAD specific code (inside ifdefs) (MartinG)
!! 2012-02-26 Fix regression in conradInit; allow unknown in/output
!!            format. Thanks to Martin Ridal (MartinG)
!! @endverbatim
!! 
!<
module conrad
  use conrad_types
  use conrad_statuscodes
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX
  use conrad_vars,only:COUT,CERR,CWRN
  use conrad_sanitychecks,only:productSanityCheck,cscverbosity,&
       &conradNotImplemented
  use conrad_config,only:conrad_settings!,conrad_BUFR_settings
  use conrad_formats,only:FORMAT_MFBUFR_T,FORMAT_PRORADXML_T,FORMAT_OPERABUFR_T

!!$  ! Specifics for Meteo-France BUFR (MFBUFR):
  use conrad_mfbufr,only:cmverbosity,MFBUFRInit,&
       &MFBUFROpenWrite,MFBUFRCloseWrite,&
       &MFBUFRWriteAllElevs,MFBUFRWritePolarAllElevs,&
       &MFBUFRWriteCartAllElevs,MFBUFRWritePolarCombAllElevs,&
       &MFBUFROpenRead,MFBUFRCloseRead,MFBUFRReadAllElevs,&
       &MFBUFRReadPolarAllElevs,MFBUFRReadCartAllElevs

  use conrad_conv,only:ccverbosity

  ! Specifics for ProRad (PRORADXML)
#ifdef PRORAD
  use conrad_proradxml,only:cpverbosity,PRORADXMLInit,&
       &PRORADXMLOpenWrite,PRORADXMLCloseWrite,&
       &PRORADXMLWriteAllElevs,PRORADXMLWritePolarAllElevs,&
       &PRORADXMLOpenRead,PRORADXMLCloseRead,&
       &PRORADXMLReadAllElevs,PRORADXMLReadPolarAllElevs

#endif

#ifdef USE_ODIM
  ! Specifics for OPERA BUFR (OPERABUFR)
  use conrad_operabufr,only:coverbosity,OPERABUFRInit,&
       &OPERABUFROpenWrite,OPERABUFRCloseWrite,&
       &OPERABUFRWriteAllElevs,OPERABUFRWritePolarAllElevs
#endif

  implicit none
  private
  public::conradInit,conrad_settings,conradReport
  public::conradReset
  public::conradOpenWrite,conradWrite,conradCloseWrite
  public::conradOpenRead,conradRead,conradCloseRead
  public::conradNotImplemented 
  save

  character(LEN=256) ::dbgfilename !< filename used in debugmode
  
  character(LEN=20),private ::modname = 'CONRAD' !< module name

  logical,private ::isOpenRead    = .false. !< opened for read
  logical,private ::isOpenWrite   = .false. !< opened for write
  logical,private ::isInitialized = .false. !< initialized or not

  !> MFBUFR format identifier
  type(FORMAT_MFBUFR_T),private::FORMAT_MFBUFR
  !> PRORAD XML format identifier
  type(FORMAT_PRORADXML_T),private::FORMAT_PRORADXML 
  !> OPERA BUFR format identifier
  type(FORMAT_OPERABUFR_T),private::FORMAT_OPERABUFR 

  type(conrad_settings),private::settings !< Settings for conrad

  integer,private :: verbosity = INFO !< verbositylevel
  ! transferred from conrad_settings

  !>  Interface for the write routines
  interface conradWrite
     module procedure conradWriteCartAllElevs
     module procedure conradWritePolarAllElevs
     module procedure conradWritePolarCombAllElevs
  end interface conradWrite
  !> Interface to open write routines
  interface conradOpenWrite
     module procedure conradDoOpenWrite
  end interface conradOpenWrite
  !> Interface to close write routines
  interface conradCloseWrite
     module procedure conradDoCloseWrite
  end interface conradCloseWrite

  !> Interface for the open read routines
  interface conradOpenRead
     module procedure conradDoOpenRead
  end interface conradOpenRead
  !> Interface for the close read routines
  interface conradCloseRead
     module procedure conradDoCloseRead
  end interface conradCloseRead
  !> Interface for the read routines
  interface conradRead
     module procedure conradReadCartAllElevs
     module procedure conradReadPolarAllElevs
  end interface conradRead

  ! Interfaces to format specific init/open/close/read/write versions
  ! in sub modules
  interface init
     ! Interfacing to sub module procedures only Fortran 2008?
     module procedure MFBUFRInit
#ifdef PRORAD
     module procedure PRORADXMLInit
#endif
#ifdef USE_ODIM
     module procedure OPERABUFRInit
#endif
     !!   subroutine MFBUFRInit(f,conradSettings,status)
     !!     use conrad_formats
     !!     use conrad_config
     !!     type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
     !!     type(conrad_settings),intent(in)::conradSettings
     !!     integer,intent(out)::status
     !!   end subroutine MFBUFRInit
     
  end interface
  
  ! Interfaces to format specific open/close/read/write routines
  interface openWrite
     module procedure MFBUFROpenWrite
#ifdef PRORAD
     module procedure PRORADXMLOpenWrite
#endif
#ifdef USE_ODIM
     module procedure OPERABUFROpenWrite
#endif
  end interface
  interface closeWrite
     module procedure MFBUFRCloseWrite
#ifdef PRORAD
     module procedure PRORADXMLCloseWrite
#endif
#ifdef USE_ODIM
     module procedure OPERABUFRCloseWrite
#endif
  end interface
  interface openRead
     module procedure MFBUFROpenRead
#ifdef PRORAD
     module procedure PRORADXMLOpenRead
#endif
  end interface
  interface closeRead
     module procedure MFBUFRCloseRead
#ifdef PRORAD
     module procedure PRORADXMLCloseRead
#endif
  end interface
  interface readAllElevs
     ! Cannot interface to an interface:
     module procedure MFBUFRReadCartAllElevs
     module procedure MFBUFRReadPolarAllElevs
#ifdef PRORAD
     module procedure PRORADXMLReadPolarAllElevs
#endif
  end interface
  interface writeAllElevs
     ! Cannot interface to an interface:
     !"Error: Cannot change attributes of use-associated symbol mfbufrwriteallelevs"
     !module procedure MFBUFRWriteAllElevs
     module procedure MFBUFRWriteCartAllElevs
     module procedure MFBUFRWritePolarAllElevs
     module procedure MFBUFRWritePolarCombAllElevs
#ifdef PRORAD
     module procedure PRORADXMLWritePolarAllElevs
#endif
#ifdef USE_ODIM
     module procedure OPERABUFRWritePolarAllElevs
#endif
  end interface

  
contains
  
  ! ------------------------------------------------------------------
  ! Contents
  ! 1   Public functions and routines (see also interfaces)
  ! 2   Private functions and routines (see also interfaces)
  ! 2.1 Private interface routines, to call proper format specific
  !     routine
  ! ------------------------------------------------------------------

  ! ------------------------------------------------------------------
  ! 1   Public functions and routines (see also interfaces)
  ! ------------------------------------------------------------------

  !> 
  !! Printing a small report on the current module settings etc.
  !< 
  subroutine conradReport
    character(LEN=8) ::subname='REPORT'
    if (.not.isInitialized .and. verbosity>=WARN)&
         & write(CERR,*) modname,subname,&
         & "WARNING: Module not initialized. Run conradInit first."
    
    write(COUT,*) modname,subname,&
         &"settings%inputformat   =",trim(settings%inputformat)
    write(COUT,*) modname,subname,&
         &"settings%outputformat  =",trim(settings%outputformat)
    write(COUT,*) modname,subname,&
         &"settings%verbosity     =",settings%verbosity           
    if(settings%inputformat == FORMAT_MFBUFR%ident &
         & .or. settings%outputformat == FORMAT_MFBUFR%ident)then
       write(COUT,*) modname,subname,&
            &"settings%writeBUFRsettings%jwork               =",&
            &settings%writeBUFRsettings%jwork
       write(COUT,*) modname,subname,&
            &"settings%writeBUFRsettings%originatingCenter   =",&
            &settings%writeBUFRsettings%originatingCenter   
       write(COUT,*) modname,subname,&
            &"settings%writeBUFRsettings%originatingSubCenter=",&
            &settings%writeBUFRsettings%originatingSubCenter
       write(COUT,*) modname,subname,&
            &"settings%readBUFRsettings%jwork                =",&
            &settings%readBUFRsettings%jwork               
       write(COUT,*) modname,subname,&
            &"settings%readBUFRsettings%originatingCenter    =",&
            &settings%readBUFRsettings%originatingCenter   
       write(COUT,*) modname,subname,&
            &"settings%readBUFRsettings%originatingSubCenter =",&
            &settings%readBUFRsettings%originatingSubCenter
    endif
  end subroutine conradReport
  
  !> 
  !! Module initialization. Must be called once.
  !! @param conradSettings The conrad settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradInit(conradSettings,status)
    type(conrad_settings),intent(in)::conradSettings
    integer,optional,intent(out)::status
    integer::iret
    character(LEN=12) ::subname='conradInit'

    iret = STATUSOK
    ! Transfer settings to conrad_vars
    COUT = conradSettings%COUT
    CERR = conradSettings%CERR
    CWRN = conradSettings%CWRN

    write(COUT,*) modname,subname, "This is conrad-core $Rev: 11219 $"
    if (isInitialized) then
       write(CERR,*) modname,subname,&
            & "ERROR: Module already initialized!"
       if(present(status)) then 
          status = ERRALREADYINITIALIZED
          return
       else
          stop 1
       endif
    endif

    ! Ok: Defaults are kept:
    settings=conradSettings

    ! Transfer verbosity level to sub-modules (before init, so that
    ! each sub-module can transfer verbosity levels to its sub-
    ! modules):
    verbosity     = settings%verbosity ! conrad
    ccverbosity   = verbosity          ! conrad_conv
    cscverbosity  = verbosity          ! conrad_sanitychecks
    !!cbvverbosity  = verbosity          ! conrad_batorverify
    cmverbosity   = verbosity          ! conrad_mfbufr
#ifdef PRORAD
    cpverbosity   = verbosity          ! conrad_proradxml
#endif

    select case(settings%inputformat)
    case('MFBUFR')
       call init(FORMAT_MFBUFR,settings,iret)
#ifdef PRORAD
    case('PRORADXML')
       call init(FORMAT_PRORADXML,settings,iret)
#endif
    case default
       if(verbosity>=INFO)write(COUT,*) modname,subname,&
            & "Unknown inputformat: ",&
            &trim(settings%inputformat)
    endselect
    
    select case(settings%outputformat)
    case('MFBUFR')
       !outputformat=FORMAT_MFBUFR!no type inheritance in F95
       call init(FORMAT_MFBUFR,settings,iret)
#ifdef PRORAD
    case('PRORADXML')
       call init(FORMAT_PRORADXML,settings,iret)
#endif
#ifdef USE_ODIM
    case('OPERABUFR')
       call init(FORMAT_OPERABUFR,settings,iret)
#endif
    case default
       if(verbosity>=INFO)write(COUT,*) modname,subname,&
            & "Unknown outputformat: ",&
            &trim(settings%outputformat)
    endselect

    ! Catch case when inputformat==outputformat
    if(iret == ERRALREADYINITIALIZED) iret = STATUSOK

    if(iret/=STATUSOK) then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then 
          status = ERRNOTINIT
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    isInitialized = .true.
  end subroutine conradInit

  !> 
  !! Module de-initialization. Will reset values
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradReset(status)
    integer,optional,intent(out)::status
    character(len=16) ::subname='conradReset'
    integer::iret
    type(conrad_settings)::newSettings


    settings = newSettings
    isInitialized = .false.

    if(present(status)) status = STATUSOK
    call conradNotImplemented(modname,subname,iret)
    if(present(status)) status = iret
  end subroutine conradReset

  ! ------------------------------------------------------------------
  ! 2   Private functions and routines (see also interfaces)
  ! ------------------------------------------------------------------

  !> 
  !! Internal routine to ensure that the module is initialized
  !! @param subname Name of subroutine that is calling 
  !! 
  !<
  subroutine ensureInit(subname,status)
    character(len=*) ::subname
    integer,optional,intent(out)::status

    status = STATUSOK

    if (.not.isInitialized) then
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Module is not initialized, call conradInit first"
       status = ERRNOTINIT
       return
    endif
  end subroutine ensureInit

  ! ------------------------------------------------------------------
  ! 2.1 Private interface routines, to call proper format specific
  !     routine
  ! ------------------------------------------------------------------

  !> 
  !! Internal routine to call appropriate open write routine
  !! @param filename filename
  !! @param status status
  !! 
  !<
  subroutine conradDoOpenWrite(filename,status)
    character(len=*),intent(in)::filename
    integer,optional,intent(out) ::status

    character(LEN=16) ::subname='OpenWrite'

    integer::iret

    if(verbosity>=INFO) write(COUT,*) modname,subname, "Opening..."

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if (isOpenWrite) then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Error: File already opened."
       if(present(status)) then
          status = ERRALREADYOPENED
          return
       else
          stop 1
       endif
    endif

    select case (settings%outputformat)
    case ('MFBUFR')
       call openWrite(FORMAT_MFBUFR,filename,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call openWrite(FORMAT_PRORADXML,filename,iret)
#endif
#ifdef USE_ODIM
    case ('OPERABUFR')
       call openWrite(FORMAT_OPERABUFR,filename,iret)
#endif
    case default
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%outputformat)
       iret = ERROUTPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    isOpenWrite = .true.

    if(present(status)) status = STATUSOK
    
  end subroutine conradDoOpenWrite

  !> 
  !! Internal routine to call appropriate close write routine
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradDoCloseWrite(status)
    integer,optional,intent(out)::status
    character(LEN=16) ::subname='CloseWrite'

    integer::iret

    if(verbosity>=INFO) write(COUT,*) modname,subname,"Closing..."

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if (.not.isOpenWrite) then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"File not yet opened, call conradOpenWrite first."
       if(present(status)) then
          status = ERRNOTOPEN 
          return
       else
          stop 1
       endif
    endif

    select case (settings%outputformat)
    case ('MFBUFR')
       call closeWrite(FORMAT_MFBUFR,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call closeWrite(FORMAT_PRORADXML,iret)
#endif
#ifdef USE_ODIM
    case ('OPERABUFR')
       call closeWrite(FORMAT_OPERABUFR,iret)
#endif
    case default
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%outputformat)
       iret = ERROUTPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradDoCloseWrite

  !> 
  !! Internal routine to call appropriate open read routine
  !! @param filename filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradDoOpenRead(filename,status)
    character(len=*),intent(in)::filename
    integer,optional,intent(out) ::status

    character(LEN=16) ::subname='OpenRead'

    integer::iret

    if(verbosity>=INFO)write(COUT,*) modname,subname, "Opening..."

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if (isOpenRead) then
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Error: File already opened."
       if(present(status)) then
          status = ERRALREADYOPENED
          return
       else
          stop 1
       endif
    endif

    select case (settings%inputformat)
    case ('MFBUFR')
       call openRead(FORMAT_MFBUFR,filename,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call openRead(FORMAT_PRORADXML,filename,iret)
#endif
    case default
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%inputformat)
       iret = ERRINPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    isOpenRead = .true.
    if(present(status)) status = STATUSOK
    
  end subroutine conradDoOpenRead


  !> 
  !! Internal routine to call appropriate close read routine
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradDoCloseRead(status)
    integer,optional,intent(out)::status
    character(LEN=16) ::subname='CloseRead'

    integer::iret

    if(verbosity>=INFO)write(COUT,*) modname,subname, "Closing..."

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if (.not.isOpenRead) then
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"File not yet opened, call conradOpenRead first."
       if(present(status)) then
          status = ERRNOTOPEN 
          return
       else
          stop 1
       endif
    endif

    select case (settings%inputformat)
    case ('MFBUFR')
       call closeRead(FORMAT_MFBUFR,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call closeRead(FORMAT_PRORADXML,iret)
#endif
    case default
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Unknown input format: ",trim(settings%inputformat)
       iret = ERRINPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradDoCloseRead


  !> 
  !! Routine for writing conrad cartesian product, all elevations in
  !! one go.
  !! @param conrad_cartesian_Z 
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @return 
  !<
  subroutine conradWriteCartAllElevs(conrad_cartesian_Z,status)
    type(conrad_cartesian_meta)::conrad_cartesian_Z
    integer,optional,intent(out) ::status

    character(LEN=18) ::subname='WriteCartAllElevs'
    integer ::iret

    if(verbosity>=INFO) write(COUT,*) modname,subname,&
         &"Writing all elevations in one go"

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    call productSanityCheck(conrad_cartesian_Z,iret)
    if (iret /= STATUSOK) then
       if(present(status)) then
          status = iret
          return
       else
          if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          stop 1
       endif
    endif

    select case (settings%outputformat)
    case ('MFBUFR')
       call writeAllElevs(FORMAT_MFBUFR,conrad_cartesian_Z,iret)
    case default
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%outputformat)
       iret = ERROUTPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradWriteCartAllElevs

  ! -------------------
  ! Write routines for polar product
  ! -------------------

  !> 
  !! Routine for writing conrad polar product, all elevations in
  !! one go
  !! @param conrad_polar conrad polar dBZ product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! 
  !! @return 
  !<
  subroutine conradWritePolarAllElevs(conrad_polar,status)
    type(conrad_polar_meta)::conrad_polar
    integer,optional,intent(out) ::status

    character(LEN=20) ::subname='WritePolarAllElevs'
    integer ::iret

    if(verbosity>=INFO) write(COUT,*) modname,subname,&
         &"Writing all elevations in one go"

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    call productSanityCheck(conrad_polar,iret)
    if (iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &" Error: ", trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    select case (settings%outputformat)
    case ('MFBUFR')
       call writeAllElevs(FORMAT_MFBUFR,conrad_polar,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call writeAllElevs(FORMAT_PRORADXML,conrad_polar,iret)
#endif
#ifdef USE_ODIM
    case ('OPERABUFR')
       call writeAllElevs(FORMAT_OPERABUFR,conrad_polar,iret)
#endif
    case default
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%outputformat)
       iret = ERROUTPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradWritePolarAllElevs

  !> 
  !! Routine for writing conrad polar combined dbz and vr product,
  !! all elevations in one go
  !! @param conrad_polar_comb conrad polar combined dBZ and Vr product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! 
  !! @return 
  !<
  subroutine conradWritePolarCombAllElevs(conrad_polar_comb,status)
    type(conrad_polar_comb_meta)::conrad_polar_comb
    integer,optional,intent(out) ::status

    character(LEN=30) ::subname='WritePolarCombAllElevs'
    integer ::iret

    if(verbosity>=INFO) write(COUT,*) modname,subname,&
         &"Writing all elevations in one go"

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    call productSanityCheck(conrad_polar_comb,iret)
    if (iret /= STATUSOK) then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &" Error: ", trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    select case (settings%outputformat)
    case ('MFBUFR')
       call writeAllElevs(FORMAT_MFBUFR,conrad_polar_comb,iret)
    case default
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown output format: ",trim(settings%outputformat)
       iret = ERROUTPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       if(verbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradWritePolarCombAllElevs


  !> 
  !! Routine for reading all elevation of a file into a
  !! cartesian dBZ product. Disregards Vr.
  !! @todo Implement Vr.
  !! @param conrad_cartesian_Z conrad Cartesian dBZ product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradReadCartAllElevs(conrad_cartesian_Z,status)
    type(conrad_cartesian_meta)::conrad_cartesian_Z
    integer,optional,intent(out) ::status

    character(LEN=20) ::subname='ReadCartAllElevs'
    integer ::iret

    if(verbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Reading all elevations in one go"

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    select case (settings%inputformat)
    case ('MFBUFR')
       call readAllElevs(FORMAT_MFBUFR,conrad_cartesian_Z,iret)
    case default
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Unknown input format: ",trim(settings%inputformat)
       iret = ERRINPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradReadCartAllElevs

  !> 
  !! Routine for reading all elevation of a file into a
  !! polar product. 
  !! @todo Implement Vr for BUFR
  !! @param conrad_polar conrad polar product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradReadPolarAllElevs(conrad_polar,status)
    type(conrad_polar_meta)::conrad_polar
    integer,optional,intent(out) ::status

    character(LEN=20) ::subname='ReadPolarAllElevs'
    integer ::iret

    if(verbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Reading all elevations in one go"

    call ensureInit(subname,iret)
    if(iret /= STATUSOK) then
       if(present(status))then
          status = iret
          return
       else
          stop 1
       endif
    endif

    select case (settings%inputformat)
    case ('MFBUFR')
       call readAllElevs(FORMAT_MFBUFR,conrad_polar,iret)
#ifdef PRORAD
    case ('PRORADXML')
       call readAllElevs(FORMAT_PRORADXML,conrad_polar,iret)
#endif
    case default
       if(verbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Unknown input format: ",trim(settings%inputformat)
       iret = ERRINPUTFORMAT
    end select

    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname,&
            &trim(getStatusMsg(iret))
       if(present(status)) then
          status = iret
          return
       else
          stop 1
       endif
    endif

    if(present(status)) status = STATUSOK
    
  end subroutine conradReadPolarAllElevs

  ! ------------------------------------------------------------------
  ! 3  Other
  ! ------------------------------------------------------------------



  !! Meh, Fortran 2003 only this one..:
  !!!subroutine ensureAllocatedCartesianSlices(slices,size,status)
  !!!  use conrad_types,only:conrad_cartesianslice
  !!!  implicit none
  !!!  type(conrad_cartesianslice),allocatable,intent(inout)::slices(:)
  !!!  integer::size
  !!!  integer::status
  !!!  integer::iret
  !!!  character(LEN=32) ::subname='ensureAllocatedCartesianSlices'
  !!!
  !!!  if (.not.allocated(slices)) then
  !!!     allocate(slices(size),stat=iret)
  !!!     if(iret /= 0) then
  !!!        if(verbosity>=1)write(*,*) modname,subname, "Allocation error: ",&
  !!!             &"conradZ%cartesian%slices(maxSlices)",&
  !!!             &size,iret
  !!!        stop 1
  !!!     else
  !!!        if(verbosity>=1)write(*,*) modname,subname,&
  !!!             & "Allocated: conradZ%cartesian%slices:",size
  !!!     endif
  !!!  endif
  !!!end subroutine ensureAllocatedCartesianSlices

  
end module conrad
