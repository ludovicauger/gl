!! $Id: conrad_OPERABUFR.F90 10490 2012-03-20 15:04:15Z martinsg $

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
!! @file conrad_operabufr.F90
!! @author Eoin Whelan <eoin.whelan@met.ie>
!! @date Fri Feb 10 12:41:06 2012
!! 
!! @brief File containing IO calls to OPERABUFR file format
!<

!>
!! @brief This module contains the OPERABUFR interface, used 
!! by conrad main module
!!
!! @verbatim
!! Changelog
!! 2012-03-15 Create operabufr routines (shamelessly hacked iomfbufr subroutines)
!! @endverbatim
!! 
!<
#ifdef USE_ODIM
module conrad_operabufr
  use conrad_types
  use conrad_statuscodes
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX
  use conrad_vars,only:COUT,CERR
  use conrad_sanitychecks,only:conradNotImplemented
  use conrad_config,only:conrad_settings,conrad_bufr_settings
  use conrad_formats,only:FORMAT_OPERABUFR_T

  ! Specifics for OPERA BUFR (OPERABUFR):
  use conrad_operabufr_conv
  use iooperabufr,only:iooperabufrOpenWrite,iooperabufrCloseWrite,&
       &values2operabufr,bufr2values,iooperabufrverbosity,iooperabufrdebugmode

  implicit none
  private 
  save

  public::OPERABUFROpenWrite
  public::OPERABUFRCloseWrite
  public::OPERABUFRWritePolarAllElevs
  public::OPERABUFRWriteAllElevs
  public::OPERABUFRInit,OPERABUFRReInit

  !> 
  !! Interface for writing OPERABUFR volume
  !<
  interface OPERABUFRWriteAllElevs
     module procedure OPERABUFRWritePolarAllElevs
  end interface

  character(LEN=20),private ::modname = 'CONRAD_OPERABUFR' !< module name

  logical,private ::isInitialized = .false. !< initialized or not

  type(conrad_settings),private::settings !< Settings for conrad_OPERABUFR
  integer,public :: coverbosity = INFO !< verbositylevel

contains

  !> 
  !! Module initialization. Must be called once.
  !! @param f implicit routine selection
  !! @param conradSettings The conrad settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine OPERABUFRInit(f,conradSettings,status)
    type(FORMAT_OPERABUFR_T),intent(in)::f !< implicit routine selection
    type(conrad_settings),intent(in)::conradSettings !< settings
    integer,intent(out)::status !< status

    character(LEN=20) ::subname='OPERABUFRInit'

    COUT=conradSettings%COUT
    CERR=conradSettings%CERR

    write(COUT,*) modname,subname, "This is conrad_OPERABUFR $Rev: 10490 $"

    if (isInitialized) then
       write(COUT,*) modname,subname,&
            & "Module already initialized."
       status = ERRALREADYINITIALIZED
       return
    endif
    
    ! Ok: Defaults are kept:
    settings=conradSettings

    select case(settings%inputformat)
    case("OPERABUFR")
       ! not sure what to do yet
    case default
       ! nothing
    endselect

    select case(settings%outputformat)
    case("OPERABUFR")
       ! Transfer legacy wind encoding flag to conrad_OPERABUFR_conv module:
       if(settings%writeBUFRsettings%legacy_wind_encoding &
            & == CFALSE) cmc_legacy_wind_encoding = .false.
       if(settings%writeBUFRsettings%legacy_wind_encoding &
            & == CTRUE) cmc_legacy_wind_encoding = .true.
    case default
       !write(CERR,*) modname,subname,&
       !     &"Unexpected output format for this module: ",&
       !     trim(settings%outputformat),". Aborting."
       !status = ERRNOTINIT
       !return
    endselect

    ! Transfer verbosity level to sub-modules:
    coverbosity       = settings%verbosity ! conrad_OPERABUFR
    cocverbosity      = settings%verbosity ! conrad_OPERABUFR_conv
    ioOPERABUFRverbosity = settings%verbosity ! ioOPERABUFR
    ioOPERABUFRdebugmode = settings%debugMode ! ioOPERABUFR
    cocdebugmode      = settings%debugMode ! conrad_OPERABUFR_conv

    if(coverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Format: ", trim(f%ident)

    isInitialized = .true.
    status = STATUSOK
  end subroutine OPERABUFRInit

  !> 
  !! Module re-initialization. Can be called after OPERABUFRInit, and
  !! allows re-initialization of certain values. The reason for this
  !! routine to exist is to make it possible to set values not known
  !! before conrad structures are filled.
  !! @note This module will overwrite ALL settings in
  !! conrad_settings%writeBUFRsettings (@sa conrad_BUFR_settings)
  !! 
  !! 
  !! @param f implicit routine selection
  !! @param writeBUFRSettings The write BUFR settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @sa conrad_statuscodes
  !! @sa OPERABUFRInit
  !! @sa 
  !<
  subroutine OPERABUFRReInit(writeBUFRSettings,status)
    type(conrad_BUFR_settings),intent(in)::writeBUFRSettings !< settings
    integer,intent(out)::status !< status

    character(LEN=20) ::subname='OPERABUFRReInit'

    status = STATUSOK
    if (.not.isInitialized) then
       write(CERR,*) modname,subname,&
            & "Module not initialized, run OPERABUFRInit first."
       status = ERRNOTINIT
       return
    endif

    ! Transfer new values:
    settings%writeBUFRsettings = writeBUFRsettings
  end subroutine OPERABUFRReInit

  !> 
  !! Module d-initialization. Will deallocate and reset local values
  !! 
  !! @param status return code
  !<
  subroutine OPERABUFRReset(status)
    integer,optional,intent(out)::status
    character(len=16) ::subname='OPERABUFRReset'
    type(conrad_settings)::newSettings

    settings = newSettings
    
    COUT=settings%COUT
    CERR=settings%CERR

    isInitialized = .false.

    if(present(status)) status = STATUSOK
  end subroutine OPERABUFRReset



  ! ------------------------------------------------------------------
  !  read/write routines for OPERA BUFR (OPERABUFR)
  ! ------------------------------------------------------------------

  !> 
  !! Open OPERABUFR file for writing
  !! @param filename OPERABUFR filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine OPERABUFROpenWrite(f,filename,status)
    type(FORMAT_OPERABUFR_T)::f      !< implicit routine selection
    character(len=255),intent(in)::filename !< filename
    integer,intent(out)::status             !< status

    character(LEN=18) ::subname='OPERABUFROpenWrite' !< name
    integer::iret

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Open file for writing
    call ioOPERABUFROpenWrite(filename,iret)
    if (iret /= 0) then
       if(coverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Opening failed on ",trim(filename)
       status = ERROPENERROR
       return
    endif
    status = STATUSOK
  end subroutine OPERABUFROpenWrite

  !> 
  !! Close OPERABUFR file
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine OPERABUFRCloseWrite(f,status)
    type(FORMAT_OPERABUFR_T)::f      !< implicit routine selection
    integer,intent(out)::status !< status
    character(LEN=19) ::subname='OPERABUFRCloseWrite'

    integer::iret               !<status code

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    if(coverbosity>=INFO) write(COUT,*) modname,subname,"Closing"

    call ioOPERABUFRCloseWrite(iret)
    if(iret == 0) status = STATUSOK
  end subroutine OPERABUFRCloseWrite

  !> 
  !! Internal
  !! @param conradPol conrad polar product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine OPERABUFRWritePolarAllElevs(f,conradPol,status)
    use parkind, only:JPRB
    type(FORMAT_OPERABUFR_T)::f      !< implicit routine selection
    !> conrad polar product
    type(conrad_polar_meta),intent(in) ::conradPol
    integer,intent(out)::status !< status

    character(LEN=27) ::subname='OPERABUFRWritePolarAllElevs'
    integer ::iret

    !> Work array for OPERABUFR read
    real(KIND=JPRB),allocatable          ::valuesw(:) 
    character(len=80),allocatable        ::cvaluesw(:) 
    integer(KIND=kindOfInt),allocatable  ::encKDATA(:) 

    !dbg!integer::idbg

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Allocate work array:
    if(settings%writeBUFRsettings%jwork == imiss) then

       !! Calculate appropriate jwork size: We have n_of_rays subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%writeBUFRsettings%jwork = &
            &(15 + 3*conradPol%polar%slices(1)%n_of_bins&
            & +(60+12+48+80+18   +1)&
            &)*conradPol%polar%slices(1)%n_of_rays
    endif

    if(coverbosity>=INFO2)write(COUT,*) modname,subname,&
               & "settings%writeBUFRsettings%jwork: ", &
               &settings%writeBUFRsettings%jwork

    if (.not.allocated(valuesw)) then
       allocate(valuesw(settings%writeBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(coverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(coverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if (.not.allocated(cvaluesw)) then
       allocate(cvaluesw(settings%writeBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(coverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(coverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if (.not.allocated(encKDATA)) then
       allocate(encKDATA(200),stat=iret)
       if(iret /= 0) then
          if(coverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(coverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if(coverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"conradPol%radarinfo%sitename: ",&
         &trim(conradPol%radarinfo%sitename)

    ! Loop through all slices (elevations):
    if(coverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Looping elevations (slices): ",&
         &conradPol%polar%n_of_slices

       ! Convert conrad types to values array
       !call conrad2OPERABUFRvalues(&
       call conrad2OPERABUFRvalues(&
            &conradPol,valuesw,cvaluesw,encKDATA,&
            &status=iret)
       if(iret /= STATUSOK) then
          if(coverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          status = iret
          return
       endif
       
       ! Write values array to BUFR file
       !! @warning assuming constant sizes (n_of_bins,n_of_rays) for
       !! all elevations
       if(coverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling values2operabufr n_of_bins,n_of_rays:", &
            &conradPol%polar%slices(1)%n_of_bins,&
            &conradPol%polar%slices(1)%n_of_rays
       
       call values2operabufr(values=valuesw,&
            &cvalues=cvaluesw,encKDATA=encKDATA,&
            &originatingCenter=settings%writeBUFRsettings%originatingCenter,&
            &originatingSubCenter=settings%writeBUFRsettings%originatingSubCenter,&
            &subsets=conradPol%polar%slices(1)%n_of_rays,&
            &veclength=conradPol%polar%slices(1)%n_of_bins,&
            &bfrstatus=iret)
       if(iret/=0)then
          if(coverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error in values2operabufr."
          status = ERRWRITEERROR
          return
       endif
    
    ! Deallocate values:
    if(allocated(valuesw)) deallocate(valuesw)
    if(allocated(cvaluesw)) deallocate(cvaluesw)
    status = STATUSOK
  end subroutine OPERABUFRWritePolarAllElevs
  
end module conrad_OPERABUFR
#endif
