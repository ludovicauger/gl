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
!! @file conrad_mfbufr.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Fri Feb 10 12:41:06 2012
!! 
!! @brief File containing IO calls to MFBUFR file format
!<

!>
!! @brief This module contains the MFBUFR interface, used 
!! by conrad main module
!!
!! @verbatim
!! Changelog
!! 2012-02-10 Initial, broken off from conrad.F90 (MartinG)
!! 2012-03-15 Added MFBUFRReInit (MartinG)
!! @endverbatim
!! 
!<
module conrad_mfbufr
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
  use conrad_formats,only:FORMAT_MFBUFR_T

  ! Specifics for Meteo-France BUFR (MFBUFR):
  use conrad_mfbufr_conv!,only:conrad2MFBUFRvalues,conradCart2MFBUFRvalues,conradPolar2MFBUFRvalues,cmcverbosity
  use iomfbufr,only:iomfbufrOpenWrite,iomfbufrCloseWrite,&
       &iomfbufrOpenRead,iomfbufrCloseRead,&
       &values2bufr,bufr2values,iomfbufrverbosity,iomfbufrdebugmode

  implicit none
  private 
  save

  public::MFBUFROpenWrite
  public::MFBUFRCloseWrite
  public::MFBUFRWriteCartAllElevs
  public::MFBUFRWritePolarAllElevs
  public::MFBUFRWritePolarCombAllElevs
  public::MFBUFRWriteAllElevs
  public::MFBUFROpenRead
  public::MFBUFRCloseRead
  public::MFBUFRReadAllElevs
  public::MFBUFRReadPolarAllElevs
  public::MFBUFRReadCartAllElevs
  public::MFBUFRInit,MFBUFRReInit

  !> 
  !! Interface for writing MFBUFR volume
  !<
  interface MFBUFRWriteAllElevs
     module procedure MFBUFRWriteCartAllElevs
     module procedure MFBUFRWritePolarAllElevs
     module procedure MFBUFRWritePolarCombAllElevs
  end interface

  !> 
  !! Interface for reading MFBUFR volume
  !<
  interface MFBUFRReadAllElevs
     module procedure MFBUFRReadCartAllElevs
     module procedure MFBUFRReadPolarAllElevs
  end interface

  character(LEN=20),private ::modname = 'CONRAD_MFBUFR' !< module name

  logical,private ::isInitialized = .false. !< initialized or not

  !> For Meteo-France BUFR decoding: Maximum advection vectors
  integer(kind=kindOfInt),private,parameter::max_adv_vecs = 256
  !> For Meteo-France BUFR decoding: Maximum x size
  integer(kind=kindOfInt),private,parameter::max_x_size   = 512*2
  !> For Meteo-France BUFR decoding: Maximum y size
  integer(kind=kindOfInt),private,parameter::max_y_size   = 512*2

  type(conrad_settings),private::settings !< Settings for conrad_mfbufr
  integer,public :: cmverbosity = INFO !< verbositylevel

contains

  !> 
  !! Module initialization. Must be called once.
  !! @param f implicit routine selection
  !! @param conradSettings The conrad settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine MFBUFRInit(f,conradSettings,status)
    type(FORMAT_MFBUFR_T),intent(in)::f !< implicit routine selection
    type(conrad_settings),intent(in)::conradSettings !< settings
    integer,intent(out)::status !< status

    character(LEN=20) ::subname='MFBUFRInit'

    COUT=conradSettings%COUT
    CERR=conradSettings%CERR

    write(COUT,*) modname,subname, "This is conrad_mfbufr $Rev: 11219 $"

    if (isInitialized) then
       write(COUT,*) modname,subname,&
            & "Module already initialized."
       status = ERRALREADYINITIALIZED
       return
    endif
    
    ! Ok: Defaults are kept:
    settings=conradSettings

    select case(settings%inputformat)
    case("MFBUFR")
       ! not sure what to do yet
    case default
       ! nothing
    endselect

    select case(settings%outputformat)
    case("MFBUFR")
       if(settings%writeBUFRsettings%legacy_wind_encoding/=CFALSE &
            & .and. &
            &settings%writeBUFRsettings%legacy_wind_encoding/=CTRUE)then
          write(CERR,*) modname,subname,&
               &"ERROR: You will have to set the state for legacy&
               & radial wind encoding. The preferred value is CFALSE,&
               & which will work with never versions of BATOR.&
               & For compatibility with BATOR cy36h1.3&
               & (and possibly earlier versions), set&
               & this to CTRUE. This will rescale radial wind values to&
               & static offset and gain values, possibly loosing&
               & precision.&
               & (This flag needs to be set even for a pure reflectivity&
               & product, although it is not used in that case.&
               & Legacy radial wind encoding might be removed in the&
               & future.)"
          write(CERR,*) modname,subname,&
               &"To set the set the flag for legacy radial wind encoding&
               &, your code should look something like the following:"
          write(CERR,*) " type(conrad_settings) ::conradSettings"
          write(CERR,*) " conradSettings%outputformat = 'MFBUFR'"
          write(CERR,*) " conradSettings%writeBUFRsettings%legacy_wind_encoding = CTRUE"
          write(CERR,*) "                      or"
          write(CERR,*) " conradSettings%writeBUFRsettings%legacy_wind_encoding = CFALSE"
          status = ERRNOTINIT
          return
       endif
       
       ! Transfer legacy wind encoding flag to conrad_mfbufr_conv module:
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
    cmverbosity       = settings%verbosity ! conrad_mfbufr
    cmcverbosity      = settings%verbosity ! conrad_mfbufr_conv
    iomfbufrverbosity = settings%verbosity ! iomfbufr
    iomfbufrdebugmode = settings%debugMode ! iomfbufr
    cmcdebugmode      = settings%debugMode ! conrad_mfbufr_conv

    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Format: ", trim(f%ident)

    isInitialized = .true.
    status = STATUSOK
  end subroutine MFBUFRInit

  !> 
  !! Module re-initialization. Can be called after MFBUFRInit, and
  !! allows re-initialization of certain values. The reason for this
  !! routine to exist is to make it possible to set values not known
  !! before conrad structures are filled.
  !! @note This module will overwrite ALL settings in
  !! conrad_settings%writeBUFRsettings (@sa conrad_BUFR_settings)
  !! 
  !! 
  !! @param writeBUFRSettings The write BUFR settings
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @sa conrad_statuscodes
  !! @sa MFBUFRInit
  !! @sa 
  !<
  subroutine MFBUFRReInit(writeBUFRSettings,status)
    type(conrad_BUFR_settings),intent(in)::writeBUFRSettings !< settings
    integer,intent(out)::status !< status

    character(LEN=20) ::subname='MFBUFRReInit'

    status = STATUSOK
    if (.not.isInitialized) then
       write(CERR,*) modname,subname,&
            & "Module not initialized, run MFBUFRInit first."
       status = ERRNOTINIT
       return
    endif

    ! Transfer new values:
    settings%writeBUFRsettings = writeBUFRsettings
  end subroutine MFBUFRReInit

  !> 
  !! Module d-initialization. Will deallocate and reset local values
  !! 
  !! @param status return code
  !<
  subroutine MFBUFRReset(status)
    integer,optional,intent(out)::status
    character(len=16) ::subname='MFBUFRReset'
    type(conrad_settings)::newSettings

    settings = newSettings
    
    COUT=settings%COUT
    CERR=settings%CERR

    isInitialized = .false.
    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"Module reset."

    if(present(status)) status = STATUSOK
  end subroutine MFBUFRReset



  ! ------------------------------------------------------------------
  !  read/write routines for Meteo-France BUFR (MFBUFR)
  ! ------------------------------------------------------------------

  !> 
  !! Open MFBUFR file for writing
  !! @param filename MFBUFR filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine MFBUFROpenWrite(f,filename,status)
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    character(len=255),intent(in)::filename !< filename
    integer,intent(out)::status             !< status

    character(LEN=16) ::subname='MFBUFROpenWrite' !< name
    integer::iret

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Open file for writing
    call iomfbufrOpenWrite(filename,iret)
    if (iret /= 0) then
       if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Opening failed on ",trim(filename)
       status = ERROPENERROR
       return
    endif
    status = STATUSOK
  end subroutine MFBUFROpenWrite

  !> 
  !! Close MFBUFR file
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine MFBUFRCloseWrite(f,status)
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    integer,intent(out)::status !< status
    character(LEN=16) ::subname='MFBUFRCloseWrite'

    integer::iret               !<status code

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    if(cmverbosity>=INFO) write(COUT,*) modname,subname,"Closing"

    call iomfbufrCloseWrite(iret)
    if(iret == 0) status = STATUSOK
  end subroutine MFBUFRCloseWrite

  ! -------------
  ! Write routines for Cartesian product:
  ! -------------

  !> 
  !! Internal
  !! Routine for writing all elevations of the conrad product to MFBUFR.
  !! @param conradCart conrad Cartesian product (dbz or vr)
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine MFBUFRWriteCartAllElevs(f,conradCart,status)
    use parkind, only:JPRB
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    !> conrad Cartsian product 
    type(conrad_cartesian_meta),intent(in) ::conradCart
    integer,intent(out)::status !< status

    character(LEN=26) ::subname='MFBUFRWriteCartAllElevs'
    integer ::ielev             !<elevation loop counter
    integer ::kel               !<values in each subset (stride)
    integer ::iret
    real(kind=JPRB)::alphahack = 0 !< hack for high-precision alpha

    !> Work array for MFBUFR read
    real(KIND=JPRB),allocatable  ::valuesw(:) 

    !dbg!integer::idbg
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Allocate work array:
    if(settings%writeBUFRsettings%jwork == imiss) then
       ! Sanitycheck:
       if(settings%writeBUFRsettings%n_of_adv_vecs < 0)then
          if(cmverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Negative value for advection values. &
               &Cannot calculate jwork. Aborting."
          status = ERRNEGATIVESIZE
          return
       endif
       !! Calculate appropriate jwork size: We have y_size subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! The advection vectors contains two elements for each subset.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%writeBUFRsettings%jwork = &
            &(3*conradCart%cartesian%slices(1)%x_size&
            & +2*settings%writeBUFRsettings%n_of_adv_vecs&
            & +(60+12+48+80+18   +1)&
            &)*conradCart%cartesian%slices(1)%y_size
    endif

    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               & "settings%writeBUFRsettings%jwork: ", &
               &settings%writeBUFRsettings%jwork

    if (.not.allocated(valuesw)) then
       allocate(valuesw(settings%writeBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cmverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"conradCart%radarinfo%sitename: ",&
         &trim(conradCart%radarinfo%sitename)

    ! Loop through all slices (elevations):
    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Looping elevations (slices): ",&
         &conradCart%cartesian%n_of_slices

    do ielev=1,conradCart%cartesian%n_of_slices

       ! Convert conrad types to values array
       call conrad2MFBUFRvalues(conradCart,ielev,valuesw,kel,&
            &nAdvectionVectors=&
            &  settings%writeBUFRsettings%n_of_adv_vecs,&
            &status=iret,alphahack=alphahack)
       if(iret/=STATUSOK)then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          status = iret
          return
       endif

       ! Write values array to MFBUFR file
       !! @warning Assuming constant sizes (x_size,y_size) for all
       !! elevations
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling values2bufr ", &
            &conradCart%cartesian%slices(1)%x_size,&
            &conradCart%cartesian%slices(1)%y_size
       call values2bufr(values=valuesw,kel=kel,&
            &originatingCenter=settings%writeBUFRsettings%originatingCenter,&
            &subsets=conradCart%cartesian%slices(1)%y_size,&
            &veclength=conradCart%cartesian%slices(1)%x_size,&
            &nAdvectionVectors&
            &=settings%writeBUFRsettings%n_of_adv_vecs,&
            &bfrstatus=iret,alphahack=alphahack)
       if(iret/=0)then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error in values2bufr."
          status = ERRWRITEERROR
          return
       endif
    enddo!ielev
    
    ! Deallocate values:
    if(allocated(valuesw)) deallocate(valuesw)
    
  end subroutine MFBUFRWriteCartAllElevs

  !> 
  !! Internal
  !! @param conradPol conrad polar product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine MFBUFRWritePolarAllElevs(f,conradPol,status)
    use parkind, only:JPRB
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    !> conrad polar product
    type(conrad_polar_meta),intent(in) ::conradPol
    integer,intent(out)::status !< status

    character(LEN=26) ::subname='MFBUFRWritePolarAllElevs'
    integer ::ielev             !<elevation loop counter
    integer ::kel               !<values in each subset (stride)
    integer ::iret
    real(kind=JPRB)::alphahack = 0 !< hack for high-precision alpha

    !> Work array for MFBUFR read
    real(KIND=JPRB),allocatable  ::valuesw(:) 

    !dbg!integer::idbg

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Allocate work array:
    if(settings%writeBUFRsettings%jwork == imiss) then

       ! Sanitycheck:
       if(settings%writeBUFRsettings%n_of_adv_vecs < 0)then
          if(cmverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Negative value for advection values. &
               &Cannot calculate jwork.Aborting."
          status = ERRNEGATIVESIZE
          return
       endif
       !! Calculate appropriate jwork size: We have n_of_rays subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! The advection vectors contains two elements for each subset.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%writeBUFRsettings%jwork = &
            &(3*conradPol%polar%slices(1)%n_of_bins&
            & +2*settings%writeBUFRsettings%n_of_adv_vecs&
            & +(60+12+48+80+18   +1)&
            &)*conradPol%polar%slices(1)%n_of_rays
    endif

    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               & "settings%writeBUFRsettings%jwork: ", &
               &settings%writeBUFRsettings%jwork

    if (.not.allocated(valuesw)) then
       allocate(valuesw(settings%writeBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cmverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"conradPol%radarinfo%sitename: ",&
         &trim(conradPol%radarinfo%sitename)

    ! Loop through all slices (elevations):
    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Looping elevations (slices): ",&
         &conradPol%polar%n_of_slices

    do ielev=1,conradPol%polar%n_of_slices

       ! Convert conrad types to values array
       !call conrad2mfbufrvalues(&
       call conrad2MFBUFRvalues(&
            &conradPol,ielev,valuesw,kel,&
            &nAdvectionVectors=&
            &  settings%writeBUFRsettings%n_of_adv_vecs,&
            &status=iret,alphahack=alphahack)
       if(iret /= STATUSOK) then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          status = iret
          return
       endif
       
       if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
            &"alphahack=",alphahack

       ! Write values array to BUFR file
       !! @warning assuming constant sizes (n_of_bins,n_of_rays) for
       !! all elevations
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling values2bufr n_of_bins,n_of_rays:", &
            &conradPol%polar%slices(1)%n_of_bins,&
            &conradPol%polar%slices(1)%n_of_rays
       
       call values2bufr(values=valuesw,kel=kel,&
            &originatingCenter=settings%writeBUFRsettings%originatingCenter,&
            &subsets=conradPol%polar%slices(1)%n_of_rays,&
            &veclength=conradPol%polar%slices(1)%n_of_bins,&
            &nAdvectionVectors=settings%writeBUFRsettings%n_of_adv_vecs,&
            &bfrstatus=iret,alphahack=alphahack)
       if(iret/=0)then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error in values2bufr."
          status = ERRWRITEERROR
          return
       endif
    enddo!ielev
    
    ! Deallocate values:
    if(allocated(valuesw)) deallocate(valuesw)
    status = STATUSOK
  end subroutine MFBUFRWritePolarAllElevs
  
  !> 
  !! Internal
  !! @param conradPolComb conrad polar combined product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradWriteAllElevs
  !<
  subroutine MFBUFRWritePolarCombAllElevs(f,conradPolComb,status)
    use parkind, only:JPRB
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    !> conrad polar combined product
    type(conrad_polar_comb_meta),intent(in) ::conradPolComb
    integer,intent(out)::status !< status

    character(LEN=30) ::subname='MFBUFRWritePolarCombAllElevs'
    integer ::ielev             !<elevation loop counter
    integer ::kel               !<values in each subset (stride)
    integer ::iret
  
    real(kind=JPRB)::alphahack = 0 !< hack for high-precision alpha

    !> Work array for MFBUFR read
    real(KIND=JPRB),allocatable  ::valuesw(:) 

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Allocate work array:
    if(settings%writeBUFRsettings%jwork == imiss) then
       
       ! Sanitycheck:
       if(settings%writeBUFRsettings%n_of_adv_vecs < 0)then
          if(cmverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Negative value for advection values. ",&
               &"Cannot calculate jwork. Aborting."
          status = ERRNEGATIVESIZE
          return
       endif

       !! Calculate appropriate jwork size: We have n_of_rays subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! The advection vectors contains two elements for each subset.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%writeBUFRsettings%jwork = &
            &(3*conradPolComb%polar_z%slices(1)%n_of_bins&
            & +2*settings%writeBUFRsettings%n_of_adv_vecs&
            & +(60+12+48+80+18   +1)&
            &)*conradPolComb%polar_z%slices(1)%n_of_rays
    endif

    if (.not.allocated(valuesw)) then
       allocate(valuesw(settings%writeBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cmverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%writeBUFRsettings%jwork=",&
               &settings%writeBUFRsettings%jwork
       endif
    endif

    if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"conradPolComb%radarinfo%sitename: ",&
         &trim(conradPolComb%radarinfo%sitename)

    ! Loop through all slices (elevations):
    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"Looping elevations (slices): ",&
         &conradPolComb%polar_z%n_of_slices

    do ielev=1,conradPolComb%polar_z%n_of_slices

       ! Convert conrad types to values array
       !call conrad2mfbufrvalues(&
       call conrad2MFBUFRvalues(&
            &conradPolComb,ielev,valuesw,kel,&
            &nAdvectionVectors=&
            &  settings%writeBUFRsettings%n_of_adv_vecs,&
            &status=iret,alphahack=alphahack)
       if(iret /= STATUSOK) then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          status = iret
          return
       endif
       
       ! Write values array to BUFR file
       !! @warning assuming constant sizes (n_of_bins,n_of_rays) for
       !! all elevations
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling values2bufr n_of_bins,n_of_rays:", &
            &conradPolComb%polar_z%slices(1)%n_of_bins,&
            &conradPolComb%polar_z%slices(1)%n_of_rays
       
       call values2bufr(values=valuesw,kel=kel,&
            &originatingCenter=settings%writeBUFRsettings%originatingCenter,&
            &subsets=conradPolComb%polar_z%slices(1)%n_of_rays,&
            &veclength=conradPolComb%polar_z%slices(1)%n_of_bins,&
            &nAdvectionVectors=settings%writeBUFRsettings%n_of_adv_vecs,&
            &bfrstatus=iret,alphahack=alphahack)
       if(iret/=0)then
          if(cmverbosity>=ERROR) write(CERR,*) modname,subname,&
               &" Error in values2bufr."
          status = ERRWRITEERROR
          return
       endif
    enddo!ielev
    
    ! Deallocate values:
    if(allocated(valuesw)) deallocate(valuesw)
  end subroutine MFBUFRWritePolarCombAllElevs

  ! -------------------
  ! Meteo-France BUFR Read routines
  ! -------------------

  !> 
  !! Internal
  !! @param filename filename
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine MFBUFROpenRead(f,filename,status)
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    character(len=255),intent(in)::filename !< filename
    integer,intent(out)::status             !< status

    character(LEN=16) ::subname='MFBUFROpenRead' !< name
    integer::iret                                !< return value

    status = STATUSOK

    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    ! Open file for writing
    call iomfbufrOpenRead(filename,iret)
    if (iret /= 0) then
       if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Opening failed on ",trim(filename)
       status = ERROPENERROR
       return
    endif
  end subroutine MFBUFROpenRead

  !> 
  !! Internal
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine MFBUFRCloseRead(f,status)
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    integer,intent(out)::status   !< status
    character(LEN=16) ::subname='MFBUFRCloseRead' !< name

    integer::iret               !<status code

    if(cmverbosity>=INFO)write(COUT,*) modname,subname, "Closing"
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    call iomfbufrCloseRead(iret)
    status = iret
    
  end subroutine MFBUFRCloseRead

  !> 
  !! Internal
  !! @param conradZ conrad Cartesian dBZ product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !! @see conradReadAllElevations
  !<
  subroutine MFBUFRReadCartAllElevs(f,conradZ,status)
    use parkind, only:JPRB
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    !> conrad Cartesian reflectivity product 
    type(conrad_cartesian_meta),intent(inout) ::conradZ
    integer,intent(out)::status !< status

    character(LEN=24) ::subname="MFBUFRReadCartAllElevs"
    integer ::iret
    integer ::maxSlices         !< elevations in MFBUFR file

    integer ::tabVer            !< Meteo-France table version
    integer ::origCenter        !< BUFR originating center
    integer ::kel               !< stride of subsets in values
    integer ::ielev             !< elevation counter
    integer ::allocsize         !< allocation size
    real(KIND=JPRB),allocatable  ::valuesr(:) !< work array

    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname, "Start subroutine"
    if(.false.)write(COUT,*) f%ident !avoid compiler warning

    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         & "Allocating arrays..."
    ! Allocate work array:
    if(settings%readBUFRsettings%jwork == imiss) then
       ! Sanitycheck:
       if(settings%readBUFRsettings%n_of_adv_vecs < 0)then
          settings%readBUFRsettings%n_of_adv_vecs = max_adv_vecs
       endif
       !! Calculate appropriate jwork size: We have y_size subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! The advection vectors contains two elements for each subset.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%readBUFRsettings%jwork = &
            &(3*max_x_size&
            & +2*settings%readBUFRsettings%n_of_adv_vecs&
            & +(60+12+48+80+18   +1)&
            &)*max_y_size
    endif

    if (.not.allocated(valuesr)) then

       allocate(valuesr(settings%readBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%readBUFRsettings%jwork=",&
               &settings%readBUFRsettings%jwork
       endif
    endif

    ! @todo: determine number of slices from bufr somehow
    maxSlices=20
    !!call ensureAllocated(conradZ%cartesian%slices,maxSlices,iret)
    if (.not.allocated(conradZ%cartesian%slices)) then
       allocate(conradZ%cartesian%slices(maxSlices),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname, "Allocation error: ",&
               &"conradZ%cartesian%slices(maxSlices)",&
               &maxSlices,iret
          stop 1
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               & "Allocated: conradZ%cartesian%slices:",maxSlices
       endif
    endif

    if(cmverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Reading BUFR message(s)..."
    do ielev=1,maxSlices
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,"ielev=",ielev
       call bufr2values(valuesr,settings%readBUFRsettings%jwork,&
            &           kel,tabver,origCenter,iret)
       if(iret == -1) then ! EOF
          if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
               & "Last elevation in BUFR file: ", ielev-1
          exit !EOF
       endif
       if(iret /= 0) then
          if(cmverbosity>=ERROR)write(CERR,*) modname,subname,&
               &"Error returned from bufr2values: ",iret
          status = ERRREADERROR
          if(iret == -3) status = ERRBUFRARRAYTOOSMALL
          !if(iret == 61) status = ERRBUFRTABLESNOTAVAILABLE
          return
       endif

       !! Update n_of_adv_vecs to correct value:
       !!settings%readBUFRsettings%n_of_adv_vecs=nint(values(ioffset5)

       !@todo find a proper allocation size for the buffer
       allocsize=max_x_size*max_y_size

       if (.not.allocated(conradZ%cartesian%slices(ielev)%buffer)) then
          allocate(conradZ%cartesian%slices(ielev)%buffer(allocsize)&
               &,stat=iret)
          if(iret /= 0) then
             if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Allocation error (conradZ%cartesian%slices("&
                  &,ielev,")%buffer): ",iret
             return
          endif
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated conradZ%cartesian%slices(ielev)%buffer"&
               &,allocsize
       endif

       if (.not.allocated(conradZ%cartesian%slices(ielev)%flags)) then
          allocate(conradZ%cartesian%slices(ielev)%flags(allocsize)&
               &,stat=iret)
          if(iret /= 0) then
             if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Allocation error (conradZ%cartesian%slices("&
                  &,ielev,")%flags): ",iret
             return
          endif
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated conradZ%cartesian%slices(ielev)%flags"&
               &,allocsize

       endif

       ! Convert conrad types to values array
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling mfbufr2conrad..."
       call mfbufr2conrad(values=valuesr,kel=kel,tableVersion=tabver,originatingCenter=origCenter,ielev=ielev,&
            &conradZ=conradZ,status=iret)
       status = iret
       if(iret /= STATUSOK) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          return
       endif

    enddo

    ! The iterator (ielev) stops at n+1, thus:
    conradZ%cartesian%n_of_slices = ielev-1

    if(conradZ%cartesian%n_of_slices /= &
         & size(conradZ%cartesian%slices)) then
       if(cmverbosity>=WARN)write(COUT,*) modname,subname,&
            & "Warning: conradZ%cartesian%n_of_slices /= &
         & size(conradZ%cartesian%slices): ",&
         &conradZ%cartesian%n_of_slices,&
         &size(conradZ%cartesian%slices)
    endif

    ! Deallocate values:
    if(allocated(valuesr)) deallocate(valuesr)

  end subroutine MFBUFRReadCartAllElevs

  !> 
  !! Internal
  !<
  subroutine MFBUFRReadPolarAllElevs(f,conrad,status)
    use parkind, only:JPRB
    type(FORMAT_MFBUFR_T)::f      !< implicit routine selection
    type(conrad_polar_meta),intent(inout) ::conrad !< product
    integer,intent(out)::status                           !< status

    character(LEN=24) ::subname="MFBUFRReadPolarAllElevs"
    integer ::iret
    integer ::maxSlices         !< elevations in MFBUFR file

    integer ::tabVer            !< Meteo-France table version
    integer ::origCenter        !< BUFR originating center
    integer ::kel               !< stride of subsets in values
    integer ::ielev             !< elevation counter
    integer ::allocsize         !< allocation size
    real(KIND=JPRB),allocatable  ::valuesr(:) !< work array

    if(cmverbosity>=INFO)write(COUT,*)modname,subname,&
         &"Start subroutine: WARNING: EXPERIMENTAL CODE."
    if(.false.)write(COUT,*) f%ident !avoid compiler warning


    if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
         & "Allocating arrays..."
    ! Allocate work array:
    if(settings%readBUFRsettings%jwork == imiss) then
       ! Sanitycheck:
       if(settings%readBUFRsettings%n_of_adv_vecs < 0)then
          settings%readBUFRsettings%n_of_adv_vecs = max_adv_vecs
       endif
       !! Calculate appropriate jwork size: We have y_size subsets,
       !! each with three vectors of x_size length: Z, flag, Vr.
       !! The advection vectors contains two elements for each subset.
       !! Interestingly, the header info is repeated for each subset.
       !! The header size is about 60+12+48+80+18=218 in size:
       settings%readBUFRsettings%jwork = &
            &(3*max_x_size&
            & +2*settings%readBUFRsettings%n_of_adv_vecs&
            & +(60+12+48+80+18   +1)&
            &)*max_y_size
    endif

    if (.not.allocated(valuesr)) then

       allocate(valuesr(settings%readBUFRsettings%jwork),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (values): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated work array values: ",&
               &"settings%readBUFRsettings%jwork=",&
               &settings%readBUFRsettings%jwork
       endif
    endif

    ! @todo: determine number of slices from bufr somehow
    maxSlices=20
    !!call ensureAllocated(conrad%cartesian%slices,maxSlices,iret)
    if (.not.allocated(conrad%polar%slices)) then
       allocate(conrad%polar%slices(maxSlices),stat=iret)
       if(iret /= 0) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname, "Allocation error: ",&
               &"conrad%polar%slices(maxSlices)",&
               &maxSlices,iret
          stop 1
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               & "Allocated: conrad%polar%slices:",maxSlices
       endif
    endif

    if(cmverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Reading BUFR message(s)..."
    do ielev=1,maxSlices
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,"ielev=",ielev
       call bufr2values(valuesr,settings%readBUFRsettings%jwork,&
            &           kel,tabver,origCenter,iret)
       if(iret == -1) then ! EOF
          if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
               & "Last elevation in BUFR file: ", ielev-1
          exit !EOF
       endif
       if(iret /= 0) then
          if(cmverbosity>=ERROR)write(CERR,*) modname,subname,&
               &"Error returned from bufr2values: ",iret
          status = ERRREADERROR
          if(iret == -3) status = ERRBUFRARRAYTOOSMALL
          !if(iret == 61) status = ERRBUFRTABLESNOTAVAILABLE
          return
       endif

       !! Update n_of_adv_vecs to correct value:
       !!settings%readBUFRsettings%n_of_adv_vecs=nint(values(ioffset5)

       !@todo find a proper allocation size for the buffer
       allocsize=max_x_size*max_y_size

       if (.not.allocated(conrad%polar%slices(ielev)%buffer)) then
          allocate(conrad%polar%slices(ielev)%buffer(allocsize)&
               &,stat=iret)
          if(iret /= 0) then
             if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Allocation error (conrad%polar%slices("&
                  &,ielev,")%buffer): ",iret
             return
          endif
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated conrad%polar%slices(ielev)%buffer"&
               &,allocsize
       endif

       if (.not.allocated(conrad%polar%slices(ielev)%flags)) then
          allocate(conrad%polar%slices(ielev)%flags(allocsize)&
               &,stat=iret)
          if(iret /= 0) then
             if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Allocation error (conrad%polar%slices("&
                  &,ielev,")%flags): ",iret
             return
          endif
       else
          if(cmverbosity>=INFO2)write(COUT,*) modname,subname,&
               &"Allocated conrad%polar%slices(ielev)%flags"&
               &,allocsize
       endif

       ! Convert conrad types to values array
       if(cmverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Calling  mfbufr2conrad..."
       call mfbufr2conrad(values=valuesr,kel=kel,tableVersion=tabver,originatingCenter=origCenter,ielev=ielev,&
            &conradZ=conrad,status=iret)
       status = iret
       if(iret /= STATUSOK) then
          if(cmverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", trim(getStatusMsg(iret))
          return
       endif

    enddo

    ! The iterator (ielev) stops at n+1, thus:
    conrad%polar%n_of_slices = ielev-1

    if(conrad%polar%n_of_slices /= &
         & size(conrad%polar%slices)) then
       if(cmverbosity>=WARN)write(COUT,*) modname,subname,&
            & "Warning: conrad%polar%n_of_slices /= &
         & size(conrad%polar%slices): ",&
         &conrad%polar%n_of_slices,&
         &size(conrad%polar%slices)
    endif

    ! Deallocate values:
    if(allocated(valuesr)) deallocate(valuesr)

  end subroutine MFBUFRReadPolarAllElevs

end module conrad_mfbufr
