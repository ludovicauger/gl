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
!! @file conrad_sanitychecks.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Sep 22 20:56:14 2011
!! 
!! @brief File containing routines to do sanity checks of the conrad
!! products.
!! 
!! 
!<

!>
!! @brief Routines to do sanity checks of the conrad
!! products.
!! 
!! @verbatim
!! Changelog
!! 2012-02-14 Use CONRAD_DATATYPE_DBZ and CONRAD_DATATYPE_VR instead
!!            of 'dbz' and 'vr' (MartinG)
!! @endverbatim
!!
!<
module conrad_sanitychecks
  use conrad_types
  use conrad_statuscodes
  use conrad_constants,only:CONRAD_DATATYPE_DBZ,CONRAD_DATATYPE_VR
  use conrad_vars,only:COUT,CERR
  implicit none
  private
  public::productSanityCheck,conradSliceSanityCheck
  public::conradNotImplemented

  character(LEN=20),private::modname='CONRAD_SANITYCHECKS' !< module name
  integer,public::cscverbosity = INFO !< verbose output (set outside)

  !> 
  !! Sanity checks
  !<
  interface productSanityCheck
     module procedure productCartSanityCheck,&
          &productPolarSanityCheck,productPolarCombSanityCheck
  end interface

  interface conradSliceSanityCheck
     module procedure doConradCartSanityCheck,&
          & doConradPolarSanityCheck,doConradPolarCombSanityCheck,&
          & doConradCartCombSanityCheck
  end interface

contains


  !> 
  !! Sanity check for conrad Cartesian product
  !! @param conrad_cartesian conrad Cartesian product
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine productCartSanityCheck(conrad_cartesian,status)
    implicit none
    type(conrad_cartesian_meta),intent(in)::conrad_cartesian
    integer,intent(out)::status

    character(LEN=24) ::subname='productCartSanityCheck'    
    integer::islice

    if(cscverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Sanity check..."

    if (.not.allocated(conrad_cartesian%cartesian%slices))then
       write(CERR,*) modname,subname,&
            &"Error: Not allocated: conrad_cartesian%cartesian%slices"
       status = ERRNOTALLOCATED
       return
    endif

    if(conrad_cartesian%cartesian%n_of_slices <= 0) then
       write(CERR,*) modname,subname,&
            &"Error: conrad_cartesian%cartesian%n_of_slices <= 0"
       status = ERREMPTYPRODUCT
       return
    endif

    if (conrad_cartesian%cartesian%n_of_slices >&
         & size(conrad_cartesian%cartesian%slices)) then
       write(CERR,*) modname,subname,&
            & "Error: conrad_cartesian%cartesian%n_of_slices >&
            & size(conrad_cartesian%cartesian%slices)"
       status = ERRTYPEINCONSISTENCY
       return
    endif

    do islice=1,conrad_cartesian%cartesian%n_of_slices
       if (.not.allocated(conrad_cartesian%cartesian%slices(islice)%buffer))then
          write(CERR,*) modname,subname,&
               &"Error: conrad_cartesian%cartesian%slices(",&
               &islice,")%buffer not allocated."
          status = ERREMPTYPRODUCT
          return
       endif

       ! Make sure the datatype is set.
       select case (&
            &conrad_cartesian%cartesian%slices(islice)%datatype)
       case(CONRAD_DATATYPE_DBZ) 
          status = STATUSOK
       case(CONRAD_DATATYPE_VR) 
          status = STATUSOK
       case default
          write(CERR,*) modname,subname, "Unknown datatype: ",&
               &trim(conrad_cartesian%cartesian%slices(islice)%datatype)
          status = ERRDATATYPENOTSET
          write(CERR,*) modname,subname, trim(getStatusMsg(status))
          return
       endselect

       if(conrad_cartesian%cartesian%slices(islice)%pix_obs_min&
            & == imiss .or. &
            &conrad_cartesian%cartesian%slices(islice)%pix_obs_max&
            & == imiss) then
          write(CERR,*) modname,subname,"Missing &
               &conrad_cartesian%cartesian%slices(islice)%pix_obs_min&
               & and/or &
               &conrad_cartesian%cartesian%slices(islice)%pix_obs_max&
               &. &
               & Tip: Valid range is from CONRAD_OBS_N_MIN (=",&
               &CONRAD_OBS_N_MIN,") to CONRAD_OBS_N_MAX (=",&
               &CONRAD_OBS_N_MAX,").&
               & Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
       if(conrad_cartesian%cartesian%slices(islice)%pix_obs_min&
            & < CONRAD_OBS_N_MIN) then
          write(CERR,*) modname,subname,&
               & "pix_obs_min < CONRAD_OBS_N_MIN. Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
       if(conrad_cartesian%cartesian%slices(islice)%pix_obs_max&
            & > CONRAD_OBS_N_MAX) then
          write(CERR,*) modname,subname,&
               & "pix_obs_max > CONRAD_OBS_N_MAX. Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif


    enddo

    status = STATUSOK
    return
  end subroutine productCartSanityCheck

  !> 
  !! Sanity check for conrad polar product
  !! @param conrad_polar 
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine productPolarSanityCheck(conrad_polar,status)
    implicit none
    type(conrad_polar_meta),intent(in)::conrad_polar
    integer,intent(out)::status

    character(LEN=24) ::subname='productPolarSanityCheck'    
    integer::islice

    if(cscverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Sanity check..."

    if (.not.allocated(conrad_polar%polar%slices))then
       write(CERR,*) modname,subname,&
            &"Error: conrad_polar%polar%slices not allocated."
       status = ERRNOTALLOCATED
       return
    endif

    if(conrad_polar%polar%n_of_slices <= 0) then
       write(CERR,*) modname,subname,&
            &"Error: conrad_polar%polar%n_of_slices <= 0"
       status = ERREMPTYPRODUCT
       return
    endif

    if (conrad_polar%polar%n_of_slices >&
         & size(conrad_polar%polar%slices)) then
       write(CERR,*) modname,subname,&
            & "Error: conrad_polar%polar%n_of_slices >&
            & size(conrad_polar%polar%slices)"
       status = ERRTYPEINCONSISTENCY
       return
    endif

    do islice=1,conrad_polar%polar%n_of_slices
       if (.not.allocated(conrad_polar%polar%slices(islice)%buffer))then
          write(CERR,*) modname,subname,&
               &"Error: conrad_polar%polar%slices(",&
               &islice,")%buffer not allocated."
          status = ERREMPTYPRODUCT
          return
       endif

       ! Make sure the datatype is set
       select case (&
            &conrad_polar%polar%slices(islice)%datatype)
       case(CONRAD_DATATYPE_DBZ)
          status = STATUSOK
       case(CONRAD_DATATYPE_VR)
          status = STATUSOK
       case default
          write(CERR,*) modname,subname, "Unknown datatype: ",&
               &trim(conrad_polar%polar%slices(islice)%datatype)
          status = ERRDATATYPENOTSET
          return
       endselect

       if(conrad_polar%polar%slices(islice)%pix_obs_min&
            & == imiss .or. &
            &conrad_polar%polar%slices(islice)%pix_obs_max&
            & == imiss) then
          write(CERR,*) modname,subname,"Missing &
               &conrad_polar%polar%slices(islice)%pix_obs_min&
               & and/or &
               &conrad_polar%polar%slices(islice)%pix_obs_max&
               &. &
               & Tip: Valid range is from CONRAD_OBS_N_MIN (=",&
               &CONRAD_OBS_N_MIN,") to CONRAD_OBS_N_MAX (=",&
               &CONRAD_OBS_N_MAX,").&
               & Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif

       if(conrad_polar%polar%slices(islice)%pix_obs_min&
            & < CONRAD_OBS_N_MIN) then
          write(CERR,*) modname,subname,&
               & "pix_obs_min < CONRAD_OBS_N_MIN. Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
       if(conrad_polar%polar%slices(islice)%pix_obs_max&
            & > CONRAD_OBS_N_MAX) then
          write(CERR,*) modname,subname,&
               & "pix_obs_max > CONRAD_OBS_N_MAX. Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
    enddo

    status = STATUSOK
    return
  end subroutine productPolarSanityCheck

  !> 
  !! Sanity check for conrad polar combined product
  !! @param conrad_polar_comb
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine productPolarCombSanityCheck(conrad_polar_comb,status)
    implicit none
    type(conrad_polar_comb_meta),intent(in)::conrad_polar_comb
    integer,intent(out)::status
    character(LEN=30) ::subname='productPolarCombSanityCheck'    
    integer::islice

    if(cscverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Sanity check..."

    write(CERR,*) modname,subname,&
         &"WARNING: Sanity check not fully implemented.",&
         &conrad_polar_comb%radarinfo%wmoid
    
    if(conrad_polar_comb%polar_vr%n_of_slices /= &
         &conrad_polar_comb%polar_z%n_of_slices)then
       write(CERR,*) modname,subname,&
            &"conrad_polar_comb%polar_vr%n_of_slices /= &
            &conrad_polar_comb%polar_z%n_of_slices. Aborting."
       status = ERRLAYOUTINCONSISTENCY
       return
    endif
    
    do islice=1,conrad_polar_comb%polar_vr%n_of_slices
       if (.not.allocated(conrad_polar_comb%polar_z%slices(islice)%buffer))then
          write(CERR,*) modname,subname,&
               &"Error: conrad_polar_comb%polar_z%slices(",&
               &islice,")%buffer not allocated."
          status = ERREMPTYPRODUCT
          return
       endif
       if (.not.allocated(conrad_polar_comb%polar_vr%slices(islice)%buffer))then
          write(CERR,*) modname,subname,&
               &"Error: conrad_polar_comb%polar_vr%slices(",&
               &islice,")%buffer not allocated."
          status = ERREMPTYPRODUCT
          return
       endif

       if(conrad_polar_comb%polar_z%slices(islice)%pix_obs_min&
            & == imiss .or. &
            &conrad_polar_comb%polar_z%slices(islice)%pix_obs_max&
            & == imiss .or. &
            &conrad_polar_comb%polar_vr%slices(islice)%pix_obs_min&
            & == imiss .or. &
            &conrad_polar_comb%polar_vr%slices(islice)%pix_obs_max&
            & == imiss) then
          write(CERR,*) modname,subname,"Missing &
               &conrad_comb%polar_{z,vr}%slices(islice)%pix_obs_{min,max}&
               &. &
               & Tip: Valid range is from CONRAD_OBS_N_MIN (=",&
               &CONRAD_OBS_N_MIN,") to CONRAD_OBS_N_MAX (=",&
               &CONRAD_OBS_N_MAX,").&
               & Aborting."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
    enddo

    status = STATUSOK
    return
  end subroutine productPolarCombSanityCheck


  ! ------------------------------------------------------------------
  ! 1.3 CONRAD sanity checks
  ! ------------------------------------------------------------------

  !> 
  !! Sanity check for the conrad polar product. 
  !! @param conrad conrad type
  !! @param ielev Elevation number/slice array index
  !! @param status return code
  !! 
  !! @return 
  !<
  subroutine doConradPolarSanityCheck(conrad,ielev,status)
    type(conrad_polar_meta),intent(in)::conrad
    integer,intent(in)::ielev   !< elevation number for loop
    integer,intent(out)::status !< conrad status

    character(len=22)::subname ="PolarSanityCheck"

    status=STATUSOK     ! negative values corresponds to warnings count

    ! @TODO: Check if the conrad product is set

    !if (conrad_Z%radarinfo%wavelength <= 0.) then
    !   write(COUT,*) modname,subname, &
    !        &"WARNING: conrad_Z%radarinfo%wavelength <= 0."
    !   ! @note wavelength to frequency taken care of in
    !   !  conrad2mfbufr
    !   iret=iret+1
    !endif

    ! Compare current elev with first elev:
    if (ielev /= 1) then
       if (conrad%polar%slices(ielev)%n_of_rays /=&
            &conrad%polar%slices(1)%n_of_rays) then
          if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", "Differing n_of_rays in dataset",&
               &"conrad%polar%slices(1)%n_of_rays",&
               &conrad%polar%slices(1)%n_of_rays,&
               &"conrad%polar%slices(",ielev,")%n_of_rays=",&
               &conrad%polar%slices(ielev)%n_of_rays
          status=ERRLAYOUTINCONSISTENCY
          return
       endif
       if (conrad%polar%slices(ielev)%n_of_bins /=&
            &conrad%polar%slices(1)%n_of_bins) then
          if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", "Differing n_of_bins in dataset",&
               &"conrad%polar%slices(1)%n_of_bins=",&
               &conrad%polar%slices(1)%n_of_bins,&
               &"conrad%polar%slices(",ielev,")%n_of_bins=",&
               &conrad%polar%slices(ielev)%n_of_bins
          status=ERRLAYOUTINCONSISTENCY
          return
       endif
    endif

    if (conrad%radarinfo%base_alt <= 0.) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad_Z%radarinfo%base_alt <= 0."
       status=ERRSANITYCHECK
       return
    endif

    if (conrad%product_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad_Z%product_epoch <= 0"
       status=ERRSANITYCHECK
    endif

    if(conrad%polar%n_of_slices /= &
         & size(conrad%polar%slices)) then
       if(cscverbosity>=DEBUG)write(COUT,*) modname,subname,&
            &"Warning: ", "n_of_slices /= size(slices): ",&
            &conrad%polar%n_of_slices, "/=",&
            &size(conrad%polar%slices)
    endif

    ! There might be more slices allocated than those actually in use:
    !do ielev=1,size(conrad%polar%slices)
    !do i=1,conrad%polar%n_of_slices
    if (conrad%polar%slices(ielev)%start_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad%polar%slices(ielev)%start_epoch <= 0"
       status=ERRSANITYCHECK
       return
    endif
    if (conrad%polar%slices(ielev)%end_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad%polar%slices(ielev)%end_epoch <= 0"
       status=ERRSANITYCHECK
       return
    endif
    !enddo
    
    return
  end subroutine doConradPolarSanityCheck


  subroutine doConradCartCombSanityCheck(conrad,ielev,status)
    type(conrad_cartesian_comb_meta),intent(in)::conrad
    integer,intent(in)::ielev   !< elevation number for loop
    integer,intent(out)::status !< conrad status

    character(len=22)::subname ="CartCombSanityCheck"
    write(CERR,*) modname,subname,&
         & "Not implemented",ielev,conrad%radarinfo%wmoid

    status=ERRNOTIMPLEMENTED
    return
  end subroutine doConradCartCombSanityCheck


  !> 
  !! Sanity check for the conrad polar product. 
  !! @param conrad conrad type
  !! @param ielev Elevation number/slice array index
  !! @param status return code
  !! 
  !! @return 
  !<
  subroutine doConradPolarCombSanityCheck(conrad,ielev,status)
    type(conrad_polar_comb_meta),intent(in)::conrad
    integer,intent(in)::ielev   !< elevation number for loop
    integer,intent(out)::status !< conrad status

    character(len=22)::subname ="PolarCombSanityCheck"

    status=STATUSOK

    if(cscverbosity>=DEBUG) then
       write(COUT,*) modname,subname,"dbg",&
            &(/&
            &conrad%polar_z%slices(ielev)%elevation_angle&
            & ==conrad%polar_vr%slices(ielev)%elevation_angle,&
            &conrad%polar_z%slices(ielev)%n_of_bins        &
            & ==conrad%polar_vr%slices(ielev)%n_of_bins        ,&
            &conrad%polar_z%slices(ielev)%n_of_rays       &
            & ==conrad%polar_vr%slices(ielev)%n_of_rays        ,&
            &conrad%polar_z%slices(ielev)%rangestep       &
            & ==conrad%polar_vr%slices(ielev)%rangestep        ,&
            &conrad%polar_z%slices(ielev)%anglestep       &
            & ==conrad%polar_vr%slices(ielev)%anglestep        ,&
            &conrad%polar_z%slices(ielev)%start_epoch     &
            & ==conrad%polar_vr%slices(ielev)%start_epoch     ,&
            &conrad%polar_z%slices(ielev)%end_epoch          &
            & ==conrad%polar_vr%slices(ielev)%end_epoch/)

       write(COUT,*) modname,subname,"dbg",&
            &(/&
            &conrad%polar_z%slices(ielev)%beamwidth          &
            & ==conrad%polar_vr%slices(ielev)%beamwidth       ,&
            &conrad%polar_z%slices(ielev)%mean_freq          &
            & ==conrad%polar_vr%slices(ielev)%mean_freq       ,&
            &conrad%polar_z%slices(ielev)%zr_a               &
            & ==conrad%polar_vr%slices(ielev)%zr_a            ,&
            &conrad%polar_z%slices(ielev)%zr_b               &
            & ==conrad%polar_vr%slices(ielev)%zr_b            ,&
            &conrad%polar_z%slices(ielev)%is_doppler_mode    &
            & ==conrad%polar_vr%slices(ielev)%is_doppler_mode ,&
            &conrad%polar_z%slices(ielev)%radar_constant     &
            & ==conrad%polar_vr%slices(ielev)%radar_constant  ,&
            &conrad%polar_z%slices(ielev)%radar_sensibility  &
            & ==conrad%polar_vr%slices(ielev)%radar_sensibility/)
    endif

    ! Statement split in two to avoid more than 39 continuation marks
    ! ("&"), which is not supported by all compilers:
    if(.not.all((/&
         &conrad%polar_z%slices(ielev)%elevation_angle  &
         & ==conrad%polar_vr%slices(ielev)%elevation_angle  ,&
         &conrad%polar_z%slices(ielev)%n_of_bins        &
         & ==conrad%polar_vr%slices(ielev)%n_of_bins        ,&
         &conrad%polar_z%slices(ielev)%n_of_rays       &
         & ==conrad%polar_vr%slices(ielev)%n_of_rays        ,&
         &conrad%polar_z%slices(ielev)%rangestep       &
         & ==conrad%polar_vr%slices(ielev)%rangestep        ,&
         &conrad%polar_z%slices(ielev)%anglestep       &
         & ==conrad%polar_vr%slices(ielev)%anglestep        ,&
         &conrad%polar_z%slices(ielev)%start_epoch     &
         & ==conrad%polar_vr%slices(ielev)%start_epoch     ,&
         &conrad%polar_z%slices(ielev)%end_epoch          &
         & ==conrad%polar_vr%slices(ielev)%end_epoch/)))then
       if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: Inconsistency between dbz and vr product detected&
            &. Cannot proceed."
       status=ERRSANITYCHECK
    elseif(.not.all((/&
         &conrad%polar_z%slices(ielev)%beamwidth          &
         & ==conrad%polar_vr%slices(ielev)%beamwidth       ,&
         &conrad%polar_z%slices(ielev)%mean_freq          &
         & ==conrad%polar_vr%slices(ielev)%mean_freq       ,&
         &conrad%polar_z%slices(ielev)%zr_a               &
         & ==conrad%polar_vr%slices(ielev)%zr_a            ,&
         &conrad%polar_z%slices(ielev)%zr_b               &
         & ==conrad%polar_vr%slices(ielev)%zr_b            ,&
         &conrad%polar_z%slices(ielev)%is_doppler_mode    &
         & ==conrad%polar_vr%slices(ielev)%is_doppler_mode ,&
         &conrad%polar_z%slices(ielev)%radar_constant     &
         & ==conrad%polar_vr%slices(ielev)%radar_constant  ,&
         &conrad%polar_z%slices(ielev)%radar_sensibility  &
         & ==conrad%polar_vr%slices(ielev)%radar_sensibility/)))then
       if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: Inconsistency between dbz and vr product detected&
            &. Cannot proceed."
       status=ERRSANITYCHECK
    endif
    
    return
  end subroutine doConradPolarCombSanityCheck

  !> 
  !! Sanity check for the conrad cartesian product. 
  !! @param conrad conrad type
  !! @param ielev Elevation number/slice array index
  !! @param status return code
  !! 
  !! @return 
  !! @sa doConradPolarSanityCheck
  !<
  subroutine doConradCartSanityCheck(conrad,ielev,status)
    type(conrad_cartesian_meta),intent(in)::conrad
    integer,intent(in)::ielev   !< elevation number for loop
    integer,intent(out)::status !< conrad status 

    character(len=22)::subname ="CartesianSanityCheck"

    status=STATUSOK     ! negative values corresponds to warnings count

    ! @TODO Check if the conrad product is set

    !if (conrad_Z%radarinfo%wavelength <= 0.) then
    !   write(COUT,*) modname,subname, &
    !        &"WARNING: conrad_Z%radarinfo%wavelength <= 0."
    !   ! @note wavelength to frequency taken care of in
    !   !  conrad2mfbufr
    !   iret=iret+1
    !endif

    ! Compare current elev with first elev:
    if (ielev /= 1) then
       if (conrad%cartesian%slices(ielev)%y_size /=&
            &conrad%cartesian%slices(1)%y_size) then
          if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", "Differing y_size in dataset",&
               &"conrad%cartesian%slices(1)%y_size=",&
               &conrad%cartesian%slices(1)%y_size,&
               &"conrad%cartesian%slices(",ielev,")%y_size=",&
               &conrad%cartesian%slices(ielev)%y_size
          status=ERRLAYOUTINCONSISTENCY
          return
       endif
       if (conrad%cartesian%slices(ielev)%x_size /=&
            &conrad%cartesian%slices(1)%x_size) then
          if(cscverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &" Error: ", "Differing x_size in dataset",&
               &"conrad%cartesian%slices(1)%x_size=",&
               &conrad%cartesian%slices(1)%x_size,&
               &"conrad%cartesian%slices(",ielev,")%x_size=",&
               &conrad%cartesian%slices(ielev)%x_size
          status=ERRLAYOUTINCONSISTENCY
          return
       endif
    endif

    if (conrad%radarinfo%base_alt <= 0.) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad_Z%radarinfo%base_alt <= 0."
       status=ERRSANITYCHECK
       return
    endif

    if (conrad%product_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad_Z%product_epoch <= 0"
       status=ERRSANITYCHECK
    endif
    
    if(conrad%cartesian%n_of_slices /= &
         & size(conrad%cartesian%slices)) then
       if(cscverbosity>=DEBUG)write(CERR,*) modname,subname,&
            &"Warning: ", "n_of_slices /= size(slices): ",&
            &conrad%cartesian%n_of_slices, "/=",&
            &size(conrad%cartesian%slices)
    endif
    
    ! There might be more slices allocated than those actually in use:
    !do ielev=1,size(conrad%cartesian%slices)
    !do i=1,conrad%cartesian%n_of_slices
    if (conrad%cartesian%slices(ielev)%start_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad%cartesian%slices(ielev)%start_epoch <= 0"
       status=ERRSANITYCHECK
       return
    endif
    if (conrad%cartesian%slices(ielev)%end_epoch <= 0) then
       write(CERR,*) modname,subname, &
            &"WARNING: conrad%cartesian%slices(ielev)%end_epoch <= 0"
       status=ERRSANITYCHECK
       return
    endif
    !enddo
    
    if(conrad%cartesian%slices(ielev)%x_pix_size /=&
         & conrad%cartesian%slices(ielev)%y_pix_size) then
       if(cscverbosity>=CRITICAL) write(CERR,*)modname,subname,&
            &"Differing x and y pixel sizes:",&
            &conrad%cartesian%slices(ielev)%x_pix_size,&
            &conrad%cartesian%slices(ielev)%y_pix_size,&
            &". Aborting."
       status=ERRLAYOUTINCONSISTENCY
       return
    endif
    return
  end subroutine doConradCartSanityCheck

  !> 
  !! Default routine for not implemented bits.
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<
  subroutine conradNotImplemented(modname,subname,status)
    character(len=*)::modname
    character(len=*)::subname
    integer,optional,intent(out)::status

    write(CERR,*) modname,subname,&
         & "ERROR: subroutine not implemented."
       if(present(status)) then
          status = ERRNOTIMPLEMENTED
          return
       else
          stop 1
       endif
  end subroutine conradNotImplemented


end module conrad_sanitychecks
