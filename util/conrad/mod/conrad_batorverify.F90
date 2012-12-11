!>
!! @file conrad_batorverify.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue Apr 12 17:55:47 2011
!! 
!! @brief File containing routine(s) to verify that a given conrad
!! product is suitable for BATOR.
!! 
!! 
!<

!>
!! @brief This module contains routine(s) to verify that a given conrad
!! product is suitable for BATOR.
!! 
!! 
!<
module conrad_batorverify
  use conrad_types
  use conrad_statuscodes
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 
  use conrad_vars,only:COUT,CERR
  use parkind,only:RABSI

  implicit none
  private
  public::conradBatorVerify

  integer,public::cbvverbosity = INFO !< verbose output (set outside)

  character(len=20)::modname = 'BATORVERIFY' !< module name
  !>
  !! Interface. Inspect conrad product, and verify that it is
  !! suitable for BATOR. Return value accordingly
  !! 
  !<
  interface conradBatorVerify
     module procedure conradBatorVerifyCart
  end interface

contains

  !> @todo Document this file, add check for beamwidth (must be set).
  !! 
  !! @param conrad 
  !! @param fix 
  !! @param status 
  !! 
  !! @return 
  !<
  subroutine conradBatorVerifyCart(conrad,fix,status)
    type(conrad_cartesian_meta),intent(inout)::conrad
    logical,optional,intent(in)  ::fix
    integer,intent(out),optional ::status !< return value

    type(conrad_flags)::flag
    logical::lfix
    logical::emptyFlags
    integer::iret
    integer::ielev
    integer::i
    character(len=20)::subname = "BATORVERIFYCART"

    
    lfix = .false.
    if(present(fix)) lfix=fix

    iret=STATUSOK

    do ielev=1,conrad%cartesian%n_of_slices
       if(conrad%cartesian%slices(ielev)%radar_sensibility &
            & ==RABSI) then
          if(cbvverbosity>=WARN) write(COUT,*) modname,subname,&
               &"radar_sensibility not set for elevation",ielev
          iret = ERRSANITYCHECK
       endif
       if(conrad%cartesian%slices(ielev)%radar_constant &
            & ==RABSI) then
          if(cbvverbosity>=WARN) write(COUT,*) modname,subname,&
               &"radar_constant not set for elevation",ielev
          iret = ERRSANITYCHECK
       endif


       if(conrad%cartesian%slices(ielev)%buffer_size&
            & /= conrad%cartesian%slices(ielev)%flags_size)then
          if(cbvverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Differing sizes for buffer and flags, for elevation",&
               &ielev
          iret=ERRLAYOUTINCONSISTENCY
          exit
       endif

       ! Check flag values, bator requires the value to be above 6 in
       ! order to take it into account
       do i=1,conrad%cartesian%slices(ielev)%buffer_size
          flag=conrad%cartesian%slices(ielev)%flags(i)

          !Classification
          if(   flag%is_drizzle    == CUNSET .and.&
               &flag%is_rain       == CUNSET .and.&
               &flag%is_largedrops == CUNSET .and.&
               &flag%is_rainhail   == CUNSET .and.&
               &flag%is_sleet      == CUNSET .and.&
               &flag%is_hail       == CUNSET .and.&
               &flag%is_drysnow    == CUNSET .and.&
               &flag%is_slush      == CUNSET .and.&
               &flag%is_crystals   == CUNSET)then
             !All is unset
             emptyFlags=.true.
             !! @todo: Check for dBZ value, and only set is_rain if
             !! value is above a certain level
             if(lfix) conrad%cartesian%slices(ielev)%flags(i)%is_rain &
                  &= CTRUE
          endif
          
          if(emptyFlags)then
             if(cbvverbosity>=WARN) write(COUT,*) modname,subname,&
                  &"There are empty flags for elevation",ielev
             iret = ERRSANITYCHECK
             if(lfix)then
                if(cbvverbosity>=WARN) write(COUT,*) modname,subname,&
                  &"Empty flags were set to RAIN for elevation",ielev
             endif
          endif
       enddo

    enddo

    if(present(status)) then
       status=iret
       return
    else
       stop 1
    endif
  end subroutine conradBatorVerifyCart

end module conrad_batorverify
