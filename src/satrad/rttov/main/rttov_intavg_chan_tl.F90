!
Subroutine rttov_intavg_chan_tl(  &
      & nchannels,    &! in 
      & sun,          &! in
      & inctop,       &! in
      & kni,          &! in
      & kno,          &! in 
      & nprofiles,    &! in
      & lprofiles,    &! in
      & ProfIn,       &! in
      & ProfOut,      &! in
      & ProfOut_tl,   &! in
      & OpdepIn,      &! in
      & OpdepIn_tl,   &! in
      & OpdepOut,     &! in
      & OpdepOut_tl,  &! inout
      & errorstatus)   ! inout
      
!-----------------------------------------------------------------------
! usage of arguments
!                set of optical depths
!                ---------------------------  
! nchannels,     number of channels this profile
! sun            solar switch by channel
! kni            number of source levs
! kno            number of target levs
! nprofiles      number of profiles
! lprofiles      channels -> profiles
! ProfIn         for source p-levs & addsolar
! ProfOut        for target p-levs
! ProfOut_tl     for target p-levs
! OpdepIn        direct for source
! OpdepIn_tl     source for interpolator
! OpdepOut       direct for target
! OpdepOut_tl    target for interpolator
! errorstatus    error flags
!
!--------------------------------------------------------------------------
! application within RTTOV (for NWP SAF)
!   - profiles on USER levels -> prediction of gas/atm opdeps on COEF levels
!   - gas/atm opdeps on COEF levels -> transmittances on USER levels for RTE
!---------------------------------------------------------------------------
!     History:
!
!     Version   Date      Comment
!     -------   ----      -------
!
!     1         12/2006   main code intavg restructured Peter Rayer
!
!     2         10/2007   Optimisation Deborah Salmond and Pascal Brunel
!
!     3         11/2007   Extrapolate optical depths near surface so as to
!                         replicate behaviour of rttov_transmit.F90 when 
!                         RTTOV levels are used throughout. - Alan Geer
!
!     4         01/2008   lgradp option for TL/AD for user pressure levels,
!                         Niels Bormann
!--------------------------------------------------------------------  
  ! imported type definitions:
   Use rttov_const, Only :   &
        & errorstatus_fatal, &
        & lgradp,            &
        & lbltop

  Use rttov_types, Only :&
       & profile_type   ,&
       & opdp_path_type

  Use parkind1, Only :jpim     ,jprb
  Use yomhook   ,Only :lhook,   dr_hook

      Implicit None

! --- Subroutine arguments

      Integer(Kind=jpim),    Intent(in)    :: nchannels        ! number of variables

      Logical,               Intent(in)    :: sun(nchannels)   ! switch for solar beam
      Logical,               Intent(in)    :: inctop
      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels

      Integer(Kind=jpim),    Intent(in)    :: nprofiles
      Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)

      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles

      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfOut_tl(nprofiles)  ! TL of atmospheric profiles
      
      Type(opdp_path_type),  Intent(in)    :: OpdepIn     ! optical depths
      Type(opdp_path_type),  Intent(in)    :: OpdepIn_tl

      Type(opdp_path_type),  Intent(in)    :: OpdepOut    ! optical depths
      Type(opdp_path_type),  Intent(inout) :: OpdepOut_tl
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles)    ! error flag

!INTF

#include "rttov_layeravg.h"
#include "rttov_layeravg_tl.h"

! --- local scalars and arrays
!
      Character(len=10)               :: coord
      Integer(Kind=jpim) :: ji, jo, joji, kn, istart(kno,nprofiles), iend(kno,nprofiles)
      Integer(Kind=jpim) :: kcoef      
      Integer(Kind=jpim) :: prof      
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni)
      Real(Kind=jprb)    :: zpvo(kno)
      Real(Kind=jprb)    :: zlnpi(kni),zpz(kni,kno,nprofiles)
      Real(Kind=jprb)    :: zpz_tl(kni,kno,nprofiles),zpvi(kni)
      Real(Kind=jprb)    :: ppo(kno)
      Real(Kind=jprb)    :: zlnpi_tl(kni),zlnpo_tl(kno),ppo_tl(kno)
      Real(Kind=jprb)    :: zlnpo(kno)
      Real(Kind=jprb)    :: zdp(kno), zdp_tl(kno)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
               
!----------------------------------------------------------------------

  !--------------------------------------------------------------------------
  !0. initialization
  !--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_TL',0_jpim,ZHOOK_HANDLE)

llevels_different=.false.

If( lgradp )Then
  llevels_different=.true.
Else
  do prof=1,nprofiles-1
    do jo=1,kno
      if(ProfOut(prof) % p(jo) /= ProfOut(prof+1) % p(jo))then
        llevels_different=.true.
        exit
      endif
    enddo
  enddo
EndIf

!-------------------------------------------
!2. optical depth interpolation coef -> user
!-------------------------------------------

!2.2 - interpolation procedure for optical depths (coef -> user) 
!     nb same Subroutine layeravg called by dir/tl/ad/k
!---------------------------------------------------------------

do prof=1,nprofiles
  if(llevels_different.or.prof==1)then

! source levels
     pvlev(1:kni) = ProfIn(prof) % p(1:kni)
     zlnpi(1:kni) = log(pvlev(1:kni))
! target levels
     ppo(1:kno)   = ProfOut(prof) % p(1:kno)
     zlnpo(1:kno) = log(ppo(1:kno))


     If ( lgradp ) Then
        ppo_tl(1:kno)= ProfOut_tl(prof) % p(1:kno)
        zlnpo_tl(1:kno) = 1._JPRB/ppo(1:kno) * ppo_tl(1:kno)
        zlnpi_tl = 0.0_JPRB

        call rttov_layeravg_tl(zlnpo,zlnpo_tl,zlnpi,zlnpi_tl,kno,kni, &
           & zpz(1,1,prof), zpz_tl(1,1,prof),istart(1,prof),iend(1,prof),&
           & errorstatus(prof))
     Else
        call rttov_layeravg(zlnpo,zlnpi,kno,kni, &
           & zpz(1,1,prof),istart(1,prof),iend(1,prof),&
           & errorstatus(prof))
     Endif
     If( errorstatus(prof) == errorstatus_fatal) Then
       IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_TL',1_jpim,ZHOOK_HANDLE)
       Return
     endif

! The layer averaging tends towards a constant value when target levels are
! below the lowest RTTOV level. We need instead to extrapolate optical depths 
! so as replicate behaviour of rttov_transmit.F90 when RTTOV levels are used 
! throughout.   
     If ( lgradp ) Then
       where( ppo(:) > pvlev(kni)) 
         zdp_tl(:) = ppo_tl(:) / (pvlev(kni) - pvlev(kni-1) )
         zpz_tl(kni-1,:,prof) = -zdp_tl(:)
         zpz_tl(kni  ,:,prof) =  zdp_tl(:) 
       end where 
     endif
     where( ppo(:) > pvlev(kni)) 
       zdp(:)    = (ppo(:) - pvlev(kni)) / (pvlev(kni) - pvlev(kni-1)) 
       zpz(kni-1,:,prof)    = -zdp(:)
       zpz(kni  ,:,prof) =  zdp(:) + 1.0_jprb 
       istart(:,prof)    =  kni-1
       iend  (:,prof)    =  kni
     end where 

     If ( .not. inctop ) Then
       If ( lgradp ) Then
         where( ppo(:) < pvlev(1) )
           zdp_tl(:) = ppo_tl(:) / ( lbltop - pvlev(1) ) 
           zpz_tl(1,:,prof) = - zdp_tl(:)
         end where 
         where( ppo(:) < lbltop )
           zpz_tl(1,:,prof) = 0.0_JPRB
         end where 
       endif
     
       where( ppo(:) < pvlev(1) )
         zdp(:) = (pvlev(1) - ppo(:)) / (pvlev(1) - lbltop)        
         zpz(1,:,prof) = Max(0.0_jprb,1.0_jprb - zdp(:))
         istart(:,prof)    =  1
         iend  (:,prof)    =  1
       end where 
     Endif
   endif
 enddo

 do kn=1,nchannels   ! loop over channels for profile passed in this time
    if(llevels_different)then
      prof=lprofiles(kn)
    else
      prof=1
    endif

    do jo=1,kno   ! o/p levels

! for viewing path of radiation generated by atmosphere 
! nb for solar beam
! weights for any channel of sun_layer same as for any channel of atm_layer
! nb there could be a problem with variable incidence angles from raytracing 

       OpdepOut_tl % atm_layer(jo,kn) =  &
           &  sum(zpz(istart(jo,prof):iend(jo,prof),jo,prof) &
           &  * OpdepIn_tl % atm_layer(istart(jo,prof):iend(jo,prof),kn))
       if(sun(kn)) &
	 OpdepOut_tl % sun_layer(jo,kn) =  &
             &  sum(zpz(istart(jo,prof):iend(jo,prof),jo,prof)* &
             &  OpdepIn_tl % sun_layer(istart(jo,prof):iend(jo,prof),kn))

    enddo          ! target levels
 enddo        ! channels

 If(lgradp)Then
    do kn=1,nchannels   ! loop over channels for profile passed in this time
       prof=lprofiles(kn)

       do jo=1,kno   ! o/p levels

! for viewing path of radiation generated by atmosphere 
! nb for solar beam
! weights for any channel of sun_layer same as for any channel of atm_layer
! nb there could be a problem with variable incidence angles from raytracing 

          OpdepOut_tl % atm_layer(jo,kn) = OpdepOut_tl % atm_layer(jo,kn) + &
              &  sum(zpz_tl(istart(jo,prof):iend(jo,prof),jo,prof) &
              &  * OpdepIn % atm_layer(istart(jo,prof):iend(jo,prof),kn))
          if(sun(kn)) &
            OpdepOut_tl % sun_layer(jo,kn) = OpdepOut_tl % sun_layer(jo,kn) +&
             &  sum(zpz_tl(istart(jo,prof):iend(jo,prof),jo,prof)* &
             &  OpdepIn % sun_layer(istart(jo,prof):iend(jo,prof),kn))
        enddo          ! target levels
    enddo        ! channels
     
 Endif

!------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_TL',1_jpim,ZHOOK_HANDLE)
return
!
End Subroutine rttov_intavg_chan_tl
