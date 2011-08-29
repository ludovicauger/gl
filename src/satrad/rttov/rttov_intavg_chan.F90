!
Subroutine rttov_intavg_chan(  &
      & nchannels,    &! in 
      & sun,          &! in
      & inctop,       &! in
      & kni,          &! in
      & kno,          &! in 
      & nprofiles,    &! in
      & lprofiles,    &! in
      & ProfIn,       &! in
      & ProfOut,      &! inout
      & OpdepIn,      &! in
      & OpdepOut,     &! inout
      & errorstatus)   ! inout
      
!-----------------------------------------------------------------------
! usage of arguments
!               set of optical depths
!               ---------------------------  
! nchannels      number of channels
! sun            solar switch by channel
! kni            number of source levs
! kno            number of target levs
! nprofiles      number of profiles
! lprofiles      channel -> profiles
! ProfIn         need source p-levels
! ProfOut        need target p-levels & addsolar
! OpdepIn        source for interpolator
! OpdepOut       target for interpolator
!
!--------------------------------------------------------------------------
! application within RTTOV (for NWP SAF)
!   - profiles on USER levels -> prediction of gas/atm opdeps on COEF levels
!   - gas/atm opdeps on COEF levels -> transmittances on USER levels for RTE
!---------------------------------------------------------------------------
!
!     History:
!
!     Version   Date      Comment
!     -------   ----      -------
!
!     1         12/2006   main code rttov_intavg restructured Peter Rayer
!
!     2         10/2007   Optimisation Deborah Salmond and Pascal Brunel
!
!     3         11/2007   Extrapolate optical depths near surface so as to
!                         approximate behaviour of rttov_transmit.F90 when 
!                         RTTOV levels are used throughout. - Alan Geer
!     4         01/2008   Cleaning, Niels Bormann
!     5         10/2008   Extrapolate optical depths at top if required.
!                         This is IFS-specific, awaiting solution of 
!                         general problem with missing top level. Niels Bormann
!     5.01      08/2011   Light optimization fo NEC. Vincent Guidard
!
!-----------------------------------------------------------------------
  ! imported type definitions:
  Use rttov_const, Only :   &
        & errorstatus_fatal,&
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

      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles) ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)! atmospheric profiles
      Type(opdp_path_type),  Intent(in)    :: OpdepIn     ! optical depths
      Type(opdp_path_type),  Intent(inout) :: OpdepOut    ! optical depths
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code

!INTF

#include "rttov_layeravg.h"

! --- local scalars and arrays
!
      Integer(Kind=jpim) :: jj, jo, kn, istart(kno,nprofiles), iend(kno,nprofiles)
      Integer(Kind=jpim) :: prof
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni)
      Real(Kind=jprb)    :: ppo(kno)

      Real(Kind=jprb)    :: zlnpi(kni),zpz(kni,kno,nprofiles)
      Real(Kind=jprb)    :: zlnpo(kno)
      Real(Kind=jprb)    :: zdp(kno)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

               
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN',0_jpim,ZHOOK_HANDLE)

  !--------------------------------------------------------------------------
  !0. initialization
  !--------------------------------------------------------------------------

llevels_different=.false.

do prof=1,nprofiles-1
    do jo=1,kno
      if(ProfOut(prof) % p(jo) /= ProfOut(prof+1) % p(jo))then
        llevels_different=.true.
        exit
      endif
    enddo
enddo

!2.2 - interpolation procedure for optical depths (coef -> user) 
!---------------------------------------------------------------
!     nb same Subroutine rttov_layeravg called by dir/tl/ad/k
zpz(:,:,:) = 0.0_JPRB
do prof=1,nprofiles

   if(llevels_different.or.prof==1) then

! source levels
     pvlev(1:kni) = ProfIn(prof) % p(1:kni)
     zlnpi(1:kni) = log(pvlev(1:kni))
! target levels
     ppo(1:kno)   = ProfOut(prof) % p(1:kno)
     zlnpo(1:kno) = log(ppo(1:kno))

! for rttov same set of weights for any channel, so one call suffices
! for direct run weights are given by zpz 
     call rttov_layeravg(zlnpo,zlnpi,kno,kni, &
         &   zpz(1,1,prof),istart(1,prof),iend(1,prof),errorstatus(prof))
     If( errorstatus(prof) == errorstatus_fatal) Then
       IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN',1_jpim,ZHOOK_HANDLE)
       Return
     endif

! The layer averaging tends towards a constant value when target levels are
! below the lowest RTTOV level. We need instead to extrapolate optical depths 
! so as replicate behaviour of rttov_transmit.F90 when RTTOV levels are used 
! throughout.   
     where( ppo(:) > pvlev(kni)  )
       zdp(:) = (ppo(:) - pvlev(kni)) / (pvlev(kni) - pvlev(kni-1)) 
       zpz(kni-1,:,prof) = -zdp(:)
       zpz(kni  ,:,prof) =  zdp(:) + 1.0_jprb 
       istart(:,prof)    =  kni-1
       iend  (:,prof)    =  kni
     end where 

     ! This is not part of the standard RTTOV-9 - waiting for 
     ! proper implementation of top-most level used in LBL calculations.
     if(.not.inctop)then
       where( ppo(:) < pvlev(1) )
         zdp(:) = (pvlev(1) - ppo(:)) / (pvlev(1) - lbltop) 
         zpz(1,:,prof) = Max(0.0_jprb,1.0_jprb - zdp(:))
         istart(:,prof)    =  1
         iend  (:,prof)    =  1
       end where 
     endif

  endif

enddo

OpdepOut % atm_layer(:,:) = 0.0_JPRB
OpdepOut % sun_layer(:,:) = 0.0_JPRB
do kn=1,nchannels   ! loop over channels for profile passed in this time
   if(llevels_different)then
     prof=lprofiles(kn)
   else
     prof=1
   endif
! for viewing path of radiation generated by atmosphere
   do jj=1,kni
     do jo=1,kno   ! o/p levels
       OpdepOut % atm_layer(jo,kn)=  OpdepOut % atm_layer(jo,kn)+&
                 &  zpz(jj,jo,prof) * OpdepIn % atm_layer(jj,kn)
     enddo
   enddo
! for solar beam 
! weights for any channel of sun_layer same as for any channel of atm_layer
! nb there could be a problem with variable incidence angles from raytracing
   if(sun(kn)) then
     do jj=1,kni
       do jo=1,kno
         OpdepOut % sun_layer(jo,kn)= OpdepOut % sun_layer(jo,kn)+&
                  &  zpz(jj,jo,prof) * OpdepIn % sun_layer(jj,kn)
       enddo
     enddo
   endif
enddo        ! channels


IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN',1_jpim,ZHOOK_HANDLE)
!------------------------------------------------------------

return
!
End Subroutine rttov_intavg_chan
