!     
Subroutine rttov_intavg_chan_ad(  &
      & nchannels,    &! in
      & sun,          &! in
      & inctop,       &! in
      & kni,          &! in
      & kno,          &! in 
      & nprofiles,    &! in
      & lprofiles,    &! in
      & ProfIn,       &! in
      & ProfOut,      &! in
      & ProfOut_ad,   &! inout
      & OpdepIn,      &! in
      & OpdepIn_ad,   &! inout
      & OpdepOut,     &! in
      & OpdepOut_ad,  &! in
      & errorstatus)   
!-----------------------------------------------------------------------
! usage of arguments
!              set of optical depths
!              ---------------------------  
! nchannels,     number of channels this profile
! sun           solar switch by channel
! kni           number of source levs
! kno           number of target levs
! nprofiles     number of profiles
! lprofiles     channels -> profiles
! ProfIn        for target p-levs & addsolar
! ProfOut       for source p-levs
! ProfOut_ad    for source p-levs
! OpdepIn       direct for source
! OpdepOut      direct for target
! OpdepIn_ad    target for interpolator
! OpdepOut_ad   source for interpolator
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
!                         Niels Bormann
!--------------------------------------------------------------------  
!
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
      Type(profile_type),    Intent(inout) :: ProfOut_ad(nprofiles)  ! atmospheric profiles
      
      Type(opdp_path_type),  Intent(in)    :: OpdepIn     ! optical depths
      Type(opdp_path_type),  Intent(inout) :: OpdepIn_ad

      Type(opdp_path_type),  Intent(in)    :: OpdepOut    ! optical depths
      Type(opdp_path_type),  Intent(in)    :: OpdepOut_ad
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles)  ! return code

!INTF

#include "rttov_layeravg.h"
#include "rttov_layeravg_ad.h"


! --- local scalars and arrays
!
      Character(len=10)               :: coord
      Integer(Kind=jpim) :: ji, jo, jn, joji, kn, nvar, nchan, istart(kno,nprofiles), iend(kno,nprofiles)
      Integer(Kind=jpim) :: kcoef      
      Integer(Kind=jpim) :: prof      
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni)

      Real(Kind=jprb)    :: zpvo(kno),zpvo_sun(kno)
      Real(Kind=jprb)    :: zlnpi(kni),zpz(kni,kno,nprofiles)
      Real(Kind=jprb)    :: zlnpo(kno)
      Real(Kind=jprb)    :: zdp(kno)
      Real(Kind=jprb)    :: ppo(kno), ppo_ad(kno)
      Real(Kind=jprb)    :: zdp_ad(kno), zlnpo_ad(kno), zlnpi_ad(kni)
      Real(Kind=jprb)    :: zpz_ad(kni,kno,nprofiles)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
               
!----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_AD',0_jpim,ZHOOK_HANDLE)

!--------------------------------------------------------------------------
! initialization                       
!--------------------------------------------------------------------------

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

do prof=1,nprofiles

   if(llevels_different.or.prof==1)then
! source levels
      pvlev(1:kni) = ProfIn(prof) % p(1:kni)
      zlnpi(1:kni) = log(pvlev(1:kni))
! target levels
      ppo(1:kno)   = ProfOut(prof) % p(1:kno)
      zlnpo(1:kno) = log(ppo(1:kno))


! interpolation 
!--------------------

      call rttov_layeravg(zlnpo,zlnpi,kno,kni, &
          & zpz(1,1,prof),istart(1,prof),iend(1,prof),errorstatus(prof))
      If( errorstatus(prof) == errorstatus_fatal) Then
         IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_AD',1_jpim,ZHOOK_HANDLE)
         Return
      endif

! The layer averaging tends towards a constant value when target levels are
! below the lowest RTTOV level. We need instead to extrapolate optical depths 
! so as replicate behaviour of rttov_transmit.F90 when RTTOV levels are used 
! throughout.   
      where( ppo(:) > pvlev(kni) )
        zdp(:) = (ppo(:) - pvlev(kni)) / (pvlev(kni) - pvlev(kni-1)) 
        zpz(kni-1,:,prof) = -zdp(:)
        zpz(kni  ,:,prof) =  zdp(:) + 1.0_jprb 
        istart(:,prof)    =  kni-1
        iend  (:,prof)    =  kni
      end where 

      if ( .not. inctop ) then
        where( ppo(:) < pvlev(1) )
          zdp(:) = (pvlev(1) - ppo(:)) / (pvlev(1) - lbltop) 
          zpz(1,:,prof) = Max(0.0_jprb,1.0_jprb - zdp(:))
          istart(:,prof)    =  1
          iend  (:,prof)    =  1
        end where 
      endif
   endif
enddo

If(lgradp)Then
   zpz_ad = 0.0_JPRB
   do kn=1,nchannels   ! loop over channels for profile passed in this time
      prof=lprofiles(kn)

      do jo=1,kno   ! o/p levels

! for viewing path of radiation generated by atmosphere 
! nb for solar beam
! weights for any channel of sun_layer same as for any channel of atm_layer
! nb there could be a problem with variable incidence angles from raytracing 

         zpz_ad(istart(jo,prof):iend(jo,prof),jo,prof) = &
          & zpz_ad(istart(jo,prof):iend(jo,prof),jo,prof) &
          & + OpdepIn % atm_layer(istart(jo,prof):iend(jo,prof),kn) * &
          &   OpdepOut_ad % atm_layer(jo,kn)

         if(sun(kn)) &
          & zpz_ad(istart(jo,prof):iend(jo,prof),jo,prof) = &
          &   zpz_ad(istart(jo,prof):iend(jo,prof),jo,prof) &
          &   + OpdepIn % sun_layer(istart(jo,prof):iend(jo,prof),kn) * &
          &     OpdepOut_ad % sun_layer(jo,kn)

      enddo          ! target levels
   enddo        ! channels
     
Endif


do kn=1,nchannels   ! loop over channels for profile passed in this time
   if(llevels_different)then
      prof=lprofiles(kn)
   else
      prof=1
   endif

   do jo=1,kno
! for fwd model weights are given by zpz (ignore zps and zpzps)
      OpdepIn_ad % atm_layer(istart(jo,prof):iend(jo,prof),kn) = &
              &  OpdepIn_ad % atm_layer(istart(jo,prof):iend(jo,prof),kn)  &
              &  + zpz(istart(jo,prof):iend(jo,prof),jo,prof)* &
              &  OpdepOut_ad % atm_layer(jo,kn)
      if(sun(kn)) OpdepIn_ad % sun_layer(istart(jo,prof):iend(jo,prof),kn) = &
              &  OpdepIn_ad % sun_layer(istart(jo,prof):iend(jo,prof),kn) &
              &  + zpz(istart(jo,prof):iend(jo,prof),jo,prof)* &
              &  OpdepOut_ad % sun_layer(jo,kn)

   enddo          ! target levels

enddo        ! channels

If ( lgradp ) Then
  do prof=1,nprofiles

! source levels
     pvlev(1:kni) = ProfIn(prof) % p(1:kni)
     zlnpi(1:kni) = log(pvlev(1:kni))
! target levels
     ppo(1:kno)   = ProfOut(prof) % p(1:kno)
     zlnpo(1:kno) = log(ppo(1:kno))

     ppo_ad(:) = 0.0_JPRB

     where( ppo(:) > pvlev(kni) )
       zdp_ad(:) = zpz_ad(kni  ,:,prof)
       zpz_ad(kni  ,:,prof) = 0.0_JPRB
       zdp_ad(:) = zdp_ad(:) - zpz_ad(kni-1,:,prof)
       zpz_ad(kni-1,:,prof) = 0.0_JPRB
       ppo_ad(:) = zdp_ad(:) / (pvlev(kni) - pvlev(kni-1))
       zdp_ad(:) = 0.0_JPRB
     end where 

     if ( .not. inctop ) then
       where( ppo(:) < pvlev(1) )
          zdp_ad(:) = - zpz_ad(1,:,prof)
          zpz_ad(1,:,prof) = 0.0_JPRB
          ppo_ad(:) = ppo_ad(:) + zdp_ad(:) / ( lbltop - pvlev(1) ) 
       end where 
     endif

     zlnpi_ad = 0.0_JPRB
     zlnpo_ad = 0.0_JPRB
     call rttov_layeravg_ad(zlnpo,zlnpo_ad,zlnpi,zlnpi_ad,kno,kni, &
         & zpz(1,1,prof), zpz_ad(1,1,prof),istart(1,prof),iend(1,prof),&
         & errorstatus(prof))
     If( errorstatus(prof) == errorstatus_fatal) Then
        IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_AD',1_jpim,ZHOOK_HANDLE)
        Return
     endif

     ppo_ad(1:kno) = ppo_ad(1:kno) + 1._JPRB/ppo(1:kno) * zlnpo_ad(1:kno)
     ProfOut_ad(prof) % p(1:kno) = ProfOut_ad(prof) % p(1:kno) + ppo_ad(1:kno)
  enddo
Endif

!
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_CHAN_AD',1_jpim,ZHOOK_HANDLE)
return
!
End Subroutine rttov_intavg_chan_ad
