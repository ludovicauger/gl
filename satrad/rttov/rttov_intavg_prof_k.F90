Subroutine rttov_intavg_prof_k(  &
      & nchannels,    &! in
      & nprofiles,    &! in
      & lprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_k,     &! inout
      & ProfOut,      &! inout
      & ProfOut_k,    &! inout
      & errorstatus)   ! inout

!-----------------------------------------------------------------------
! usage of arguments
!              set of profile elements
!              -----------------------
! nprofiles     number of profiles
! kni           number of source levs
! kno           number of target levs
! ProfIn        source for interpolator
! ProfIn_k      source for interpolator     
! ProfOut       target for interpolator
! ProfOut_k     target for interpolator     
!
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
!     1         12/2006   main code intavg restructured Peter Rayer
!
!     2         10/2007   Optimisation Deborah Salmond and Pascal Brunel
!
!     3         11/2007   layeravg now deals better with output levels near 
!                         and beyond the upper and lower boundaries of the
!                         input levels, so there is now no need for a special 
!                         case here - A. Geer
!
!     4         01/2008   lgradp option for TL/AD for user pressure levels,
!                         Niels Bormann
!--------------------------------------------------------------------
  Use rttov_const, Only :   &
        & errorstatus_fatal,&
        & lgradp

  Use rttov_types, Only :&
       & profile_type   ,&
       & opdp_path_type

  Use parkind1, Only :jpim     ,jprb
  Use yomhook   ,Only :lhook,   dr_hook

      Implicit None


! --- Subroutine arguments

      Integer(Kind=jpim),    Intent(in)    :: nchannels        ! number of variables
      Integer(Kind=jpim),    Intent(in)    :: nprofiles
      Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)

      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels

      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfIn_k(nchannels)

      Type(profile_type),    Intent(inout) :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_k(nchannels)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code

!INTF

#include "rttov_layeravg.h"
#include "rttov_layeravg_k.h"


! --- local scalars and arrays
!
      Integer(Kind=jpim) :: jo, kn, istart(kno,nprofiles), iend(kno,nprofiles)
      Integer(Kind=jpim) :: prof
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni,nprofiles)
      Real(Kind=jprb)    :: pvlev_k(kni)
      Real(Kind=jprb)    :: ppo(kno,nprofiles)
      Real(Kind=jprb)    :: ppo_k(kno)

      Real(Kind=jprb)    :: zlnpi(kni,nprofiles),zlnpi_k(kni),zpz(kni,kno,nprofiles),zpz_k(kni,kno)
      Real(Kind=jprb)    :: zlnpo(kno,nprofiles),zlnpo_k(kno)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

               
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_K',0_jpim,ZHOOK_HANDLE)

  !--------------------------------------------------------------------------
  !0. initialization
  !--------------------------------------------------------------------------


llevels_different=.false.

If( lgradp )Then
  llevels_different=.true.
  zpz_k = 0._jprb
Else
  do prof=1,nprofiles-1
    do jo=1,kni
      if(ProfIn(prof) % p(jo) /= ProfIn(prof+1) % p(jo))then
        llevels_different=.true.
        exit
      endif
    enddo
  enddo
EndIf

do prof=1,nprofiles

   if(llevels_different.or.prof==1)then
! source levels
     pvlev(1:kni,prof) = ProfIn(prof) % p(1:kni)
     zlnpi(1:kni,prof) = log(pvlev(1:kni,prof))
! target levels
     ppo(1:kno,prof)   = ProfOut(prof) % p(1:kno)
     zlnpo(1:kno,prof) = log(ppo(1:kno,prof))

!--------------------------------------------------------------------------
!1. profile interpolation user -> coef
!--------------------------------------------------------------------------
! replaced by profile assignments 

!1.2 - interpolation procedure for profile elements (user -> coef) 
!------------------------------------------------------------------
! for rttov same set of weights for all elements, so one call suffices

     call rttov_layeravg(zlnpo(1,prof),zlnpi(1,prof),kno,kni, &
      &  zpz(1,1,prof),istart(1,prof),iend(1,prof),errorstatus(prof))
     If( errorstatus(prof) == errorstatus_fatal) Then
       IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_K',1_jpim,ZHOOK_HANDLE)
       Return
     Endif

   Endif
enddo

do kn = 1, nchannels
  if(llevels_different)then
    prof=lprofiles(kn)
  else
    prof=1
  endif

   If ( lgradp ) Then
     do jo=1,kno  
       zpz_k(istart(jo,prof):iend(jo,prof),jo) = 0.0_JPRB
 
       zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
        & + ProfOut_k(kn) % t(jo) * ProfIn(prof) % t(istart(jo,prof):iend(jo,prof))

       zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
        & + ProfOut_k(kn) % q(jo) * ProfIn(prof) % q(istart(jo,prof):iend(jo,prof))

       if(ProfIn(prof) % ozone_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % o3(jo) * ProfIn(prof) % o3(istart(jo,prof):iend(jo,prof))
       end if
       if(ProfIn(prof) % clw_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % clw(jo) * ProfIn(prof) % clw(istart(jo,prof):iend(jo,prof))
       end if
       if(ProfIn(prof) % co2_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % co2(jo) * ProfIn(prof) % co2(istart(jo,prof):iend(jo,prof))
       end if
       if(ProfIn(prof) % n2o_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % n2o(jo) * ProfIn(prof) % n2o(istart(jo,prof):iend(jo,prof))
       end if
       if(ProfIn(prof) % co_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % co(jo) * ProfIn(prof) % co(istart(jo,prof):iend(jo,prof))
       end if
       if(ProfIn(prof) % ch4_data ) Then
         zpz_k(istart(jo,prof):iend(jo,prof),jo) = zpz_k(istart(jo,prof):iend(jo,prof),jo) &
         & + ProfOut_k(kn) % ch4(jo) * ProfIn(prof) % ch4(istart(jo,prof):iend(jo,prof))
       end if
    
     End Do   
   End If

   do jo=1,kno  

      ProfIn_k(kn) % t  (istart(jo,prof):iend(jo,prof)) = &
             &  ProfIn_k(kn) % t  (istart(jo,prof):iend(jo,prof)) + &
             &  zpz(istart(jo,prof):iend(jo,prof),jo,prof)* ProfOut_k(kn) % t(jo)	
      ProfIn_k(kn) % q  (istart(jo,prof):iend(jo,prof)) = &
             &  ProfIn_k(kn) % q  (istart(jo,prof):iend(jo,prof)) + &
             &  zpz(istart(jo,prof):iend(jo,prof),jo,prof)* ProfOut_k(kn) % q(jo)
      If(ProfIn(prof) % ozone_data )ProfIn_k(kn) % o3 (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % o3 (istart(jo,prof):iend(jo,prof)) + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)*ProfOut_k(kn) % o3(jo)	
      If(ProfIn(prof) % clw_data )ProfIn_k(kn) % clw (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % clw (istart(jo,prof):iend(jo,prof)) + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)*ProfOut_k(kn) % clw(jo)	
      If(ProfIn(prof) % co2_data )ProfIn_k(kn) % co2 (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % co2 (istart(jo,prof):iend(jo,prof)) + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)*ProfOut_k(kn) % co2(jo)	
      If(ProfIn(prof) % n2o_data )ProfIn_k(kn) % n2o (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % n2o (istart(jo,prof):iend(jo,prof)) + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)*ProfOut_k(kn) % n2o(jo)	
      If(ProfIn(prof) % co_data )ProfIn_k(kn) % co (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % co (istart(jo,prof):iend(jo,prof))  + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)* ProfOut_k(kn) % co(jo)	
      If(ProfIn(prof) % ch4_data )ProfIn_k(kn) % ch4 (istart(jo,prof):iend(jo,prof))&
             &   = ProfIn_k(kn) % ch4 (istart(jo,prof):iend(jo,prof)) + &
             &   zpz(istart(jo,prof):iend(jo,prof),jo,prof)*ProfOut_k(kn) % ch4(jo)	

   enddo       ! target levels

   if(lgradp) then
      zlnpi_k = 0.0_JPRB
      zlnpo_k = 0.0_JPRB
      call rttov_layeravg_k(zlnpo(1,prof),zlnpo_k,zlnpi(1,prof),zlnpi_k,kno,kni, &
       &  zpz(1,1,prof),zpz_k,istart(1,prof),iend(1,prof),errorstatus(prof))
      If( errorstatus(prof) == errorstatus_fatal) Then
        IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_K',1_jpim,ZHOOK_HANDLE)
        Return
      endif

      pvlev_k(1:kni) = 1/pvlev(1:kni,prof) * zlnpi_k(1:kni)
      ProfIn_k(kn) % p(1:kni) = ProfIn_k(kn) % p(1:kni) + pvlev_k(1:kni)

   EndIf
enddo   ! chan loop


IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_K',1_jpim,ZHOOK_HANDLE)
!------------------------------------------------------------

End Subroutine rttov_intavg_prof_k
