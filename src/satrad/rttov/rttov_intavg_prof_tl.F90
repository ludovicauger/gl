Subroutine rttov_intavg_prof_tl(  &
      & nprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_tl,    &! in
      & ProfOut,      &! in
      & ProfOut_tl,   &! inout
      & errorstatus)   ! inout

!-----------------------------------------------------------------------
! usage of arguments
!              set of profile elements
!              -----------------------
! nprofiles     number of profiles
! kni           number of source levs
! kno           number of target levs
! ProfIn        source for interpolator
! ProfIn_tl     source for interpolator     
! ProfOut       target for interpolator
! ProfOut_tl    target for interpolator     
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

      Integer(Kind=jpim),    Intent(in)    :: nprofiles         ! number of variables

      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels

      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfIn_tl(nprofiles)
      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_tl(nprofiles)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code

!INTF

#include "rttov_layeravg.h"
#include "rttov_layeravg_tl.h"


! --- local scalars and arrays
!
      Integer(Kind=jpim) :: jo, istart(kno), iend(kno)
      Integer(Kind=jpim) :: prof
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni)
      Real(Kind=jprb)    :: pvlev_tl(kni)
      Real(Kind=jprb)    :: ppo(kno), ppo_tl(kno)

      Real(Kind=jprb)    :: zlnpi(kni),zlnpi_tl(kni),zpz(kni,kno),zpz_tl(kni,kno)
      Real(Kind=jprb)    :: zlnpo(kno),zlnpo_tl(kno)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
               
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_TL',0_jpim,ZHOOK_HANDLE)

  !--------------------------------------------------------------------------
  !0. initialization
  !--------------------------------------------------------------------------


llevels_different=.false.

If( lgradp )Then
  llevels_different=.true.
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
     pvlev(1:kni) = ProfIn(prof) % p(1:kni)
     zlnpi(1:kni) = log(pvlev(1:kni))
! target levels
     ppo(1:kno)   = ProfOut(prof) % p(1:kno)
     zlnpo(1:kno) = log(ppo(1:kno))

!--------------------------------------------------------------------------
!1. profile interpolation user -> coef
!--------------------------------------------------------------------------
! replaced by profile assignments 

!1.2 - interpolation procedure for profile elements (user -> coef) 
!------------------------------------------------------------------

! for rttov same set of weights for all elements, so one call suffices

     If ( lgradp ) Then
        pvlev_tl(1:kni) = ProfIn_tl(prof) % p(1:kni)
        zlnpi_tl(1:kni) = 1./pvlev(1:kni) * pvlev_tl(1:kni)
        zlnpo_tl(1:kno) = 0.0_JPRB
        call rttov_layeravg_tl(zlnpo,zlnpo_tl,zlnpi,zlnpi_tl,kno,kni, &
         &  zpz,zpz_tl,istart,iend,errorstatus(prof))
     Else
        call rttov_layeravg(zlnpo,zlnpi,kno,kni, &
         &  zpz,istart,iend,errorstatus(prof))
     EndIf
     If( errorstatus(prof) == errorstatus_fatal) Then
       IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_TL',1_jpim,ZHOOK_HANDLE)
       Return
     endif

   endif
   do jo=1,kno  

! TL

     ProfOut_tl(prof) % t(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % t(istart(jo):iend(jo))))
     ProfOut_tl(prof) % q(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % q(istart(jo):iend(jo))))
     if(ProfIn(prof) % ozone_data ) Then
       ProfOut_tl(prof) % o3(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % o3(istart(jo):iend(jo))))
     end if
     if(ProfIn(prof) % clw_data ) Then
       ProfOut_tl(prof) % clw(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % clw(istart(jo):iend(jo))))
     end if
     if(ProfIn(prof) % co2_data ) Then
       ProfOut_tl(prof) % co2(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % co2(istart(jo):iend(jo))))
     end if
     if(ProfIn(prof) % n2o_data ) Then
       ProfOut_tl(prof) % n2o(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % n2o(istart(jo):iend(jo))))
     end if
     if(ProfIn(prof) % co_data ) Then
       ProfOut_tl(prof) % co(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % co(istart(jo):iend(jo))))
     end if
     if(ProfIn(prof) % ch4_data ) Then
       ProfOut_tl(prof) % ch4(jo) = &
       & sum(zpz(istart(jo):iend(jo),jo)*(ProfIn_tl(prof) % ch4(istart(jo):iend(jo))))
     end if

     If ( lgradp ) Then
       ProfOut_tl(prof) % t(jo) = ProfOut_tl(prof) % t(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % t(istart(jo):iend(jo))))
       ProfOut_tl(prof) % q(jo) = ProfOut_tl(prof) % q(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % q(istart(jo):iend(jo))))
       if(ProfIn(prof) % ozone_data ) Then
         ProfOut_tl(prof) % o3(jo) = ProfOut_tl(prof) % o3(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % o3(istart(jo):iend(jo))))
       end if
       if(ProfIn(prof) % clw_data ) Then
         ProfOut_tl(prof) % clw(jo) = ProfOut_tl(prof) % clw(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % clw(istart(jo):iend(jo))))
       end if
       if(ProfIn(prof) % co2_data ) Then
         ProfOut_tl(prof) % co2(jo) = ProfOut_tl(prof) % co2(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % co2(istart(jo):iend(jo))))
       end if
       if(ProfIn(prof) % n2o_data ) Then
         ProfOut_tl(prof) % n2o(jo) = ProfOut_tl(prof) % n2o(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % n2o(istart(jo):iend(jo))))
       end if
       if(ProfIn(prof) % co_data ) Then
         ProfOut_tl(prof) % co(jo) = ProfOut_tl(prof) % co(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % co(istart(jo):iend(jo))))
       end if
       if(ProfIn(prof) % ch4_data ) Then
         ProfOut_tl(prof) % ch4(jo) = ProfOut_tl(prof) % ch4(jo) + &
         & sum(zpz_tl(istart(jo):iend(jo),jo)*(ProfIn(prof) % ch4(istart(jo):iend(jo))))
       end if
       
     EndIf

   enddo       ! target levels

enddo ! profiles


IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_TL',1_jpim,ZHOOK_HANDLE)
!------------------------------------------------------------

return
!
end Subroutine rttov_intavg_prof_tl
