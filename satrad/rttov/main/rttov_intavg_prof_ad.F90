Subroutine rttov_intavg_prof_ad(  &
      & nprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_ad,    &! inout
      & ProfOut,      &! inout
      & ProfOut_ad,   &! inout
      & errorstatus)   ! inout

!-----------------------------------------------------------------------
! usage of arguments
!              set of profile elements
!              -----------------------
! nprofiles     number of profiles
! kni           number of source levs
! kno           number of target levs
! ProfIn        source for interpolator
! ProfIn_ad     source for interpolator     
! ProfOut       target for interpolator
! ProfOut_ad    target for interpolator     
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

      Integer(Kind=jpim),    Intent(in)    :: nprofiles         ! number of variables

      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels

      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfIn_ad(nprofiles)
      Type(profile_type),    Intent(inout) :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_ad(nprofiles)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code

!INTF

#include "rttov_layeravg.h"
#include "rttov_layeravg_ad.h"


! --- local scalars and arrays
!
      Integer(Kind=jpim) :: jo, istart(kno), iend(kno)
      Integer(Kind=jpim) :: prof
      Logical :: llevels_different

      Real(Kind=jprb)    :: pvlev(kni)
      Real(Kind=jprb)    :: pvlev_ad(kni)
      Real(Kind=jprb)    :: ppo(kno)
      Real(Kind=jprb)    :: ppo_ad(kno)

      Real(Kind=jprb)    :: zlnpi(kni),zlnpi_ad(kni),zpz(kni,kno),zpz_ad(kni,kno)
      Real(Kind=jprb)    :: zlnpo(kno),zlnpo_ad(kno)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

               
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_AD',0_jpim,ZHOOK_HANDLE)

  !--------------------------------------------------------------------------
  !0. initialization
  !--------------------------------------------------------------------------


llevels_different=.false.

If( lgradp )Then
  llevels_different=.true.
  zpz_ad = 0._jprb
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

     call rttov_layeravg(zlnpo,zlnpi,kno,kni, &
      &  zpz,istart,iend,errorstatus(prof))
     If( errorstatus(prof) == errorstatus_fatal) Then
       IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_AD',1_jpim,ZHOOK_HANDLE)
       Return
     Endif

   Endif

   If ( lgradp ) Then
     do jo=1,kno  
       zpz_ad(istart(jo):iend(jo),jo) = 0.0_JPRB
 
       zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
        & + ProfOut_ad(prof) % t(jo) * ProfIn(prof) % t(istart(jo):iend(jo))

       zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
        & + ProfOut_ad(prof) % q(jo) * ProfIn(prof) % q(istart(jo):iend(jo))

       if(ProfIn(prof) % ozone_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % o3(jo) * ProfIn(prof) % o3(istart(jo):iend(jo))
       end if
       if(ProfIn(prof) % clw_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % clw(jo) * ProfIn(prof) % clw(istart(jo):iend(jo))
       end if
       if(ProfIn(prof) % co2_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % co2(jo) * ProfIn(prof) % co2(istart(jo):iend(jo))
       end if
       if(ProfIn(prof) % n2o_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % n2o(jo) * ProfIn(prof) % n2o(istart(jo):iend(jo))
       end if
       if(ProfIn(prof) % co_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % co(jo) * ProfIn(prof) % co(istart(jo):iend(jo))
       end if
       if(ProfIn(prof) % ch4_data ) Then
         zpz_ad(istart(jo):iend(jo),jo) = zpz_ad(istart(jo):iend(jo),jo) &
         & + ProfOut_ad(prof) % ch4(jo) * ProfIn(prof) % ch4(istart(jo):iend(jo))
       end if
    
     End Do   
   End If

   do jo=1,kno  

      ProfIn_ad(prof) % t  (istart(jo):iend(jo)) = &
             &  ProfIn_ad(prof) % t  (istart(jo):iend(jo)) + &
             &  zpz(istart(jo):iend(jo),jo)* ProfOut_ad(prof) % t(jo)	
      ProfIn_ad(prof) % q  (istart(jo):iend(jo)) = &
             &  ProfIn_ad(prof) % q  (istart(jo):iend(jo)) + &
             &  zpz(istart(jo):iend(jo),jo)* ProfOut_ad(prof) % q(jo)
      If(ProfIn(prof) % ozone_data )ProfIn_ad(prof) % o3 (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % o3 (istart(jo):iend(jo)) + &
             &   zpz(istart(jo):iend(jo),jo)*ProfOut_ad(prof) % o3(jo)	
      If(ProfIn(prof) % clw_data )ProfIn_ad(prof) % clw (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % clw (istart(jo):iend(jo)) + &
             &   zpz(istart(jo):iend(jo),jo)*ProfOut_ad(prof) % clw(jo)	
      If(ProfIn(prof) % co2_data )ProfIn_ad(prof) % co2 (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % co2 (istart(jo):iend(jo)) + &
             &   zpz(istart(jo):iend(jo),jo)*ProfOut_ad(prof) % co2(jo)	
      If(ProfIn(prof) % n2o_data )ProfIn_ad(prof) % n2o (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % n2o (istart(jo):iend(jo)) + &
             &   zpz(istart(jo):iend(jo),jo)*ProfOut_ad(prof) % n2o(jo)	
      If(ProfIn(prof) % co_data )ProfIn_ad(prof) % co (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % co (istart(jo):iend(jo))  + &
             &   zpz(istart(jo):iend(jo),jo)* ProfOut_ad(prof) % co(jo)	
      If(ProfIn(prof) % ch4_data )ProfIn_ad(prof) % ch4 (istart(jo):iend(jo))&
             &   = ProfIn_ad(prof) % ch4 (istart(jo):iend(jo)) + &
             &   zpz(istart(jo):iend(jo),jo)*ProfOut_ad(prof) % ch4(jo)	

   enddo       ! target levels

   if(lgradp) then
      zlnpi_ad = 0.0_JPRB
      zlnpo_ad = 0.0_JPRB
      call rttov_layeravg_ad(zlnpo,zlnpo_ad,zlnpi,zlnpi_ad,kno,kni, &
       &  zpz,zpz_ad,istart,iend,errorstatus(prof))
      If( errorstatus(prof) == errorstatus_fatal) Then
        IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_AD',1_jpim,ZHOOK_HANDLE)
        Return
      endif

      pvlev_ad(1:kni) = 1/pvlev(1:kni) * zlnpi_ad(1:kni)
      ProfIn_ad(prof) % p(1:kni) = ProfIn_ad(prof) % p(1:kni) + pvlev_ad(1:kni)

   EndIf
enddo ! profiles


IF (LHOOK) CALL DR_HOOK('RTTOV_INTAVG_PROF_AD',1_jpim,ZHOOK_HANDLE)
!------------------------------------------------------------

End Subroutine rttov_intavg_prof_ad
