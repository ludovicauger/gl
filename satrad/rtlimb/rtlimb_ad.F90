!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_ad(&
     errorstatus,  & ! out
     nchannels,    & ! in
     nprofiles,    & ! in
     nhoriz,       & ! in
     ntan,         & ! in
     channels,     & ! in
     lprofiles,    & ! in
     lcalc_z,      & ! in
     profiles,     & ! inout
     profiles_ad,  & ! inout
     limb_views,   & ! in
     lev_tan_ad,   & ! inout
     coef,         & ! in
     lradcl_tan,   & ! in
     radcl_tan_ad, & ! inout
     radcl_tan)      ! inout (optional)

  ! Description:
  ! AD subroutine to calculate limb radiances for a given
  ! range of tangent heights for a number of situations,
  ! given coefficient information.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! Original  Jan 2003 (Niels Bormann)
  !           Dec 2005 N. Bormann: Modifications for 2d + MLS
  !=========================================================

  Use rtlimb_const, Only :  &
        errorstatus_success,&
        errorstatus_fatal,  &
        errorstatus_info

  Use rtlimb_types, Only  :      &
        rtlimb_coef,             &
        profile_Type,            &
        geometry_Type,           &
        radiance_Type,           &
        radiance_aux,            &
        limb_geometry

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_errorreport.h"
#include "rtlimb_traceray_1d.h"
#include "rtlimb_traceray_1d_ad.h"
#include "rtlimb_traceray_2d.h"
#include "rtlimb_traceray_2d_ad.h"
#include "rtlimb_intex.h"
#include "rtlimb_intex_ad.h"
#include "rtlimb_setpbmask.h"
#include "rtlimb_calcpencilbeam.h"
#include "rtlimb_calcpencilbeam_ad.h"
#include "rtlimb_fov.h"
#include "rtlimb_fov_ad.h"
#include "rtlimb_prof_dealloc.h"

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(out)  :: errorstatus(nprofiles)	! return flag
  Integer(Kind=jpim),  Intent(in)   :: nchannels ! Number of output radiances
                                                !  (= channels used * profiles)
                                                ! One rad per tan hgt.
  Integer(Kind=jpim),  Intent(in)   :: nprofiles	! Number of profiles
  Integer(Kind=jpim),  Intent(in)   :: nhoriz   ! Number of profs in horiz.
  Integer(Kind=jpim),  Intent(in)   :: ntan     ! Maximum number of tngt hgts 
  Integer(Kind=jpim),  Intent(in)   :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),  Intent(in)   :: lprofiles(nchannels)! Profiles indices
  Logical,             Intent(in)   :: lcalc_z  ! Calculation of 
                                                ! geometric height required?
  Type(profile_Type),  Intent(inout):: profiles(nhoriz,nprofiles)!Atmospheric profiles
  Type(profile_Type),  Intent(inout):: profiles_ad(nhoriz,nprofiles) 
  Type(limb_geometry), Intent(in), Target :: limb_views(nprofiles) ! Tangent point description etc.
  Real(Kind=jprb),     Intent(inout):: lev_tan_ad(nprofiles,ntan)
  Type(rtlimb_coef),   Intent(in)   :: coef                ! RT Coefficients
  Logical,             Intent(in)   :: lradcl_tan(nchannels, ntan) ! Calculation required?
  Real(Kind=jprb),     Intent(inout):: radcl_tan_ad(nchannels,ntan) 
  Real(Kind=jprb),     Intent(out), Optional :: radcl_tan(nchannels,ntan) 


  ! Local variables

  Real(Kind=jprb) :: zftan(nprofiles,coef%nftan) ! List of fixed tangent 
                                                 ! heights processed
  Real(Kind=jprb) :: zftan_ad(nprofiles,coef%nftan) 
  Real(Kind=jprb) :: zftan_dum_ad(coef%nftan) 
  Real(Kind=jprb) :: pftan(nprofiles,coef%nftan) ! List of aux. tangent
                                                 ! pressures
  Real(Kind=jprb) :: pftan_ad(nprofiles,coef%nftan) 
  Real(Kind=jprb) :: ztan(nprofiles,ntan)        ! Tangent heights
  Real(Kind=jprb) :: ztan_ad(nprofiles,ntan)
  Real(Kind=jprb) :: ztan_dum(ntan)
  Real(Kind=jprb) :: lev_tan_ad_dum(ntan)

  Real(Kind=jprb) :: radcl(nchannels,coef%nftan)! Pencil beam radiances
  Real(Kind=jprb) :: radcl_ad(nchannels,coef%nftan)
  Real(Kind=jprb), Allocatable, Target :: radcl_sub(:,:)! Sub-channel pencil beam radiances
  Real(Kind=jprb), Allocatable, Target :: radcl_sub_ad(:,:)
  Real(Kind=jprb) :: radcl_dum_ad(coef%nftan)

  ! Arrays for memory assignments
  Real(Kind=jprb), Allocatable, Target  :: p__btclear(:)
  Real(Kind=jprb), Allocatable, Target  :: p__btclear_ad(:)

  Type(profile_Type)  :: rays(coef%nftan,nprofiles) ! All pencil beam rays
  Type(profile_Type)  :: rays_ad(coef%nftan,nprofiles) 
  Type(geometry_Type) :: geoms(coef%nftan,nprofiles)! Additional path info 
  Type(geometry_Type) :: geoms_ad(coef%nftan,nprofiles)
  Type(radiance_aux)  :: auxrad(coef%nftan)  ! Store tau and other direct model
                                             ! results here
  Type(radiance_Type) :: radiance_pb ! pencil beam radiances [rad. units and K]
  Type(radiance_Type) :: radiance_pb_ad 
  Type(limb_geometry), Pointer :: lv

  Integer(Kind=jpim), Allocatable  :: channels_pb(:)
  Integer(Kind=jpim), Allocatable  :: lprofiles_pb(:)
  Logical             :: lradcl(nchannels,coef%nftan)

  Integer(Kind=jpim)  :: nsubchannels
  Integer(Kind=jpim)  :: itan
  Integer(Kind=jpim)  :: itans_ok(ntan)
  Integer(Kind=jpim)  :: ntans_ok
  Integer(Kind=jpim)  :: icount(coef%nftan)
  Integer(Kind=jpim)  :: iftans_ok(coef%nftan)
  Integer(Kind=jpim)  :: nftans_ok
  Integer(Kind=jpim)  :: itan_r
  Integer(Kind=jpim)  :: iprof
  Integer(Kind=jpim)  :: ischan
  Integer(Kind=jpim)  :: ichan
  Integer(Kind=jpim)  :: idx

  Integer(Kind=jpim)  :: alloc_status(8)	! memory allocation status
  Character (len=80)  :: errMessage
  Character (len=12)  :: NameOfRoutine = 'rtlimb_ad'

  Real(Kind=jprb) :: zhook_handle

!=====================================================

  !----------------------------------------------------
  ! 0. Initialise
  !----------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_AD',0,zhook_handle)

  errorstatus(:)  = errorstatus_success
  alloc_status(:) = 0
  lradcl(:,:)     = .True.
  Do idx = 1, coef%nftan
    icount(idx) = idx
  End Do

  nsubchannels    = 0
  Do ichan = 1, nchannels
    nsubchannels = nsubchannels + coef%ff_nsc(channels(ichan))
  End Do
  Allocate(radcl_sub(nsubchannels, coef%nftan), stat= alloc_status(1))
  Allocate(radcl_sub_ad(nsubchannels, coef%nftan), stat= alloc_status(2))
  Allocate(p__btclear(nsubchannels), stat= alloc_status(3))
  Allocate(p__btclear_ad(nsubchannels), stat= alloc_status(4))
  Allocate(channels_pb(nsubchannels), stat= alloc_status(5))
  Allocate(lprofiles_pb(nsubchannels), stat= alloc_status(6))
  
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "allocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)

     Return
  End If

  ! Direct model
  !----------------

  !----------------------------------------------------
  ! 1. Perform ray tracing 
  !----------------------------------------------------

  errMessage = 'Raytracing (direct)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  If ( nhoriz == 1 ) Then


  ! 1.1 1d case (ignoring gradients)
  !--------------------------------------------------
    Call rtlimb_traceray_1d(           &
           errorstatus,                & ! out
           coef%id_inst,               & ! in
           nprofiles,                  & ! in
           coef%nlevels/2+1,           & ! in 
           coef%nftan,                 & ! in
           coef%iftan,                 & ! in
           lcalc_z,                    & ! in
           profiles,                   & ! in
           rays,                       & ! out
           geoms)                        ! out
  Else

  ! 1.2 2d case 
  !--------------------------------------------------
    Call rtlimb_traceray_2d(           &
           errorstatus,                & ! out
           coef%id_inst,               & ! in
           nprofiles,                  & ! in
           nhoriz,                     & ! in
           ntan,                       & ! in 
           coef%nlevels/2+1,           & ! in
           coef%nftan,                 & ! in
           coef%iftan,                 & ! in
           lcalc_z,                    & ! in
           profiles,                   & ! in
           limb_views,                 & ! in 
           rays,                       & ! out
           geoms)                        ! out
  End If

  If ( Any(errorstatus(1:nprofiles) == errorstatus_fatal) ) Then
    Write( errMessage, '( "Raytracing error")') 
    Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
    If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
    Return
  End If

  !----------------------------------------------------
  ! 2. Store heights of selected fixed pressure levels
  !----------------------------------------------------

  Do itan = coef % nftan, 1, -1
    Do iprof = 1, nprofiles
      zftan(iprof,coef%nftan-itan+1) = rays(itan,iprof)%z( coef % iftan(itan) )
      pftan(iprof,coef%nftan-itan+1) = rays(itan,iprof)%p( coef % iftan(itan) )
    End Do
  End Do

  !---------------------------------------------------
  ! 3. Assign memory for pencil beam calculations
  !---------------------------------------------------

  radiance_pb % bt_clear    => p__btclear(1:nsubchannels)

  !------------------------------------------------------
  ! 4. Radiance calculation
  !------------------------------------------------------

  ! 4.1  Convert tangent pressures to tangent heights
  !--------------------------------------------------

  ztan = badval

  Do iprof = 1, nprofiles
    lv => limb_views(iprof)
    If ( lv%ltan_pres ) Then
      ntans_ok = Count( lv%p_tan(1:lv%ntan) /= badval )
      If ( ntans_ok == 0 ) Cycle
      idx = 1
      Do itan = 1, lv%ntan
        If ( lv%p_tan(itan) /= badval ) Then
          itans_ok(idx) = itan
          idx = idx + 1
        End If
      End Do
      Call rtlimb_intex(                        &
             coef%nftan,                        &
             ntans_ok,                          &
             Log(pftan(iprof,:)),               &
             Log(lv%p_tan(itans_ok(1:ntans_ok))), &
             zftan(iprof,:),                    & 
             ztan_dum(1:ntans_ok))
      ztan( iprof, itans_ok(1:ntans_ok)) = ztan_dum(1:ntans_ok)
    Else
      ztan(iprof,1:lv%ntan) = lv%z_tan(1:lv%ntan)
    End If
  End Do

  ! 4.2  Determine mask of required pencil beam radiances
  !------------------------------------------------------
   
  Call rtlimb_setpbmask(&
         nchannels,    & ! in
         nprofiles,    & ! in
         ntan,         & ! in
         lprofiles,    & ! in
         coef,         & ! in
         lradcl_tan,   & ! in
         ztan,         & ! in
         zftan,        & ! in
         lradcl)

  ! 4.3  Loop through fixed tangent pressures and calculate
  !------------------------------------------------------

  errMessage = 'Pencil beam RT calculations (direct)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  Do itan = 1, coef%nftan
     itan_r = coef%nftan + 1 - itan

!     Write(*,'(A,I3,A,I3,A,F8.3,A)') ' Calculating auxilliary ray',&
!                itan, ' of', coef%nftan, ' : ', &
!                coef%ref_prfl_p( coef%iftan(itan_r) ),' hPa'

     If ( All( .Not. lradcl(:, itan) ) ) Then
        radcl(:,itan)  = badval
        Cycle
     End If

     radiance_pb%clear    => radcl_sub(:,itan)

     idx = 1
     Do ichan = 1, nchannels
       If( lradcl(ichan,itan) )Then
         Do ischan = 1, coef%ff_nsc(channels(ichan))
           channels_pb(idx)  = coef%ff_isc(ischan, channels(ichan))
           lprofiles_pb(idx) = lprofiles(ichan)
           idx = idx + 1
         End Do
       Else
         Do ischan = 1, coef%ff_nsc(channels(ichan))
           channels_pb(idx)  = 0
           lprofiles_pb(idx) = lprofiles(ichan)
           idx = idx + 1
         End Do
       End If
     End Do

     Allocate(auxrad(itan_r)%tau(rays(itan_r,1)%nlevels,nsubchannels), &
         stat = alloc_status(1))
     Allocate(auxrad(itan_r)%opdp_ref(rays(itan_r,1)%nlevels,nsubchannels), &
         stat = alloc_status(2))
     Allocate(auxrad(itan_r)%layer(rays(itan_r,1)%nlevels,nsubchannels), &
         stat = alloc_status(3))

     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of pencil beam data")' )
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
        Return
     End If

     Call rtlimb_calcpencilbeam(                      &
            errorstatus,                              & ! out
            nsubchannels,                             & ! in
            nprofiles,                                & ! in
            rays(itan_r,1)%nlevels,                   & ! in
            channels_pb,                              & ! in
            lprofiles_pb,                             & ! in
            rays(itan_r,:),                           & ! in
            geoms(itan_r,:),                          & ! in
            coef,                                     & ! in
            auxrad(itan_r),                           & ! out
            radiance_pb )                               ! out


     If ( Any( errorstatus(:) == errorstatus_fatal ) ) Then
        If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
        Return
     End If

     If( coef%fmv_max_nsc > 1 )Then
       idx = 1
       Do ichan = 1, nchannels
         If( lradcl(ichan,itan) )Then
           radcl(ichan,itan) = 0.0_jprb
           Do ischan = 1, coef%ff_nsc(channels(ichan))
             radcl(ichan,itan) = radcl(ichan,itan)                  &
               + radcl_sub(idx,itan) * coef%ff_wsc(ischan, channels(ichan))
             idx = idx + 1
           End Do
         End If
       End Do
     Else
       radcl(:,itan)    = radcl_sub(:,itan)
     End If 

  End Do

  !---------------------------------------------------
  ! 5. Field of view convolution (optional)
  !---------------------------------------------------

  If ( Present(radcl_tan) ) Then
     errMessage = 'FOV convolution (direct)...'
     Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

     radcl_tan(:,:) = badval
     Do ichan=1, nchannels

        If ( All ( .Not. lradcl(ichan, :) ) ) Cycle

        lv => limb_views(lprofiles(ichan))

        Call rtlimb_fov(                               &
                 errorstatus(lprofiles(ichan)),        & ! out
                 Count( lradcl(ichan,:) ),             & ! in 
                 lv%ntan,                              & ! in 
                 coef,                                 & ! in
                 Pack( zftan(lprofiles(ichan),:),      &
                       Mask = lradcl(ichan,:) ),       & ! in
                 ztan(lprofiles(ichan),1:lv%ntan),     & ! in
                 Pack( radcl(ichan,:),                 &
                       Mask = lradcl(ichan,:) ),       & ! in
                 lradcl_tan(ichan,1:lv%ntan),          & ! in
                 radcl_tan(ichan,1:lv%ntan))             ! out

       If ( errorstatus(lprofiles(ichan)) == errorstatus_fatal ) Then
         If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
         Return
       End If
     End Do  
   End If

  !======================
  !  Adjoint part
  !======================

  ztan_ad(:,:)      = 0.0_jprb
  zftan_ad(:,:)     = 0.0_jprb
  radcl_ad(:,:)     = 0.0_jprb
  radcl_sub_ad(:,:) = 0.0_jprb

  Do iprof = 1, nprofiles
    Do itan = 1, coef%nftan
      rays_ad(itan,iprof)%nlevels    = rays(itan,iprof)%nlevels
      rays_ad(itan,iprof)%ozone_data = rays(itan,iprof)%ozone_data
      Allocate( rays_ad(itan,iprof)%p( rays(itan,iprof)%nlevels ),        &
        stat = alloc_status(1) )
      Allocate( rays_ad(itan,iprof)%t( rays(itan,iprof)%nlevels ),        &
        stat = alloc_status(2) )
      Allocate( rays_ad(itan,iprof)%o3( rays(itan,iprof)%nlevels ),       &
         stat = alloc_status(3) )
      Allocate( rays_ad(itan,iprof)%q( rays(itan,iprof)%nlevels ),        &
         stat = alloc_status(4) )
      Allocate( rays_ad(itan,iprof)%z( rays(itan,iprof)%nlevels ),        &
         stat = alloc_status(5) )
      Allocate( rays_ad(itan,iprof)%cgt( rays(itan,iprof)%nlevels ),      &
         stat = alloc_status(6))
      Allocate( rays_ad(itan,iprof)%cgw( rays(itan,iprof)%nlevels ),      &
         stat = alloc_status(7))
      Allocate( geoms_ad(itan,iprof)%pth( rays(itan,iprof)%nlevels ),     &
         stat= alloc_status(8))

      If( Any(alloc_status /= 0) ) Then
         errorstatus = errorstatus_fatal
         Write( errMessage, '( "allocation of adjoint rays")' ) 
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Stop
      End If

      rays_ad(itan,iprof)%t(:)    = 0.0_jprb
      rays_ad(itan,iprof)%o3(:)   = 0.0_jprb
      rays_ad(itan,iprof)%q(:)    = 0.0_jprb
      rays_ad(itan,iprof)%z(:)    = 0.0_jprb
      rays_ad(itan,iprof)%cgt(:)  = 0.0_jprb
      rays_ad(itan,iprof)%cgw(:)  = 0.0_jprb
      geoms_ad(itan,iprof)%pth(:) = 0.0_jprb
    End Do
  End Do

  !---------------------------------------------------
  ! AD.5. Field of view convolution
  !---------------------------------------------------

  errMessage = 'FOV convolution (adjoint)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)


  Do ichan = 1, nchannels

     If ( All ( .Not. lradcl(ichan, :) ) ) Cycle

     lv => limb_views(lprofiles(ichan))

     nftans_ok = Count(lradcl(ichan,:))
     iftans_ok(1:nftans_ok) = Pack( icount, Mask = lradcl(ichan,:) )
     zftan_dum_ad(1:nftans_ok) = &
       zftan_ad(lprofiles(ichan),iftans_ok(1:nftans_ok))
     radcl_dum_ad(1:nftans_ok) = &
       radcl_ad(ichan,iftans_ok(1:nftans_ok))
 
     Call rtlimb_fov_ad(                                         &
              errorstatus(lprofiles(ichan)),                     & ! in
              nftans_ok,                                         & ! in 
              lv%ntan,                                           & ! in 
              coef,                                              & ! in
              zftan(lprofiles(ichan),iftans_ok(1:nftans_ok)),    & ! in
              zftan_dum_ad(1:nftans_ok),                         & ! inout
              ztan(lprofiles(ichan),1:lv%ntan),                  & ! in
              ztan_ad(lprofiles(ichan),1:lv%ntan),               & ! inout
              radcl(ichan,iftans_ok(1:nftans_ok)),               & ! in
              radcl_dum_ad(1:nftans_ok),                         & ! inout
              lradcl_tan(ichan,1:lv%ntan),                       & ! in
              radcl_tan_ad(ichan,1:lv%ntan))                       ! in
     If ( errorstatus(lprofiles(ichan)) == errorstatus_fatal ) Then
       If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
       Return
     End If
     zftan_ad(lprofiles(ichan),iftans_ok(1:nftans_ok)) = &
       zftan_dum_ad(1:nftans_ok) 
     radcl_ad(ichan,iftans_ok(1:nftans_ok)) = &
       radcl_dum_ad(1:nftans_ok)
  End Do 

  !---------------------------------------------------
  ! AD.3. Assign memory for pencil beam calculations
  !---------------------------------------------------

  radiance_pb_ad % bt_clear => p__btclear_ad(1:nsubchannels)

  !------------------------------------------------------
  ! AD.4. Loop through fixed tangent pressures and calculate pencil beam rad.
  !------------------------------------------------------

  ! AD.4.3  Loop through fixed tangent pressures and calculate
  !------------------------------------------------------

  errMessage = 'Pencil beam RT calculations (adjoint)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  Do itan = coef % nftan, 1, -1
     itan_r = coef%nftan + 1 - itan

!     Write(*,'(A,I3,A,I3,A,F8.3,A)') ' Calculating auxilliary ray',&
!                itan, ' of', coef%nftan, ' : ', &
!                coef%ref_prfl_p( coef%iftan(itan_r) ),' hPa'

     If ( All( .Not. lradcl(:, itan) ) ) Cycle

     idx = 1
     Do ichan = 1, nchannels
       If( lradcl(ichan,itan) )Then
         Do ischan = 1, coef%ff_nsc(channels(ichan))
           channels_pb(idx)  = coef%ff_isc(ischan, channels(ichan))
           lprofiles_pb(idx) = lprofiles(ichan)
           idx = idx + 1
         End Do
       Else
         Do ischan = 1, coef%ff_nsc(channels(ichan))
           channels_pb(idx)  = 0
           lprofiles_pb(idx) = lprofiles(ichan)
           idx = idx + 1
         End Do
       End If
     End Do

     radiance_pb %clear   => radcl_sub(:,itan)
     radiance_pb_ad%clear => radcl_sub_ad(:,itan)

     If( coef%fmv_max_nsc > 1 )Then
       idx = 1
       Do ichan = 1, nchannels
         If( lradcl(ichan,itan) )Then
           Do ischan = 1, coef%ff_nsc(channels(ichan))
             radcl_sub_ad(idx,itan) = radcl_sub_ad(idx,itan) &
               + radcl_ad(ichan,itan) * coef%ff_wsc(ischan, channels(ichan))
             idx = idx + 1
           End Do
           radcl_ad(ichan,itan) = 0.0_jprb
         End If
       End Do
     Else
       radcl_sub_ad(:,itan) = radcl_ad(:,itan)
       radcl_ad(:,itan)     = 0.0_jprb
     End If 

     Call rtlimb_calcpencilbeam_ad(                   &
            errorstatus,                              &
            nsubchannels,                             & ! in
            nprofiles,                                & ! in
            rays(itan_r,1)%nlevels,                   & ! in
            channels_pb,                              & ! in
            lprofiles_pb,                             & ! in
            rays(itan_r,:),                           & ! in
            rays_ad(itan_r,:),                        & ! inout
            geoms(itan_r,:),                          & ! in
            geoms_ad(itan_r,:),                       & ! inout
            coef,                                     & ! in
            .False.,                                  & ! in
            auxrad(itan_r),                           & ! in
            radiance_pb ,                             & ! inout
            radiance_pb_ad)                             ! in

     If ( Any( errorstatus(:) == errorstatus_fatal ) ) Then
        If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
        Return
     End If

     Deallocate(auxrad(itan_r)%tau, stat = alloc_status(1))
     Deallocate(auxrad(itan_r)%opdp_ref, stat = alloc_status(2))
     Deallocate(auxrad(itan_r)%layer, stat = alloc_status(3))

     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "deallocation of pencil beam data")' )
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
        Return
     End If

  End Do

  ! AD.4.1  Convert tangent pressures to tangent heights
  !--------------------------------------------------

  Do iprof = 1, nprofiles
    lv => limb_views(iprof)
    If ( lv%ltan_pres ) Then
      ntans_ok = Count( lv%p_tan(1:lv%ntan) /= badval )
      If ( ntans_ok == 0 ) Cycle
      idx = 1
      Do itan = 1, lv%ntan
        If ( lv%p_tan(itan) /= badval ) Then
          itans_ok(idx) = itan
          idx = idx + 1
        End If
      End Do

      pftan_ad(iprof,:)   = 0.0_jprb
      lev_tan_ad(iprof,:) = 0.0_jprb
      lev_tan_ad_dum(:)   = 0.0_jprb
  
      Call rtlimb_intex_ad(                    &
             coef%nftan,                       &
             ntans_ok,                         &
             Log(pftan(iprof,:)),              &
             pftan_ad(iprof,:),                &
             Log(lv%p_tan(itans_ok(1:ntans_ok))),  &
             lev_tan_ad_dum(1:ntans_ok),       &
             zftan(iprof,:),                   & 
             zftan_ad(iprof,:),                & 
             ztan_ad( iprof, itans_ok(1:ntans_ok)))
      lev_tan_ad(iprof,itans_ok(1:ntans_ok)) =      &
         lev_tan_ad_dum(1:ntans_ok)                 &
         / lv%p_tan(itans_ok(1:ntans_ok))
    Else
      lev_tan_ad(iprof,1:lv%ntan) = ztan_ad(iprof,1:lv%ntan)
    End If
  End Do

  !----------------------------------------------------
  ! AD.2. Store heights of selected fixed pressure levels
  !----------------------------------------------------

  Do itan = coef % nftan, 1, -1
    Do iprof = 1, nprofiles
      rays_ad(itan,iprof)%z( coef % iftan(itan) )  =        &
         rays_ad(itan,iprof)%z( coef % iftan(itan) )        &
                                   + zftan_ad(iprof,coef%nftan-itan+1)
    End Do
  End Do

  !------------------------------------------
  ! AD.1. Perform raytracing
  !------------------------------------------

  errMessage = 'Raytracing (adjoint)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  If ( nhoriz == 1 ) Then

  ! AD.1.1 1d case (ignoring gradients)
  !--------------------------------------------------
    Call rtlimb_traceray_1d_ad(    &
           errorstatus,            & ! out
           coef%id_inst,           & ! in
           nprofiles,              & ! in
           coef%nlevels/2+1,       & ! in
           coef%nftan,             & ! in
           coef%iftan,             & ! in
           lcalc_z,                & ! in
           profiles,               & ! in
           profiles_ad,            & ! inout
           rays,                   & ! in
           rays_ad,                & ! inout
           geoms,                  & ! in
           geoms_ad )                ! inout
  Else

  ! 1.2 2d case 
  !--------------------------------------------------
    Call rtlimb_traceray_2d_ad( &
           errorstatus,         & ! out
           coef%id_inst,        & ! in
           nprofiles,           & ! in
           nhoriz,              & ! in
           coef%nlevels/2+1,    & ! in 
           ntan,                & ! in
           coef%nftan,          & ! in
           coef%iftan,          & ! in
           lcalc_z,             & ! in
           profiles,            & ! in
           profiles_ad,         & ! inout
           limb_views,          & ! in 
           rays,                & ! in
           rays_ad,             & ! inout
           geoms,               & ! in
           geoms_ad )             ! inout

  End If

  If ( Any(errorstatus(1:nprofiles) == errorstatus_fatal) ) Then
    Write( errMessage, '( "Raytracing error for ad")') 
    Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
    If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)
    Return
  End If

  !---------------------------------------------------
  ! 6. Deallocate memory for pencil beam radiances
  !---------------------------------------------------

  Do iprof = 1, nprofiles
    Do itan = 1, coef%nftan
      Call rtlimb_prof_dealloc(rays(itan,iprof), alloc_status(1))
      Deallocate( geoms(itan,iprof)%pth, stat= alloc_status(2))

      If(     alloc_status(1) /= errorstatus_success &
         .Or. alloc_status(2) /= 0 ) Then
         errorstatus = errorstatus_fatal
         Write( errMessage, '( "deallocation of rays")' ) 
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Stop
      End If
    End Do
  End Do

  Do iprof = 1, nprofiles
    Do itan = 1, coef%nftan
      Call rtlimb_prof_dealloc(rays_ad(itan,iprof), alloc_status(1))
      Deallocate( geoms_ad(itan,iprof)%pth, stat= alloc_status(2))

      If(     alloc_status(1) /= errorstatus_success &
         .Or. alloc_status(2) /= 0 ) Then
         errorstatus = errorstatus_fatal
         Write( errMessage, '( "deallocation of adjoint rays")' ) 
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Stop
      End If
    End Do
  End Do

  Deallocate(radcl_sub, stat= alloc_status(1))
  Deallocate(radcl_sub_ad, stat= alloc_status(2))
  Deallocate(p__btclear, stat= alloc_status(3))
  Deallocate(p__btclear_ad, stat= alloc_status(4))
  Deallocate(channels_pb, stat= alloc_status(5))
  Deallocate(lprofiles_pb, stat= alloc_status(6))
  
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "deallocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)

     Return
  End If

  If (lhook) Call dr_hook('RTLIMB_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_ad
