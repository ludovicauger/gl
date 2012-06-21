!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_tl(&
     errorstatus, & ! out
     nchannels,   & ! in
     nprofiles,   & ! in
     nhoriz,      & ! in
     ntan,        & ! in
     channels,    & ! in
     lprofiles,   & ! in
     lcalc_z,     & ! in
     profiles,    & ! inout (out for z info)
     profiles_tl, & ! inout
     limb_views,  & ! in
     lev_tan_tl,  & ! in
     coef,        & ! in
     lradcl_tan,  & ! in
     radcl_tan,   & ! out
     radcl_tan_tl)  ! out

  ! Description:
  ! TL subroutine to calculate limb radiances for a given
  ! range of tangent heights for a number of profiles,
  ! given coefficient information.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! Original  Dec 2003 (Niels Bormann)
  !           Dec 2005 N. Bormann: Modifications for 2d + MLS
  !--------------------------------------------------------

  Use rtlimb_const, Only :  &
        errorstatus_info,   &
        errorstatus_success,&
        errorstatus_fatal

  Use rtlimb_types, Only :     &
       rtlimb_coef,            &
       profile_Type,           &
       geometry_Type,          &
       radiance_Type,          &
       radiance_aux,           &
       limb_geometry

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_errorreport.h"
#include "rtlimb_traceray_1d_tl.h"
#include "rtlimb_traceray_2d_tl.h"
#include "rtlimb_intex.h"
#include "rtlimb_intex_tl.h"
#include "rtlimb_setpbmask.h"
#include "rtlimb_calcpencilbeam_tl.h"
#include "rtlimb_fov.h"
#include "rtlimb_fov_tl.h"
#include "rtlimb_prof_dealloc.h"

  !subroutine arguments:

  Integer(Kind=jpim),  Intent(out)  :: errorstatus(nprofiles)	! return flag
  Integer(Kind=jpim),  Intent(in)   :: nchannels! Number of output radiances
                                                !  (= channels used * profiles)
                                                ! One rad per tan hgt.
  Integer(Kind=jpim),  Intent(in)   :: nprofiles! Number of profiles
  Integer(Kind=jpim),  Intent(in)   :: nhoriz   ! Number of profs in horiz.
  Integer(Kind=jpim),  Intent(in)   :: ntan   ! Maximum number of tngt hgts  
  Integer(Kind=jpim),  Intent(in)   :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),  Intent(in)   :: lprofiles(nchannels)! Profiles indices
  Logical,             Intent(in)   :: lcalc_z  ! Calculation of 
                                                ! geometric height required?
  Type(profile_Type),  Intent(inout):: profiles(nhoriz,nprofiles)!Profiles
  Type(profile_Type),  Intent(inout):: profiles_tl(nhoriz,nprofiles) 
  Type(limb_geometry), Intent(in), Target :: limb_views(nprofiles) ! Tangent point description etc.
  Real(Kind=jprb),     Intent(in)   :: lev_tan_tl(nprofiles,ntan)
  Type(rtlimb_coef),   Intent(in)   :: coef                ! RT Coefficients
  Logical,             Intent(in)   :: lradcl_tan(nchannels, ntan) ! Calculation required?
  Real(Kind=jprb),     Intent(inout):: radcl_tan(nchannels,ntan) ! radiances 
  Real(Kind=jprb),     Intent(out)  :: radcl_tan_tl(nchannels,ntan)


  ! local variables

  Real(Kind=jprb)    :: zftan(nprofiles,coef%nftan) ! List of fixed tangent 
                                                 ! heights processed
  Real(Kind=jprb)    :: zftan_tl(nprofiles,coef%nftan) 
  Real(Kind=jprb)    :: pftan(nprofiles,coef%nftan) ! List of aux. tangent
                                                     ! pressures
  Real(Kind=jprb)    :: pftan_tl(nprofiles,coef%nftan) 

  Real(Kind=jprb)    :: ztan(nprofiles,ntan)! Tangent heights
  Real(Kind=jprb)    :: ztan_tl(nprofiles,ntan)
  Real(Kind=jprb)    :: ztan_dum(ntan)
  Real(Kind=jprb)    :: ztan_dum_tl(ntan)

  Real(Kind=jprb)    :: radcl(nchannels,coef%nftan)! Pencil beam radiances
  Real(Kind=jprb)    :: radcl_tl(nchannels,coef%nftan)
  Real(Kind=jprb), Allocatable, Target :: radcl_sub(:,:)! Sub-channel pencil beam radiances
  Real(Kind=jprb), Allocatable, Target :: radcl_sub_tl(:,:)

  ! Arrays for memory assignments
  Real(Kind=jprb), Allocatable, Target  :: p__tau  (:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__layer(:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__opdp (:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__btclear(:)
  Real(Kind=jprb), Allocatable, Target  :: p__btclear_tl(:)

  Type(profile_Type) :: rays(coef%nftan,nprofiles) ! All pencil beam rays
  Type(profile_Type) :: rays_tl(coef%nftan,nprofiles)
  Type(geometry_Type):: geoms(coef%nftan,nprofiles)! Additional path info
  Type(geometry_Type):: geoms_tl(coef%nftan,nprofiles)
  Type(radiance_aux) :: auxrad
  Type(radiance_Type):: radiance_pb ! pencil beam radiances [rad. units and K]
  Type(radiance_Type):: radiance_pb_tl
  Type(limb_geometry), Pointer :: lv

  Integer(Kind=jpim), Allocatable :: channels_pb(:)
  Integer(Kind=jpim), Allocatable :: lprofiles_pb(:)
  Logical            :: lradcl(nchannels,coef%nftan)

  Integer(Kind=jpim)  :: nsubchannels
  Integer(Kind=jpim)  :: itan
  Integer(Kind=jpim)  :: itans_ok(ntan)
  Integer(Kind=jpim)  :: ntans_ok
  Integer(Kind=jpim)  :: itan_r
  Integer(Kind=jpim)  :: iprof
  Integer(Kind=jpim)  :: ichan
  Integer(Kind=jpim)  :: ischan
  Integer(Kind=jpim)  :: idx

  Integer(Kind=jpim) :: alloc_status(9)	     ! memory allocation status
  Character (len=80) :: errMessage
  Character (len=12) :: NameOfRoutine = 'rtlimb_tl'

  Real(Kind=jprb)    :: zhook_handle

!=====================================================

  !----------------------------------------------------
  ! 0. Initialise
  !----------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_TL',0,zhook_handle)
  errorstatus(:)     = errorstatus_success
  alloc_status(:)    = 0
  radcl_tan(:,:)     = badval
  radcl_tan_tl(:,:)  = 0.0_jprb
  lradcl(:,:)        = .True.

  nsubchannels    = 0
  Do ichan = 1, nchannels
    nsubchannels = nsubchannels + coef%ff_nsc(channels(ichan))
  End Do
  Allocate(radcl_sub(nsubchannels, coef%nftan), stat= alloc_status(1))
  Allocate(radcl_sub_tl(nsubchannels, coef%nftan), stat= alloc_status(2))
  Allocate(p__tau(coef%nlevels, nsubchannels), stat= alloc_status(3))
  Allocate(p__layer(coef%nlevels, nsubchannels), stat= alloc_status(4))
  Allocate(p__opdp(coef%nlevels, nsubchannels), stat= alloc_status(5))
  Allocate(p__btclear(nsubchannels), stat= alloc_status(6))
  Allocate(p__btclear_tl(nsubchannels), stat= alloc_status(7))
  Allocate(channels_pb(nsubchannels), stat= alloc_status(8))
  Allocate(lprofiles_pb(nsubchannels), stat= alloc_status(9))
  
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "allocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)

     Return
  End If
  
  !------------------------------------------
  ! 1. Perform raytracing for given profiles
  !------------------------------------------

  errMessage = 'Raytracing (TL)...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  If ( nhoriz == 1 ) Then

  ! 1.1 1d case (ignoring gradients)
  !--------------------------------------------------
    Call rtlimb_traceray_1d_tl( &
           errorstatus,         & ! out
           coef%id_inst,        & ! in
           nprofiles,           & ! in
           coef%nlevels/2+1,    & ! in 
           coef%nftan,          & ! in
           coef%iftan,          & ! in
           lcalc_z,             & ! in
           profiles,            & ! in
           profiles_tl,         & ! in
           rays,                & ! out
           rays_tl,             & ! out
           geoms,               & ! out
           geoms_tl )             ! out
 
  Else
  ! 1.2 2d case 
  !--------------------------------------------------
    Call rtlimb_traceray_2d_tl( &
           errorstatus,         & ! out
           coef%id_inst,        & ! in
           nprofiles,           & ! in
           nhoriz,              & ! in
           coef%nlevels/2+1,    & ! in 
           ntan,                & ! in
           coef%nftan,          & ! in
           coef%iftan,          & ! in
           lcalc_z,             & ! in
           profiles,            & ! inout
           profiles_tl,         & ! inout
           limb_views,          & ! in 
           rays,                & ! out
           rays_tl,             & ! out
           geoms,               & ! out
           geoms_tl )             ! out

  End If

  If ( Any(errorstatus(:) == errorstatus_fatal) ) Then
    Write( errMessage, '( "Raytracing error")') 
    Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
    If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)
    Return
  End If

  !----------------------------------------------------
  ! 2. Store heights of selected fixed pressure levels
  !----------------------------------------------------

  Do itan = coef % nftan, 1, -1
    Do iprof = 1, nprofiles
      zftan(iprof,coef%nftan-itan+1)    &
        = rays(itan,iprof)%z( coef % iftan(itan) ) 
      zftan_tl(iprof,coef%nftan-itan+1) &
        = rays_tl(itan,iprof)%z( coef % iftan(itan) ) 
      pftan(iprof,coef%nftan+1-itan) = rays(itan,iprof)%p( coef % iftan(itan) )
      pftan_tl(iprof,coef%nftan+1-itan) = 0.0_jprb
    End Do
  End Do

  !---------------------------------------------------
  ! 3. Assign memory for pencil beam calculations
  !---------------------------------------------------

  radiance_pb % bt_clear    => p__btclear(1:nsubchannels)
  radiance_pb_tl % bt_clear => p__btclear_tl(1:nsubchannels)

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
      Call rtlimb_intex_tl(                                   &
             coef%nftan,                                      &
             ntans_ok,                                        &
             Log(pftan(iprof,:)),                             &
             pftan_tl(iprof,:)/pftan(iprof,:),                &
             Log(lv%p_tan(itans_ok(1:ntans_ok))),&
             lev_tan_tl(iprof,itans_ok(1:ntans_ok))           & 
               /lv%p_tan(itans_ok(1:ntans_ok)),&
             zftan(iprof,:),                                  & 
             zftan_tl(iprof,:),                               & 
             ztan_dum(1:ntans_ok),                            &
             ztan_dum_tl(1:ntans_ok))
      ztan( iprof, itans_ok(1:ntans_ok))    = ztan_dum(1:ntans_ok)
      ztan_tl( iprof, itans_ok(1:ntans_ok)) = ztan_dum_tl(1:ntans_ok)
    Else
      ztan(iprof,1:lv%ntan)    = lv%z_tan(1:lv%ntan)
      ztan_tl(iprof,1:lv%ntan) = lev_tan_tl(iprof,1:lv%ntan)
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

  errMessage = 'Pencil beam RT calculations...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  Do itan = 1, coef%nftan
     itan_r = coef%nftan + 1 - itan

!     Write(*,'(A,I3,A,I3,A,F8.3,A)') ' Calculating auxilliary ray',&
!                itan, ' of', coef%nftan, ' : ', &
!                coef%ref_prfl_p( coef%iftan(itan_r) ),' hPa'

     If ( All( .Not. lradcl(:, itan) ) ) Then
        radcl(:,itan)    = badval
        radcl_tl(:,itan) = 0.0_jprb
        Cycle
     End If

     radiance_pb%clear    => radcl_sub(:,itan)
     radiance_pb_tl%clear => radcl_sub_tl(:,itan)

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

     auxrad%tau      => p__tau(1:rays(itan_r,1)%nlevels,1:nsubchannels)
     auxrad%opdp_ref => p__opdp(1:rays(itan_r,1)%nlevels,1:nsubchannels)
     auxrad%layer    => p__layer(1:rays(itan_r,1)%nlevels,1:nsubchannels)

     Call rtlimb_calcpencilbeam_tl(     &
        errorstatus,                    & ! out
        nsubchannels,                   & ! in
        nprofiles,                      & ! in
        rays(itan_r,1)%nlevels,         & ! in
        channels_pb,                    & ! in
        lprofiles_pb,                   & ! in
        rays(itan_r,:),                 & ! in
        rays_tl(itan_r,:),              & ! in
        geoms(itan_r,:),                & ! in
        geoms_tl(itan_r,:),             & ! in
        coef,                           & ! in
        auxrad,                         & ! inout
        radiance_pb ,                   & ! inout
        radiance_pb_tl)                   ! out

     If ( Any( errorstatus(:) == errorstatus_fatal ) ) Then
        If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)
        Return
     End If

     If( coef%fmv_max_nsc > 1 )Then
       idx = 1
       Do ichan = 1, nchannels
         If( lradcl(ichan,itan) )Then
           radcl(ichan,itan) = 0.0_jprb
           radcl_tl(ichan,itan) = 0.0_jprb
           Do ischan = 1, coef%ff_nsc(channels(ichan))
             radcl(ichan,itan) = radcl(ichan,itan)                  &
               + radcl_sub(idx,itan) * coef%ff_wsc(ischan, channels(ichan))
             radcl_tl(ichan,itan) = radcl_tl(ichan,itan)            &
               + radcl_sub_tl(idx,itan) * coef%ff_wsc(ischan, channels(ichan))
             idx = idx + 1
           End Do
         End If
       End Do
     Else
       radcl(:,itan)    = radcl_sub(:,itan)
       radcl_tl(:,itan) = radcl_sub_tl(:,itan)
     End If 

  End Do

  !---------------------------------------------------
  ! 5. Field of view convolution
  !---------------------------------------------------

  errMessage = 'FOV convolution...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  Do ichan=1, nchannels

     If ( All ( .Not. lradcl(ichan, :) ) ) Cycle

     lv => limb_views(lprofiles(ichan))

     ! Calculate FOV convolved radiances for convenience, not required
     Call rtlimb_fov(                              &
              errorstatus(lprofiles(ichan)),       & ! in
              Count(lradcl(ichan,:)),              & ! in 
              lv%ntan,                             & ! in 
              coef,                                & ! in
              Pack( zftan(lprofiles(ichan),:),     &
                    Mask = lradcl(ichan,:) ),      & ! in
              ztan(lprofiles(ichan),1:lv%ntan),    & ! in
              Pack( radcl(ichan,:),                &
                    Mask = lradcl(ichan,:) ),      & ! in
              lradcl_tan(ichan,1:lv%ntan),         & ! in
              radcl_tan(ichan,1:lv%ntan))            ! out

     If ( errorstatus(lprofiles(ichan)) == errorstatus_fatal ) Then
       If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)
       Return
     End If
     Call rtlimb_fov_tl(                           &
              errorstatus(lprofiles(ichan)),       & ! in
              Count(lradcl(ichan,:)),              & ! in 
              lv%ntan,                             & ! in 
              coef,                                & ! in
              Pack( zftan(lprofiles(ichan),:),     &
                    Mask = lradcl(ichan,:) ),      & ! in
              Pack( zftan_tl(lprofiles(ichan),:),  &
                    Mask = lradcl(ichan,:) ),      & ! in
              ztan(lprofiles(ichan),1:lv%ntan),    & ! in
              ztan_tl(lprofiles(ichan),1:lv%ntan), & ! in
              Pack( radcl(ichan,:),                &
                    Mask = lradcl(ichan,:) ),      & ! in
              Pack( radcl_tl(ichan,:),             &
                    Mask = lradcl(ichan,:) ),      & ! in
              lradcl_tan(ichan,1:lv%ntan),         & ! in
              radcl_tan_tl(ichan,1:lv%ntan))         ! out
     If ( errorstatus(lprofiles(ichan)) == errorstatus_fatal ) Then
       If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)
       Return
     End If

  End Do  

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
      Call rtlimb_prof_dealloc(rays_tl(itan,iprof), alloc_status(1))
      Deallocate( geoms_tl(itan,iprof)%pth, stat= alloc_status(2))

      If(     alloc_status(1) /= errorstatus_success &
         .Or. alloc_status(2) /= 0 ) Then
         errorstatus = errorstatus_fatal
         Write( errMessage, '( "deallocation of tl-rays")' ) 
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Stop
      End If
    End Do
  End Do

  Deallocate(radcl_sub, stat= alloc_status(1))
  Deallocate(radcl_sub_tl, stat= alloc_status(2))
  Deallocate(p__tau, stat= alloc_status(3))
  Deallocate(p__layer, stat= alloc_status(4))
  Deallocate(p__opdp, stat= alloc_status(5))
  Deallocate(p__btclear, stat= alloc_status(6))
  Deallocate(p__btclear_tl, stat= alloc_status(7))
  Deallocate(channels_pb, stat= alloc_status(8))
  Deallocate(lprofiles_pb, stat= alloc_status(9))
 
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "deallocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)

     If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)

     Return
  End If

  If (lhook) Call dr_hook('RTLIMB_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_tl
