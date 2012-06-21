!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb(   &
     errorstatus,    & ! out
     nchannels,      & ! in
     nprofiles,      & ! in
     nhoriz,         & ! in
     ntan,           & ! in
     channels,       & ! in
     lprofiles,      & ! in
     lcalc_z,        & ! in
     profiles,       & ! inout (out for z info)
     limb_views,     & ! in
     coef,           & ! in
     lradcl_tan,     & ! in
     radcl_tan)        ! out

  ! Description:
  ! Subroutine to calculate limb radiances for a given
  ! set of tangent heights for a number of situations,
  ! given coefficient information. The routine calculates
  ! a number of pencil beam radiances for the rays stored
  ! in "rays" and geoms", and then performs a field of view
  ! convolution. If 2d-information is provided (nhoriz > 1),
  ! then element 1 is furthest away from the satellite.
  !
  ! rtlimb is the only routine which distinguishes between
  ! channels (corresponding to observations) and sub-channels
  ! which are needed to use several transmittance parameterisations
  ! for one channel. All other routines work on these sub-channels
  ! only. The link is made through the coefficient structure
  ! (entries fmv_nobs, fmv_max_nsc, ff_nsc, ff_isc, ff_wsc).
  !
  ! NOTE: For 2-d, variation in tangent pressure or height is NOT fully
  !       implemented. To do so, requires alterations in rtlimb_traceray_2d_tl
  !       to calculate the corresponding variations in tangent point drift,
  !       which then need to be passed to calc_pathcg_2d. Neglecting the
  !       corresponding variations in tangent point drift causes only small
  !       errors in the TL, and TL and AD are consistent currently also for
  !       tangent pressre/height variations. So, it may well be ok to use
  !       things as they are.
  !
  ! Method:
  ! Eyre J.R. 1991 A fast radiative transfer model for satellite sounding 
  ! systems.  ECMWF Research Dept. Tech. Memo. 176 (available from the 
  ! librarian at ECMWF).
  !
  ! Saunders R.W., M. Matricardi and P. Brunel 1999 An Improved Fast Radiative 
  ! Transfer Model for Assimilation of Satellite Radiance Observations. 
  ! QJRMS, 125, 1407-1425. 
  !
  ! Bormann, N., M. Matricardi and S. Healy 2004: RTMIPAS: A fast radiative
  !   transfer mdoel for the assimilation of infrared limb radiances from
  !   MIPAS. ECMWF Tech. Memo. 436, pp 49.
  !  
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! Original  Nov 2003 (Niels Bormann)
  !           Dec 2005 N. Bormann: Modifications for 2d + MLS
  !--------------------------------------------------------

  Use rtlimb_const, Only :  &
        errorstatus_success,&
        errorstatus_fatal,  &
        errorstatus_info

  Use mod_rtlimb_cparam, Only:   &
        badval

  Use rtlimb_types, Only :  &
        rtlimb_coef,        &
        profile_Type,       &
        geometry_Type,      &
        radiance_Type,      &
        radiance_aux,       &
        limb_geometry

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_errorreport.h"
#include "rtlimb_traceray_1d.h"
#include "rtlimb_traceray_2d.h"
#include "rtlimb_intex.h"
#include "rtlimb_setpbmask.h"
#include "rtlimb_calcpencilbeam.h"
#include "rtlimb_fov.h"
#include "rtlimb_prof_dealloc.h"

  ! subroutine arguments:

  Integer(Kind=jpim),  Intent(out)   :: errorstatus(nprofiles)	! return flag
  Integer(Kind=jpim),  Intent(in)    :: nchannels  ! Number of output radiances
                                               !  (= channels used * profiles) 
                                               ! One rad per tan hgt.
  Integer(Kind=jpim),  Intent(in)    :: nprofiles  ! Number of situations
  Integer(Kind=jpim),  Intent(in)    :: nhoriz     ! Number of profs in horiz.
  Integer(Kind=jpim),  Intent(in)    :: ntan   ! Maximum number of tngt hgts
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)! Profiles indices
  Logical,             Intent(in)    :: lcalc_z  ! Calculation of 
                                                 ! geometric height required?
  Type(profile_Type),  Intent(inout) :: profiles(nhoriz,nprofiles) ! Profile data
  Type(limb_geometry), Intent(in), Target :: limb_views(nprofiles) ! Tangent point description etc.
  Type(rtlimb_coef),   Intent(in)    :: coef                ! RT Coefficients

  Logical,             Intent(in)    :: lradcl_tan(nchannels, ntan) ! Calculation required?
  Real(Kind=jprb),     Intent(inout) :: radcl_tan(nchannels,ntan) ! radiances 


  ! local variables

  Real(Kind=jprb)  :: radcl(nchannels,coef%nftan)! Pencil beam radiances
  Real(Kind=jprb), Allocatable, Target :: radcl_sub(:,:)! Sub-channel pencil beam radiances
  Real(Kind=jprb)         :: ztan(nprofiles,ntan)! Tangent heights
  Real(Kind=jprb)         :: ztan_dum(ntan)
  Real(Kind=jprb)         :: zftan(nprofiles,coef%nftan) ! List of aux. tangent
                                                         ! heights to calculate
  Real(Kind=jprb)         :: pftan(nprofiles,coef%nftan) ! List of aux. tangent
                                                         ! pressures
  ! Arrays for memory assignments
  Real(Kind=jprb), Allocatable, Target  :: p__tau  (:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__layer(:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__opdp (:,:)
  Real(Kind=jprb), Allocatable, Target  :: p__btclear(:)

  Type(profile_Type)  :: rays(coef%nftan,nprofiles) ! Atmospheric profiles
  Type(geometry_Type) :: geoms(coef%nftan,nprofiles)! Additional path info 
  Type(radiance_aux)  :: auxrad
  Type(radiance_Type) :: radiance_pb ! pencil beam radiances [rad. units and K]
  Type(limb_geometry), Pointer :: lv

  Integer(Kind=jpim), Allocatable  :: channels_pb(:)
  Integer(Kind=jpim), Allocatable  :: lprofiles_pb(:)
  Logical             :: lradcl(nchannels,coef%nftan)

  Integer(Kind=jpim)  :: nsubchannels
  Integer(Kind=jpim)  :: itan
  Integer(Kind=jpim)  :: itans_ok(ntan)
  Integer(Kind=jpim)  :: ntans_ok
  Integer(Kind=jpim)  :: itan_r
  Integer(Kind=jpim)  :: iprof
  Integer(Kind=jpim)  :: ischan
  Integer(Kind=jpim)  :: ichan
  Integer(Kind=jpim)  :: idx

  Integer(Kind=jpim)  :: alloc_status(7)	   ! memory allocation status
  Character (len=80)  :: errMessage
  Character (len=6)   :: NameOfRoutine = 'rtlimb'

  Real(Kind=jprb)     :: zhook_handle

!================================================================

  !----------------------------------------------------
  ! 0. Initialise
  !----------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB',0,zhook_handle)
  alloc_status(:) = 0
  radcl_tan(:,:)  = badval
  lradcl(:,:)     = .True.

  nsubchannels    = 0
  Do ichan = 1, nchannels
    nsubchannels = nsubchannels + coef%ff_nsc(channels(ichan))
  End Do
  Allocate(radcl_sub(nsubchannels, coef%nftan), stat= alloc_status(1))
  Allocate(p__tau(coef%nlevels, nsubchannels), stat= alloc_status(2))
  Allocate(p__layer(coef%nlevels, nsubchannels), stat= alloc_status(3))
  Allocate(p__opdp(coef%nlevels, nsubchannels), stat= alloc_status(4))
  Allocate(p__btclear(nsubchannels), stat= alloc_status(5))
  Allocate(channels_pb(nsubchannels), stat= alloc_status(6))
  Allocate(lprofiles_pb(nsubchannels), stat= alloc_status(7))

  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "allocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)

     If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
     Return
  End If

  !----------------------------------------------------
  ! 1. Perform ray tracing 
  !----------------------------------------------------

  errMessage = 'Raytracing...'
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
    If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
    Return
  End If

  !----------------------------------------------------
  ! 2. Store heights of selected fixed pressure levels
  !----------------------------------------------------

  Do itan = coef%nftan, 1, -1
    Do iprof = 1, nprofiles
      zftan(iprof,coef%nftan+1-itan) = rays(itan,iprof)%z( coef % iftan(itan) )
      pftan(iprof,coef%nftan+1-itan) = rays(itan,iprof)%p( coef % iftan(itan) )
    End Do
  End Do

  !---------------------------------------------------
  ! 3. Assign memory for pencil beam calculations
  !---------------------------------------------------

  radiance_pb % bt_clear => p__btclear(1:nsubchannels)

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
             Log(lv%p_tan(itans_ok(1:ntans_ok))),   &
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

  errMessage = 'Pencil beam RT calculations...'
  Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

  Do itan = 1, coef%nftan 
     itan_r = coef%nftan + 1 - itan

!     Write(*,'(A,I3,A,I3,A,F8.3,A)') ' Calculating auxilliary ray',&
!                itan, ' of', coef%nftan, ' : ', &
!                coef%ref_prfl_p( coef%iftan(itan_r) ),' hPa'

     If ( All( .Not. lradcl(:,itan) ) ) Then
        radcl(:,itan)  = badval
        Cycle
     End If

     radiance_pb%clear => radcl_sub(:,itan)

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

     Call rtlimb_calcpencilbeam(errorstatus,        &
            nsubchannels,                           & ! in
            nprofiles,                              & ! in
            rays(itan_r,1)%nlevels,                 & ! in
            channels_pb,                            & ! in
            lprofiles_pb,                           & ! in
            rays(itan_r,:),                         & ! in
            geoms(itan_r,:),                        & ! in
            coef,                                   & ! in
            auxrad,                                 & ! out
            radiance_pb)                              ! out

     If ( Any( errorstatus(:) == errorstatus_fatal ) ) Then
        If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
        Return
     End If

     If( coef%fmv_max_nsc > 1 )Then
       idx = 1
       Do ichan = 1, nchannels
         If( lradcl(ichan,itan) )Then
           radcl(ichan,itan) = 0.0_jprb
           Do ischan = 1, coef%ff_nsc(channels(ichan))
             radcl(ichan,itan) = radcl(ichan,itan)            &
               + radcl_sub(idx,itan) * coef%ff_wsc(ischan, channels(ichan))
             idx = idx + 1
           End Do
         End If
       End Do
     Else
       radcl(:,itan) = radcl_sub(:,itan)
     End If 

  End Do

  !---------------------------------------------------
  ! 5. Field of view convolution
  !---------------------------------------------------

  If ( coef%nfov >= 3 ) Then
     errMessage = 'FOV convolution...'
     Call Rtlimb_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

     Do ichan=1, nchannels

        If ( All ( .Not. lradcl(ichan, :) ) ) Cycle
 
        lv => limb_views(lprofiles(ichan))

        Call rtlimb_fov(                            &
              errorstatus(lprofiles(ichan)),        & ! out
              Count(lradcl(ichan,:)),               & ! in 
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
         If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
         Return
       End If
     End Do  
  Else
    If ( coef%nftan /= ntan ) Then
       errMessage = 'Inconsistent settings for pencil beam output'
       Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
       errorstatus(:) = errorstatus_fatal
       If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
       Return
    End If

    radcl_tan(:,:) = radcl(:,:)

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
         If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
         Return
      End If
    End Do
  End Do

  Deallocate(radcl_sub, stat= alloc_status(1))
  Deallocate(p__tau, stat= alloc_status(2))
  Deallocate(p__layer, stat= alloc_status(3))
  Deallocate(p__opdp, stat= alloc_status(4))
  Deallocate(p__btclear, stat= alloc_status(5))
  Deallocate(channels_pb, stat= alloc_status(6))
  Deallocate(lprofiles_pb, stat= alloc_status(7))

  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "deallocation of auxilliary vars")' )
     Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)
     Return
  End If

  If (lhook) Call dr_hook('RTLIMB',1,zhook_handle)

  Return

End Subroutine rtlimb
