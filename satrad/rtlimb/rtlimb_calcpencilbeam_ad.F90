!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcpencilbeam_ad(&
     errorstatus,   & ! out
     nchannels,     & ! in
     nprofiles,     & ! in
     nray,          & ! in
     channels,      & ! in
     lprofiles,     & ! in
     rays,          & ! in
     rays_ad,       & ! inout
     geoms,         & ! in
     geoms_ad,      & ! inout
     coef,          & ! in
     switchrad,     & ! in
     auxrad,        & ! in
     radiancedata,  & ! inout
     radiancedata_ad) ! inout

  ! Description:
  ! TL routine to calculate limb radiances for a pencil beam, 
  ! given the path conditions in "rays" and "geoms".
  ! The routine calculates predictors for the transmittance 
  ! parameterisation, calculates transmittances, and does 
  ! the RT integration.
  !
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! Original  Jan 2003 (Niels Bormann)
  !=========================================================

  Use rtlimb_const, Only :   &
        errorstatus_success,&
        errorstatus_fatal

  Use rtlimb_types, Only :    &
        profile_Type,         &
        geometry_Type,        &
        rtlimb_coef,          &
        radiance_Type,        &
        predictors_Type,      &
        radiance_aux

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_errorreport.h"
#include "rtlimb_setpredictors.h"
#include "rtlimb_setpredictors_ad.h"
#include "rtlimb_transmit.h"
#include "rtlimb_transmit_ad.h"
#include "rtlimb_integrate.h"
#include "rtlimb_integrate_ad.h"

  ! arguments:

  Integer(Kind=jpim),             Intent(out)   :: errorstatus(nprofiles)	! return flag
  Integer(Kind=jpim),             Intent(in)    :: nchannels ! Number of output radiances
                                                  ! (= channels used*profiles) 
  Integer(Kind=jpim),             Intent(in)    :: nprofiles ! Number of profiles
  Logical,             Intent(in)    :: switchrad ! true if input is BT
  Integer(Kind=jpim),             Intent(in)    :: nray      ! Number of ray levels
  Integer(Kind=jpim),             Intent(in)    :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),             Intent(in)    :: lprofiles(nchannels)! Profiles indices
  Type(profile_Type),  Intent(in)    :: rays(nprofiles) ! Atmospheric profiles
  Type(profile_Type),  Intent(inout) :: rays_ad(nprofiles) 
  Type(geometry_Type), Intent(in)    :: geoms(nprofiles)! Additional path info 
  Type(geometry_Type), Intent(inout) :: geoms_ad(nprofiles)
  Type(rtlimb_coef),   Intent(in)    :: coef           ! RT Coefficients
  Type(radiance_aux),  Intent(in)    :: auxrad         ! Tau data
  Type(radiance_Type), Intent(inout) :: radiancedata   ! radiances [rad. units and K] 
  Type(radiance_Type), Intent(inout) :: radiancedata_ad   

  !local variables:

  Real(Kind=jprb)    :: tau_layer_ad( nray, nchannels )! transmittance
  Type(predictors_Type):: predictors(nprofiles)! predictors
  Type(predictors_Type):: predictors_ad(nprofiles)! predictors pert.
  Integer(Kind=jpim) :: levels( nray )
  Integer(Kind=jpim) :: i			! loop index

  Integer(Kind=jpim)              :: alloc_status(10)	! memory allocation status
  Character (len=80)   :: errMessage
  Character (len=24)   :: NameOfRoutine = 'rtlimb_calcpencilbeam_ad'

  Real(Kind=jprb) :: zhook_handle

  !- End of header --------------------------------------------------------

  ! Direct model

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM_AD',0,zhook_handle)

  errorstatus(:)  = errorstatus_success
  alloc_status(:) = 0

  !------------------------------------------------------------------
  ! 1. Set up index-pointers for the coefficients for the current
  ! ray (i=1 closest to satellite)
  !------------------------------------------------------------------

  Do i = 1, (nray-1)/2 + 1
    levels(i) = i
  End Do
  Do i = (nray-1)/2 + 2, nray
    levels(i) = coef%nlevels-nray+i
  End Do

  Do i = 1, nprofiles

  !------------------------------------------
  ! 2. calculate transmittance path predictors
  !------------------------------------------

     predictors(i) % nlevels  = nray
     predictors(i) % nmixed   = coef % nmixed
     predictors(i) % nwater   = coef % nwater
     predictors(i) % nozone   = coef % nozone
     predictors(i) % nwvcont  = coef % nwvcont
     predictors(i) % nco2     = coef % nco2
     predictors(i) % ncloud   = 0 ! (can be set to 1 inside setpredictors)

     Allocate( predictors(i) % mixedgas( coef%nmixed , nray ),     &
         & stat= alloc_status(1))
     Allocate( predictors(i) % watervapour( coef%nwater , nray ),  &
         & stat= alloc_status(2))
     If( coef%nozone > 0 ) Then
        Allocate( predictors(i) % ozone( coef%nozone , nray ),     &
            & stat= alloc_status(3))
     End If
     If( coef%nwvcont > 0 ) Then
        Allocate( predictors(i) % wvcont( coef%nwvcont , nray ),   &
            & stat= alloc_status(5))
     End If
     If( Any(alloc_status /= 0) ) Then
       errorstatus(:) = errorstatus_fatal
       Write( errMessage, '( "allocation of predictors")' )
       Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
       If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM_AD',1,zhook_handle)
       Return
     End If

     Call rtlimb_setpredictors( &
            levels,             &   ! in
            rays(i),            &   ! in
            geoms(i),           &   ! in
            coef,               &   ! in
            predictors(i))          ! out

  End Do ! Profile loop

  !============================
  ! Adjoint model
  !============================

  Do i = 1, nprofiles
     predictors_ad(i) % nlevels  = predictors(i) % nlevels
     predictors_ad(i) % nmixed   = predictors(i) % nmixed
     predictors_ad(i) % nwater   = predictors(i) % nwater
     predictors_ad(i) % nozone   = predictors(i) % nozone
     predictors_ad(i) % nwvcont  = predictors(i) % nwvcont
     predictors_ad(i) % nco2     = predictors(i) % nco2
     predictors_ad(i) % ncloud   = predictors(i) % ncloud

     Allocate( predictors_ad(i) % mixedgas( coef%nmixed , nray ),    &
          & stat= alloc_status(1))
     Allocate( predictors_ad(i) % watervapour( coef%nwater , nray ), &
          & stat= alloc_status(2))
     If( coef%nozone > 0 ) Then
        Allocate( predictors_ad(i) % ozone( coef%nozone , nray ),    &
             & stat= alloc_status(3))
     End If
     If( coef%nwvcont > 0 ) Then
        Allocate( predictors_ad(i) % wvcont( coef%nwvcont , nray ),  &
             & stat= alloc_status(4))
     End If
     If( Any(alloc_status /= 0) ) Then
        errorstatus(:) = errorstatus_fatal
        Write( errMessage, '( "allocation of predictors")' )
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM_AD',1,zhook_handle)
        Return
     End If

     predictors_ad(i) % mixedgas(:,:) = 0.0_jprb
     predictors_ad(i) % watervapour(:,:) = 0.0_jprb
     If( coef%nozone > 0 ) Then
        predictors_ad(i) % ozone = 0.0_jprb
     End If

     If( coef%nwvcont > 0 ) Then
        predictors_ad(i) % wvcont = 0.0_jprb
     End If

  End Do ! Profile loop

  !--------------------------------------------
  !AD.4. integrate the radiative transfer equation
  !--------------------------------------------

  Call rtlimb_integrate_ad(&
         switchrad,        & ! in
         nchannels,        & ! in
         nprofiles,        & ! in
         nray,             & ! in
         channels,         & ! in
         lprofiles,        & ! in
         rays,             & ! in
         rays_ad,          & ! inout
         coef,             & ! in
         auxrad,           & ! in
         tau_layer_ad,     & ! out
         radiancedata,     & ! in
         radiancedata_ad  ) ! inout

  !----------------------------------------------
  !AD.3. calculate optical depths and transmittances
  !----------------------------------------------

  Call rtlimb_transmit_ad( &
         nchannels,        & ! in
         nprofiles,        & ! in
         nray,             & ! in
         channels,         & ! in
         lprofiles,        & ! in
         levels,           & ! in
         predictors,       & ! in
         predictors_ad,    & ! inout
         coef,             & ! in
         auxrad%tau,       & ! in
         auxrad%opdp_ref,  & ! in
         tau_layer_ad)       ! in

  !------------------------------------------
  !AD.2. calculate transmittance path predictors
  !------------------------------------------

  Do i = 1, nprofiles
     Call rtlimb_setpredictors_ad( &
            levels,           & ! in
            rays(i),          & ! in
            rays_ad(i),       & ! inout
            geoms(i),         & ! in
            geoms_ad(i),      & ! inout
            coef,             & ! in
            predictors(i),    & ! in
            predictors_ad(i) )  ! inout
  End Do ! Profile loop

  !--------------------
  !5. deallocate memory
  !--------------------

  Do i = 1, nprofiles
     Deallocate( predictors(i) % mixedgas    ,stat= alloc_status(1))
     Deallocate( predictors(i) % watervapour ,stat= alloc_status(2))
     If( predictors(i) % nozone > 0 ) Then
        Deallocate( predictors(i) % ozone    ,stat= alloc_status(3))
     End If
     If( predictors(i) % nwvcont > 0 ) Then
        Deallocate( predictors(i) % wvcont    ,stat= alloc_status(4))
     End If

     Deallocate( predictors_ad(i) % mixedgas    ,stat= alloc_status(5))
     Deallocate( predictors_ad(i) % watervapour ,stat= alloc_status(6))
     If( predictors_ad(i) % nozone > 0 ) Then
        Deallocate( predictors_ad(i) % ozone    ,stat= alloc_status(7))
     End If
     If( predictors_ad(i) % nwvcont > 0 ) Then
        Deallocate( predictors_ad(i) % wvcont    ,stat= alloc_status(8))
     End If
     If( Any(alloc_status /= 0) ) Then
        errorstatus(:) = errorstatus_fatal
        Write( errMessage, '( "deallocation of predictors")' )
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM_AD',1,zhook_handle)
        Return
     End If
  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_calcpencilbeam_ad
