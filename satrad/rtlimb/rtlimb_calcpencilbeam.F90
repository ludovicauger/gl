!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcpencilbeam(&
     errorstatus, & ! out
     nchannels,   & ! in
     nprofiles,   & ! in
     nray,        & ! in
     channels,    & ! in
     lprofiles,   & ! in
     rays,        & ! in
     geoms,       & ! in
     coef,        & ! in
     auxrad,      & ! out
     radiancedata)  ! inout
 
  ! Description:
  ! Routine to calculate limb radiances for a pencil beam, 
  ! given the path conditions in "rays" and "geoms".
  ! The routine calculates predictors for the transmittance 
  ! parameterisation, calculates transmittances, and does 
  ! the RT integration.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! Original  Nov 2003 (Niels Bormann)
  !=========================================================
   
  Use rtlimb_const, Only :   &
        errorstatus_success, &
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
#include "rtlimb_transmit.h"
#include "rtlimb_integrate.h"

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(out)   :: errorstatus(nprofiles)	! return flag
  Integer(Kind=jpim),  Intent(in)    :: nchannels ! Number of output radiances
                                                  ! (= channels used*profiles) 
  Integer(Kind=jpim),  Intent(in)    :: nprofiles	! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: nray	        ! Number of ray levels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)! Profiles indices
  Type(profile_Type),  Intent(in)    :: rays(nprofiles) ! Atmospheric profiles
  Type(geometry_Type), Intent(in)    :: geoms(nprofiles)! Additional path info 
  Type(rtlimb_coef),   Intent(in)    :: coef            ! RT Coefficients
  Type(radiance_aux),  Intent(inout) :: auxrad ! Pencil beam transmittances 
                                        ! etc, mainly for use in adjoint
  Type(radiance_Type), Intent(inout) :: radiancedata    ! radiances [rad. units and K]

  !local variables:

  Integer(Kind=jpim)    :: levels( nray )

  Type(predictors_Type) :: predictors(nprofiles)! predictors

  Integer(Kind=jpim)    :: i			! loop index

  Integer(Kind=jpim)    :: alloc_status(10)	! memory allocation status
  Character (len=80)    :: errMessage
  Character (len=21)    :: NameOfRoutine = 'rtlimb_calcpencilbeam'

  Real(Kind=jprb)       :: zhook_handle

  !- End of header --------------------------------------------------------

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM',0,zhook_handle)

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
        If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM',1,zhook_handle)
        Return
     End If

     Call rtlimb_setpredictors( &
             levels,            & ! in
             rays(i),           & ! in
             geoms(i),          & ! in
             coef,              & ! in
             predictors(i))       ! out

  End Do ! Profile loop

  !----------------------------------------------
  !3. calculate optical depths and transmittances
  !----------------------------------------------

  Call rtlimb_transmit(     &
         nchannels,        & ! in
         nprofiles,        & ! in
         nray,             & ! in
         channels,         & ! in
         lprofiles,        & ! in
         levels,           & ! in
         predictors,       & ! in
         coef,             & ! in
         auxrad%tau,       & ! out
         auxrad%opdp_ref)    ! out

  !--------------------------------------------
  !4. integrate the radiative transfer equation
  !--------------------------------------------

  Call rtlimb_integrate(     &
         nchannels,          & ! in
         nprofiles,          & ! in
         nray,               & ! in
         channels,           & ! in
         lprofiles,          & ! in
         rays,               & ! in
         coef,               & ! in
         auxrad,             & ! inout
         radiancedata  )       ! inout
 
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
     If( Any(alloc_status /= 0) ) Then
        errorstatus(:) = errorstatus_fatal
        Write( errMessage, '( "deallocation of predictors")' )
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM',1,zhook_handle)
        Return
     End If
  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCPENCILBEAM',1,zhook_handle)

  Return

End Subroutine rtlimb_calcpencilbeam
