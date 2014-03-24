!+ Allocate/deallocate temporary memory for radiative transfer model.
!
SUBROUTINE RTTOV_EC_ALLOC_AD( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,  &
     & ec_opts, &
     & asw, ladtest)
!
!    This software was developed within the context of 
!    the EUMETSAT Satellite Application Facility on 
!    Numerical Weather Prediction (NWP SAF), under the 
!    Cooperation Agreement dated 25 November 1998, between 
!    EUMETSAT and the Met Office, UK, by one or more partners 
!    within the NWP SAF. The partners in the NWP SAF are 
!    the Met Office, ECMWF, KNMI and MeteoFrance.
! 
!    Copyright 2009, ECMWF, All Rights Reserved.
!
! Description:
! to allocate or deallocate RTTOV traj structure for RTTOV_EC_AD.
!
! Method
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!        21/10/2009     Intial version (T. Wilhelmsson)
!        08/03/2011     Initial updates for RTTOV-10 (N. Bormann)
!        0102/2013      RTTOV-11 (C. Lupu)
!        27/06/2013     Interface improvements: options and PAV array (A. Geer)
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
! Declarations:
! Modules used:
!
  Use rttov_const, only :   &
     & errorstatus_fatal,&
     & errorstatus_success

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
#ifdef NECSX
use rttov_options_default_mod
#endif

  Use rttov_types, only : &
    & rttov_coefs,       &
    & rttov_options

  USE MOD_CPARAM, ONLY : &
  ! Imported Scalar Variables with intent (in):
    & coef 

  Use rttov_ec_traj, only : &
    & traj, traj_ad 

  use rttov_ec_mod, only: rttov_ec_opts

  !
  Use parkind1, Only : jpim     ,jprb
  Use oml_mod,  Only : oml_my_thread

  IMPLICIT NONE

#include "rttov_alloc_traj.intfb.h"
#include "rttov_ec_setopts.intfb.h"
#include "rttov_errorreport.intfb.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim), INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in) :: nchannels   ! Number of radiances
  Integer(Kind=jpim), INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim), INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim), INTENT(in) :: asw         ! Allocate/Deallocate flag

  Type(rttov_ec_opts), INTENT(in) :: ec_opts ! Options
  LOGICAL, INTENT(in), OPTIONAL :: ladtest     ! If this call is part of an adjoint test

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 


! Local variables:

  Type( rttov_coefs ), pointer        :: coef_pt          ! coefficients 
  Type( rttov_options)            :: opts

  Character (len=80) :: errMessage  
  Character (len=17) :: NameOfRoutine = 'rttov_ec_alloc_ad'

  Integer(Kind=jpim) :: itid

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_AD',0,ZHOOK_HANDLE)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  errorstatus  = 0

  coef_pt          => coef(ksat)

  If ( .Not. ec_opts%linterp .And. coef_pt % coef % nlevels /= nlevels ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%coef%id_platform,coef_pt%coef%id_sat,coef_pt%coef%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_AD',1,ZHOOK_HANDLE)
    Return
  End If

  Call rttov_ec_setopts(coef_pt, ec_opts, opts)
  opts % rt_all % switchrad = .true.  ! for adjoint only

   itid = oml_my_thread()
  if (.not.present(ladtest)) then
    call rttov_alloc_traj( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & opts,            &! in
      & nlevels,         &! in
      & coef_pt,         &! in
      & asw,             &! in
      & traj=traj(itid),       &! inout
      & traj_ad=traj_ad(itid) ) ! inout
  else
    call rttov_alloc_traj( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & opts,            &! in
      & nlevels,         &! in
      & coef_pt,         &! in
      & asw,             &! in
      & traj_ad=traj_ad(itid) ) ! inout
  endif

  If( errorstatus .ne. errorstatus_success ) Then
    Write( errMessage, '( "rttov_ec_alloc_ad fatal error ")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_AD',1,ZHOOK_HANDLE)
    Return
  EndIf

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_AD',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_ALLOC_AD
