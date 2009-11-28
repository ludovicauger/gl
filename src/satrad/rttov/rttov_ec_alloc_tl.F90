!+ Allocate/deallocate temporary memory for radiative transfer model.
!
SUBROUTINE RTTOV_EC_ALLOC_TL( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,  &
     & lcloud, linterp, &
     & asw)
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
! to allocate or deallocate RTTOV temp structure for RTTOV_EC_TL.
!
! Method
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!        21/10/2009     Intial version (T. Wilhelmsson)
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

  Use rttov_types, only : &
    & rttov_coef     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir

  USE MOD_CPARAM, ONLY : &
  ! Imported Scalar Variables with intent (in):
    & coef     ,   &
    & coef_scatt_ir,&
    & optp     

  Use rttov_ec_temp, only : &
    & temp, temp_tl 
! temp and temp_tl are thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

#include "rttov_alloc_temp.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim), INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in) :: nchannels   ! Number of radiances
  Integer(Kind=jpim), INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim), INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim), INTENT(in) :: asw         ! Allocate/Deallocate flag

  LOGICAL, INTENT(in) :: lcloud      ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 


! Local variables:

  Type( rttov_coef ), pointer        :: coef_pt          ! coefficients 
  Type(rttov_coef_scatt_ir), pointer :: coef_scatt_ir_pt !
  Type(rttov_optpar_ir), pointer     :: optp_pt          ! 

  Character (len=80) :: errMessage  
  Character (len=17) :: NameOfRoutine = 'rttov_ec_alloc_tl'

  Logical :: addsun  
  Logical :: addaerosl

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_TL',0,ZHOOK_HANDLE)

  errorstatus  = 0

  coef_pt          => coef(ksat)
  coef_scatt_ir_pt => coef_scatt_ir(ksat)
  optp_pt          => optp(ksat)

  If ( .Not. linterp .And. coef_pt%nlevels /= nlevels ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_TL',1,ZHOOK_HANDLE)
    Return
  End If

  addsun    = .False.
  addaerosl = .False.

  call rttov_alloc_temp( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & linterp,         &! in
      & nlevels,         &! in
      & coef_pt,         &! in
      & coef_scatt_ir_pt,&! in
      & optp_pt,         &! in
      & addsun,          &! in
      & addaerosl,       &! in
      & lcloud,          &! in
      & asw,             &! in
      & temp=temp,       &! inout
      & temp_tl=temp_tl ) ! inout
  If( errorstatus .ne. errorstatus_success ) Then
    Write( errMessage, '( "rttov_ec_alloc_tl fatal error ")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_TL',1,ZHOOK_HANDLE)
    Return
  EndIf

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_ALLOC_TL',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_ALLOC_TL

