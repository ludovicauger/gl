!
Subroutine rttov_setgeometry_k( &
      & nchannels,  &! in
      & nprofiles,  &! in
      & lprofiles,        &
      & profiles,   &! in
      & profiles_k,   &! in
      & aux     ,   &! in
      & coef,       &! in
      & angles,     &! out
      & raytracing,   &! in
      & raytracing_k ) ! inout  
  ! Description:
  ! compute all profile related viewing geometry
  ! The only profile input value is profile%zenangle (zenith angle)
  !
  ! Copyright:
  !    This software was developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       01/06/2005  New code. Marco Matricardi (ECMWF).
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
        & deg2rad    ,&
        & rt8_mode
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux    ,&
        & geometry_Type  ,&
        & raytracing_type  


  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  !subroutine arguments:
  Integer(Kind=jpim),   Intent(in)    :: nchannels
  Integer(Kind=jpim),   Intent(in)    :: lprofiles(nchannels)
  Integer(Kind=jpim),   Intent(in)    :: nprofiles
  Type(profile_Type),   Intent(in)    :: profiles(nprofiles)   ! profile
  Type(profile_Type),   Intent(inout) :: profiles_k(nchannels)
  Type(rttov_coef)  ,   Intent(in)    :: coef   ! coefficient
  Type(profile_aux) ,   Intent(in)    :: aux(nprofiles) 
  Type(geometry_Type),  Intent(in)    :: angles(nprofiles) ! angles
  Type(raytracing_type),Intent(in)    :: raytracing
  Type(raytracing_type),Intent(inout) :: raytracing_k

!INTF

#include "rttov_locpat_k.h"

  !local arguments
  Integer(Kind=jpim) :: i      ! loop index
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_K',0_jpim,ZHOOK_HANDLE)
 If (.not.rt8_mode)then
  CALL RTTOV_LOCPAT_K(NCHANNELS,NPROFILES,             &
              & LPROFILES,PROFILES,PROFILES_K,AUX,COEF, &
              & ANGLES,RAYTRACING,RAYTRACING_K) 
 Endif

  do i=1,nchannels
    raytracing_k%pathsat(:,i)  = 0.0_JPRB
  enddo
IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_setgeometry_k
