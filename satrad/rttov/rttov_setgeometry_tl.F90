!
Subroutine rttov_setgeometry_tl( &
      & nprofiles,  &! in
      & profiles,   &! in
      & profiles_tl,   &! inout
      & aux     ,   &! in
      & coef,       &! in
      & angles,     &! out
      & raytracing,   &! inout
      & raytracing_tl ) ! inout  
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
  !  1.1       30/11/2005  Changed raytracing+profiles to inout (R Saunders)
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
        & deg2rad ,&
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
  Integer(Kind=jpim),  Intent(in)  :: nprofiles
  Type(profile_Type),  Intent(in)  :: profiles(nprofiles)   ! profile
  Type(profile_Type),  Intent(in)  :: profiles_tl(nprofiles)
  Type(rttov_coef)  ,  Intent(in)  :: coef   ! coefficient
  Type(profile_aux) ,  Intent(in)  :: aux(nprofiles) 
  Type(geometry_Type), Intent(in) :: angles(nprofiles) ! angles
  Type(raytracing_type),Intent(in) :: raytracing
  Type(raytracing_type),Intent(inout) :: raytracing_tl

!INTF

#include "rttov_locpat_tl.h"


  !local arguments
  Integer(Kind=jpim) :: i      ! loop index
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  If(.not.rt8_mode)then
IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_TL',0_jpim,ZHOOK_HANDLE)
   CALL RTTOV_LOCPAT_TL(NPROFILES,PROFILES,PROFILES_TL,AUX,COEF,ANGLES,RAYTRACING,RAYTRACING_TL)
IF (LHOOK) CALL DR_HOOK('RTTOV_SETGEOMETRY_TL',1_jpim,ZHOOK_HANDLE)
  Else
    do i=1,nprofiles
      raytracing_tl%pathsat(:,i)  = 0.0_JPRB
    enddo
  Endif

End Subroutine rttov_setgeometry_tl
