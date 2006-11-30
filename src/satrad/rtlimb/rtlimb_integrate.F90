!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_integrate( &
     nchannels,    & ! in
     nprofiles,    & ! in
     nlevels,      & ! in
     channels,     & ! in
     lprofiles,    & ! in
     profiles,     & ! in
     coef,         & ! in
     auxrad,       & ! inout
     rad           ) ! inout
  ! Description:
  ! To perform integration of radiative transfer equation
  ! in rtlimb suite, calculating radiances and brightness temperature.
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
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
  !          25/06/91.    Original code.  J.R.EYRE    *ECMWF* 
  !          ...          ...
  !          04/11/2003   Rewrite for limb, get rid of cloud,
  !                       surface etc (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       profile_Type       ,&
       radiance_Type      ,&
       radiance_aux

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

#include "rtlimb_calcbt.h"
#include "rtlimb_calcrad.h"

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nchannels  ! Number of output radiances
  Integer(Kind=jpim),  Intent(in)    :: nprofiles  ! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: nlevels    ! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)! Profiles indices
  Type(rtlimb_coef),   Intent(in)    :: coef                ! Coefficients
  Type(profile_Type),  Intent(in), Target :: profiles(nprofiles) ! Profiles
  Type(radiance_Type), Intent(inout) :: rad    ! radiances (mw/cm-1/ster/sq.m) and BTs
  Type(radiance_aux),  Intent(inout) :: auxrad ! auxillary radiances 
  !

  !local variables:
  Real(Kind=jprb)    :: rad_tmp
  Real(Kind=jprb)    :: meanrad_up
  Real(Kind=jprb)    :: meanrad_down
  Real(Kind=jprb)    :: rad_up(nlevels, nchannels)
  Integer(Kind=jpim) :: i,j,lev

  Real(Kind=jprb)    :: zhook_handle

  !- End of header ------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTEGRATE',0,zhook_handle)

  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  Call rtlimb_calcrad( &
       nchannels,   & !in
       nprofiles,   & ! in
       nlevels,     & ! in
       channels,    & !in
       lprofiles,   & ! in
       profiles,    & ! in
       coef,        & ! in
       auxrad%layer ) !out

  !2.1 layer above top pressure level
  !----------------------------------
  Where ( channels(:) /= 0 )
    rad_up(1,:)   = auxrad%layer(1,1:nchannels) &
                    * ( 1.0_jprb-auxrad%tau(1,1:nchannels) )
  End Where

  !-------------------------------------
  !2. calculate atmospheric contribution
  !-------------------------------------

  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     !2.2 layers between standard pressure levels
     !-------------------------------------------

     Do lev = 2, nlevels
        meanrad_up = auxrad%layer(lev,i) * &
             ( auxrad%tau(lev-1,i) - auxrad%tau(lev,i) )
        rad_up(lev,i) = rad_up(lev-1,i) + meanrad_up
     End Do

     rad % clear(i) = rad_up(nlevels,i)

  End Do

  !-----------------------------------------------
  !6. convert radiances to brightness temperatures
  !-----------------------------------------------

  Call rtlimb_calcbt( &
       nchannels, & ! in
       channels,  & ! in
       coef,      & ! in
       rad        ) ! inout
 
  If (lhook) Call dr_hook('RTLIMB_INTEGRATE',1,zhook_handle)

  Return

End Subroutine rtlimb_integrate
