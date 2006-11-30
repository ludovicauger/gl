Subroutine rtlimb_hat_ad(nlev, nprofiles, nhoriz, nmxchan, nmxtan,  &
    & dtheta, channels, lprofiles, ntans, ztans, ptans, thtans,     &
    & lats, radcrvs, ppres, profs_ad, profs,                        &
    & kcoef,                                                        &
    & lradcl_tan, zradcl_tan_ad, ifail)

  ! Description:
  !
  ! Entry routine for RTLIMB radiative transfer model. Prepares the
  ! profiles structures needed, sets up the description of the limb
  ! views, and then calls RTLIMB.
  !
  ! Method:
  !
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !  1.0      04/11/2003  Original (N Bormann)
  !           Dec 2005    N. Bormann: Modifications for 2d 
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:

 Use parkind1, Only : jpim,    jprb

 Use yomhook   ,Only : lhook,   dr_hook

 Use yomcst   , Only : rg

 Use rtlimb_const, Only :  &
    & errorstatus_success, &
    & errorstatus_warning, &
    & errorstatus_fatal,   &
    & q_mixratio_to_ppmv  ,&
    & o3_mixratio_to_ppmv

 Use rtlimb_types, Only :  &
       profile_Type,       &
       limb_geometry

  Use mod_rtlimb_cparam, Only : &
       ! Imported Paramters:
       & badval,                &
       & lcalc_z,               &
       & ltan_pres,             &
       & jpnav,                 &
       & coef   

 Implicit none

#include "rtlimb_ad.h"
#include "rtlimb_calc_z.h"
#include "rtlimb_calc_z_ad.h"

 Integer(Kind=jpim),  Intent(in)   :: nlev ! Number of pressure levels
 Integer(Kind=jpim),  Intent(in)   :: nprofiles ! Number of conditions
 Integer(Kind=jpim),  Intent(in)   :: nhoriz    ! Number of profiles in horiz.
 Integer(Kind=jpim),  Intent(in)   :: nmxchan   ! Maximum number of channels
 Integer(Kind=jpim),  Intent(in)   :: nmxtan    ! Maximum number of tangent heigts
 Real(Kind=jprb),     Intent(in)   :: dtheta    ! Separation of profs in plane
 Integer(Kind=jpim),  Intent(in)   :: channels(nmxchan*nprofiles) !Channel indeces
 Integer(Kind=jpim),  Intent(in)   :: lprofiles(nmxchan*nprofiles)!Profile indeces
 Integer(Kind=jpim),  Intent(in)   :: ntans(nprofiles) ! Number of scans
 Real(Kind=jprb),     Intent(in)   :: ztans(nmxtan, nprofiles)! Tangent heights
 Real(Kind=jprb),     Intent(in)   :: ptans(nmxtan, nprofiles)! Tangent pressures
 Real(Kind=jprb),     Intent(in)   :: thtans(nmxtan, nprofiles)! Tangent thetas
 Real(Kind=jprb),     Intent(in)   :: lats(nprofiles) ! Latitudes of profiles
 Real(Kind=jprb),     Intent(in)   :: radcrvs(nprofiles) ! Radius of curvature
 Real(Kind=jprb),     Intent(in)   :: ppres(nlev) ! Pressure levels [hPa]
 Real(Kind=jprb),     Intent(inout):: profs_ad(nlev,jpnav,nhoriz,nprofiles)
 Real(Kind=jprb),     Intent(in)   :: profs(nlev,jpnav,nhoriz,nprofiles)
 Integer(Kind=jpim),  Intent(in)   :: kcoef     ! Index for RT coefficients
 ! lradcl_tan: Mask for radiances
 Logical,             Intent(in)   :: lradcl_tan(nmxchan*nprofiles,nmxtan)
 ! zradcl_tan: Limb radiances
 Real(Kind=jprb),     Intent(inout):: zradcl_tan_ad(nmxchan*nprofiles,nmxtan)
 Integer(Kind=jpim),  Intent(out)  :: ifail(nprofiles)

 ! Local variables

 Integer(Kind=jpim)    :: errorstatus(nprofiles)
 Integer(Kind=jpim)    :: nchannels
 Integer(Kind=jpim)    :: ilev
 Integer(Kind=jpim)    :: ihoriz
 Integer(Kind=jpim)    :: iprof

 ! Arrays used to assign memory to profiles structures
 Real(Kind=jprb), Target :: p__p   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__t   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__q   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__o3  (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__zg  (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__z   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__p_ad   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__t_ad   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__q_ad   (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__o3_ad  (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__zg_ad  (nlev,nhoriz,nprofiles)
 Real(Kind=jprb), Target :: p__z_ad   (nlev,nhoriz,nprofiles)

 ! Arrays used to assign memory to limb_views structures
 Real(Kind=jprb), Target :: l__ztan  (nmxtan, nprofiles)
 Real(Kind=jprb), Target :: l__ptan  (nmxtan, nprofiles)
 Real(Kind=jprb), Target :: l__thtan (nmxtan, nprofiles)

 Real(Kind=jprb)     :: lev_tan_ad(nprofiles,nmxtan)

 Type(profile_Type),  Target  :: profiles(nhoriz,nprofiles) ! Profile data
 Type(profile_Type),  Target  :: profiles_ad(nhoriz,nprofiles) 
 Type(limb_geometry), Target  :: limb_views(nprofiles) ! Tangent point description etc.
 Type(limb_geometry), Target  :: limb_views_ad(nprofiles)
 Type(profile_Type),  Pointer :: prof
 Type(profile_Type),  Pointer :: prof_ad
 Type(limb_geometry), Pointer :: lv
 Type(limb_geometry), Pointer :: lv_ad

 Integer(Kind=jpim)    :: kk

 REAL(KIND=JPRB) :: ZHOOK_HANDLE

 !- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTLIMB_HAT_AD',0,ZHOOK_HANDLE)

  ! 1) Prepare profile structure (direct), and initialise adjoint output
  !---------------------------------------------------------------------

  Do iprof = 1, nprofiles
     Do ihoriz = 1, nhoriz

        prof    => profiles(ihoriz,iprof)
        prof_ad => profiles_ad(ihoriz,iprof)

        ! Assign model profiles atmospheric arrays with model levels dimension
        prof % p   => p__p  (:,ihoriz,iprof)
        prof % t   => p__t  (:,ihoriz,iprof)
        prof % q   => p__q  (:,ihoriz,iprof)
        prof % o3  => p__o3 (:,ihoriz,iprof)
        prof % zg  => p__zg (:,ihoriz,iprof)
        prof % z   => p__z  (:,ihoriz,iprof)

        prof_ad % p   => p__p_ad  (:,ihoriz,iprof)
        prof_ad % t   => p__t_ad  (:,ihoriz,iprof)
        prof_ad % q   => p__q_ad  (:,ihoriz,iprof)
        prof_ad % o3  => p__o3_ad (:,ihoriz,iprof)
        prof_ad % zg  => p__zg_ad (:,ihoriz,iprof)
        prof_ad % z   => p__z_ad  (:,ihoriz,iprof)

        ! Copy values into profile structure
        prof % nlevels    = nlev
        prof % ozone_data = .true.
        prof % lat        = lats(iprof)
        prof % radcrv     = radcrvs(iprof)

        prof % p (:) = ppres(:)
        prof % t (:) = profs(:,1,ihoriz,iprof)
        prof % q (:) = profs(:,2,ihoriz,iprof) * q_mixratio_to_ppmv
        prof % zg(:) = profs(:,3,ihoriz,iprof) / rg ! geopot. hgt [m]
        prof % o3(:) = profs(:,4,ihoriz,iprof) * o3_mixratio_to_ppmv

        prof_ad % nlevels    = nlev
        prof_ad % ozone_data = .true.
        prof_ad % lat        = lats(iprof)
        prof_ad % radcrv     = radcrvs(iprof)

        prof_ad % p (:) = ppres(:)
        prof_ad % t (:) = 0.0_JPRB
        prof_ad % q (:) = 0.0_JPRB
        prof_ad % o3(:) = 0.0_JPRB
        prof_ad % zg(:) = 0.0_JPRB
        prof_ad % z (:) = 0.0_JPRB

     End Do
  End Do

  lev_tan_ad(:,:) = 0.0_JPRB   

  ! 2) Convert geopotential height to geometric height
  !---------------------------------------------------

  Do iprof = 1, nprofiles
     Do ihoriz = 1, nhoriz

        Call rtlimb_calc_z(profiles(ihoriz,iprof))

     End Do
  End Do

  ! 3) Set up limb view structures
  !---------------------------------------

  Do iprof = 1, nprofiles
    lv =>  limb_views(iprof)

    lv%ntan      = ntans(iprof)
    lv%icntr     = nhoriz/2 + 1
    lv%ltan_pres = ltan_pres
    lv%dtheta    = dtheta

    lv%z_tan     => l__ztan (1:lv%ntan, iprof)
    lv%p_tan     => l__ptan (1:lv%ntan, iprof)
    lv%theta_tan => l__thtan(1:lv%ntan, iprof)

    lv%z_tan(1:ntans(iprof))     = ztans(1:ntans(iprof), iprof)
    Where(       ptans(1:ntans(iprof), iprof) /= badval     &
           .And. ptans(1:ntans(iprof), iprof) > 0.0_jprb )
      lv%p_tan(1:ntans(iprof))     = ptans(1:ntans(iprof), iprof)
      lv%theta_tan(1:ntans(iprof)) = thtans(1:ntans(iprof), iprof)
    ElseWhere
      lv%p_tan(1:ntans(iprof))     = badval
      lv%theta_tan(1:ntans(iprof)) = badval
    End Where

  End Do

  ! AD.4) Call RT model (adjoint)
  !------------------------------

  errorstatus(:) = errorstatus_success
  nchannels      = nmxchan*nprofiles
  Call rtlimb_ad(        &
         errorstatus,    & ! out
         nchannels,      & ! in
         nprofiles,      & ! in
         nhoriz,         & ! in
         nmxtan,         & ! in
         channels,       & ! in
         lprofiles,      & ! in
         lcalc_z,        & ! in
         profiles,       & ! inout (out for z info)
         profiles_ad,    & ! inout (out for z info)
         limb_views,     & ! in
         lev_tan_ad,     & ! inout
         coef(kcoef),    & ! in
         lradcl_tan,     & ! in
         zradcl_tan_ad)    ! inout

  Do iprof = 1, nprofiles
     If( errorstatus(iprof) == errorstatus_fatal ) then
        ifail(iprof) = 20 ! unphysical profile 
     Else If( errorstatus(iprof) == errorstatus_warning ) then
        ifail(iprof) = 11 ! outside profile limits 
     Else
        ifail(iprof) = 0
     End If
  End Do

  ! AD.2) Convert geopotential height to geometric height (adjoint)
  !----------------------------------------------------------------

  Do iprof = 1, nprofiles
     Do ihoriz = 1, nhoriz

        Call rtlimb_calc_z_ad(profiles(ihoriz,iprof),profiles_ad(ihoriz,iprof))

     End Do
  End Do

  ! AD.1) Prepare profile structure (adjoint)
  !------------------------------------------

  profs_ad = 0.0_jprb
  Do iprof = 1, nprofiles
     Do ihoriz = 1, nhoriz

        prof_ad => profiles_ad(ihoriz,iprof)

        profs_ad(:,1,ihoriz,iprof) = prof_ad % t (:)
        profs_ad(:,2,ihoriz,iprof) = prof_ad % q (:) * q_mixratio_to_ppmv
        profs_ad(:,3,ihoriz,iprof) = prof_ad % zg(:) / rg ! geopot. hgt [m]
        profs_ad(:,4,ihoriz,iprof) = prof_ad % o3(:) * o3_mixratio_to_ppmv

     End Do
  End Do

  IF (LHOOK) CALL DR_HOOK('RTLIMB_HAT_AD',1,ZHOOK_HANDLE)

  Return

End Subroutine rtlimb_hat_ad
