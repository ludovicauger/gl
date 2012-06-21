!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_traceray_2d(&
         errorstatus,  & ! out
         nprofiles,    & ! in
         nhoriz,       & ! in
         nlevels,      & ! in
         nftan,        & ! in
         iftan,        & ! in
         lcalc_z,      & ! in
         profiles,     & ! in
         limb_views,   & ! in 
         rays,         & ! out
         geoms)          ! out

  ! Description
  ! Routine performing 2d raytracing for several situations for several
  ! pencil beams. Output is ray information in the structures 
  ! rays and geoms, with the orientation of the profiles 
  ! reversed, ie. in the profiles array element 1 is furthest
  ! away from the satellite, whereas in the arrays in the 
  ! rays and geoms structures element 1 is closest to the satellite.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   15/01/2004  Original - Niels Bormann

  Use rtlimb_const, Only :     &
        errorstatus_success,   &
        errorstatus_info,      &
        errorstatus_fatal,     &
        tref,                  &
        atmb,                  &
        runi,                  &
        avog,                  &
        gravity,               &
        argmin,                &
        logmin,                &
        mpath_split,           &
        deg2rad

  Use rtlimb_types, Only :     &
        profile_Type,          &
        geometry_Type,         &
        limb_geometry

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_errorreport.h"
#include "rtlimb_calc_z.h"
#include "rtlimb_calc_zg.h"
#include "rtlimb_calc_nr_2d.h"
#include "rtlimb_calc_pathcg_2d.h"
#include "rtlimb_calc_pathrk.h"
#include "rtlimb_g_lat.h"
#include "rtlimb_e_rad.h"

  ! Subroutine arguments
  Integer(Kind=jpim),             Intent(in)            :: nprofiles  ! Number of atmospheric situations
  Integer(Kind=jpim),             Intent(in)            :: nhoriz  ! Number of profiles per situation
  Integer(Kind=jpim),             Intent(in)            :: nlevels ! Number of levels per profile
  Integer(Kind=jpim),             Intent(in)            :: nftan
  Type(limb_geometry), Intent(in), Target    :: limb_views(nprofiles) ! Tangent point description etc.
  Integer(Kind=jpim),             Intent(in)            :: iftan(nftan) ! Indices for 
                                                           ! fixed pencil beams
  Logical,             Intent(in)            :: lcalc_z   ! Calculation of 
                                                ! geometric height required?
  Type(profile_Type),  Intent(inout), Target :: profiles(nhoriz, nprofiles)
  Type(profile_Type),  Intent(out),   Target :: rays(nftan, nprofiles)
  Type(geometry_Type), Intent(out),   Target :: geoms(nftan, nprofiles)
  Integer(Kind=jpim),             Intent (out)          :: errorstatus(nprofiles)! return code 

  ! Local Variables

  Type(profile_Type), Pointer   :: prof
  Type(profile_Type), Pointer   :: ray
  Type(geometry_Type), Pointer  :: geom
  Type(limb_geometry), Pointer  :: lv

  Real(Kind=jprb)             :: a(nftan)
  Real(Kind=jprb)             :: z(nlevels, nhoriz)      ! Height [m], increasing
  Real(Kind=jprb)             :: p(nlevels, nhoriz)      ! Pressure [hPa]
  Real(Kind=jprb)             :: t(nlevels, nhoriz)      ! Temperature [K], order as z
  Real(Kind=jprb)             :: h2o(nlevels, nhoriz)    ! H2O vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)             :: o3(nlevels, nhoriz)     ! O3 vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)             :: lndn(nlevels, nhoriz)   ! Log(number density)
  Real(Kind=jprb)             :: refrac(nlevels, nhoriz) ! Refractivity
  Real(Kind=jprb)             :: radius(nlevels, nhoriz) ! Radius from Earth's centre
  Real(Kind=jprb)             :: nr(nlevels, nhoriz)     ! Impact parameter
  Real(Kind=jprb)             :: ds(nftan, nlevels-1, 2)   ! Layer path lengths [m]
  Real(Kind=jprb)             :: vlev(nftan, nlevels, 4, 2) ! Values on pressure levels
  Real(Kind=jprb)             :: cgt(nftan, nlevels-1, 5, 2) ! CG temperatures [K]
  Real(Kind=jprb)             :: sigma2      ! Middle wavenumber squared
  Real(Kind=jprb)             :: zgsurf      ! Surface geopotential
  Real(Kind=jprb)             :: theta_ftan(nprofiles, nftan) ! Thetas of fixed pressure tangent pts, rel. to icntr

  Integer(Kind=jpim)           :: msplit(nlevels-1) 

  Integer(Kind=jpim)   :: ihoriz
  Integer(Kind=jpim)   :: iprof
  Integer(Kind=jpim)   :: icntr
  Integer(Kind=jpim)   :: npth
  Integer(Kind=jpim)   :: iobs
  Integer(Kind=jpim)   :: i, j, k, l
  Integer(Kind=jpim)   :: i_r
  Integer(Kind=jpim)   :: ilowest

  Integer(Kind=jpim)            :: alloc_status(13)
  Character (len=80) :: errMessage
  Character (len=18) :: NameOfRoutine = 'rtlimb_traceray_2d'

  Real(Kind=jprb) :: zhook_handle

 !=====================================================

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_2D',0,zhook_handle)
  errorstatus     = errorstatus_success
  alloc_status(:) = 0
  ilowest         = Maxval(iftan)

  !------------------------------------
  ! 1. Calculate geometric height if requested
  !------------------------------------

  If ( lcalc_z ) Then
    Do iprof = 1, nprofiles

      Do ihoriz = 1, nhoriz

        prof => profiles(ihoriz, iprof)

        Allocate(prof%zg( prof%nlevels ), stat=alloc_status(1))

        If( alloc_status(1) /= 0 ) Then
          errorstatus(iprof) = errorstatus_fatal
          Write( errMessage, '( "allocation of zg for slice ",i2)' ) iprof 
          Call Rtlimb_ErrorReport(errorstatus_fatal, errMessage, NameOfRoutine)
          If (lhook) Call dr_hook('RTLIMB_TRACERAY_2D',1,zhook_handle)
          Return
        End If

        zgsurf =  prof%z( ilowest ) * rtlimb_g_lat( prof%lat ) / gravity         &
         &    / ( prof%z( ilowest ) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)
        Call rtlimb_calc_zg(prof,                   &
                     prof%p( ilowest ),             &
                     zgsurf)
        Call rtlimb_calc_z(prof)

        Deallocate(prof%zg, stat=alloc_status(1))

        If( alloc_status(1) /= 0 ) Then
          errorstatus(iprof) = errorstatus_fatal
          Write( errMessage, '( "deallocation of zg for slice ",i2)' ) iprof 
          Call Rtlimb_ErrorReport(errorstatus_fatal, errMessage, NameOfRoutine)
          If (lhook) Call dr_hook('RTLIMB_TRACERAY_2D',1,zhook_handle)
          Return
        End If
    
      End Do

    End Do

  End If

  !-----------------------------------------------------------------
  ! 2. Interpolate tangent thetas to fixed pressure levels
  !-----------------------------------------------------------------

  Do iprof = 1, nprofiles

    lv => limb_views(iprof)

    If ( lv%ltan_pres ) Then
      Call rtlimb_intex(                            &
             lv%ntan,                               &
             nftan,                                 &
             Log(lv%p_tan(:)),                      &
             Log(profiles(lv%icntr,iprof)%p(iftan)),&
             lv%theta_tan(:),                       & 
             theta_ftan(iprof, :))
    Else
      Call rtlimb_intex(                            &
             lv%ntan,                               &
             nftan,                                 &
             lv%z_tan(:),                           &
             profiles(lv%icntr,iprof)%z(iftan),     &
             lv%theta_tan(:),                       & 
             theta_ftan(iprof, :))
    End If
  End Do

  ! Loop through slices
  Do iprof = 1, nprofiles

    icntr = limb_views(iprof)%icntr

    !-----------------------------------------------------------------
    ! 2. Fill profile quantities, map to orientation used in raytracing 
    !    routines (Note: raytracing routines have arrays in increasing height)
    !-----------------------------------------------------------------

    Do ihoriz = 1, nhoriz

      prof => profiles(ihoriz, iprof)

      Do i = 1, nlevels
        i_r = nlevels + 1 - i
        z(i, ihoriz) = prof%z( i_r )
        p(i, ihoriz) = prof%p( i_r )
        t(i, ihoriz) = prof%t( i_r )
        h2o(i, ihoriz) = prof%q( i_r )
        o3(i, ihoriz) = prof%o3( i_r )
      End Do

    End Do

    ! 2.1 Calculate refractivity etc
    !--------------------------
    Do ihoriz = 1, nhoriz
      Do i = 1, nlevels
        lndn( i, ihoriz ) =          &
          &    p(i, ihoriz) * avog * 1.0E-4_jprb / runi       &
          &    / t(i, ihoriz)

        ! refractivity
        sigma2 = (1342.5_jprb*0.0001_jprb)**2

        refrac( i, ihoriz ) =        &
           &  1.0E-8_jprb * p(i, ihoriz) / atmb               &
           &  * tref / t(i, ihoriz)                      &
           &  *  (    8342.54_jprb                           &
           &       + 2406147.0_jprb / ( 130.0_jprb - sigma2 )     &
           &       +   15998.0_jprb / (  38.9_jprb - sigma2 )    )     
      End Do
    End Do

    Where(lndn(:,:) > argmin)
      lndn(:,:) = Log( lndn(:,:) )
    Elsewhere
      lndn(:,:) = logmin
    End Where

    !-------------------------------------
    ! 3) Calculate nr values
    !-------------------------------------

    Call rtlimb_calc_nr_2d(nlevels,nhoriz, profiles(icntr, iprof)%radcrv,     &
           z, refrac, radius, nr)
!    Do i = 1, nftan
!      a(i) = radius( nlevels + 1 - iftan(i), icntr )
!    End Do

    !----------------------
    ! 4) Perform raytracing
    !----------------------

    msplit(:) = mpath_split
    Call rtlimb_calc_pathCG_2d( nftan, nlevels, nhoriz, msplit,           &
          &  limb_views(iprof)%dtheta*deg2rad, icntr,                     &
          &  theta_ftan(iprof,:)*deg2rad, nlevels+1-iftan(:),             &
          &  refrac, radius, nr, t, h2o, o3, lndn,                        &
          &  ds, vlev, cgt)

!Print*, 'a', a
!    Call rtlimb_calc_pathrk( nftan, nlevels, nhoriz, msplit,             &
!          &      limb_views(iprof)%dthetas*deg2rad,                      &
!          &      a, refrac, radius, t, h2o, o3, lndn,                    &
!          &      ds, vlev, cgt)
    vlev(:, :, 4, :) = vlev(:, :, 4, :) - profiles(icntr, iprof)%radcrv
 
    !-----------------------------------------------------------------
    ! 5) Fill output variables
    !-----------------------------------------------------------------

    Do i = 1, nftan
      npth = 2*iftan(i) - 1

      ray => rays(i,iprof)
      geom => geoms(i,iprof)

      ray%nlevels = npth
      ray%ozone_Data = .TRUE.
      Allocate( ray%p(npth), stat= alloc_status(1) )
      Allocate( ray%t(npth), stat= alloc_status(2) )
      Allocate( ray%o3(npth), stat= alloc_status(3) )
      Allocate( ray%q(npth), stat= alloc_status(4) )
      Allocate( ray%z(npth), stat= alloc_status(5) )
      Allocate( ray%cgt(npth), stat= alloc_status(6) )
      Allocate( ray%cgw(npth), stat= alloc_status(7) )
      Allocate( geom%pth(npth), stat= alloc_status(8) )

      If( Any(alloc_status(:) /= 0) ) Then
         errorstatus(iprof) = errorstatus_fatal
         Write( errMessage,                                              &
                '( "allocation of raytracing results for slice ", i2)' ) iprof
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         If (lhook) Call dr_hook('RTLIMB_TRACERAY_2D',1,zhook_handle)
         Return
      End If

      ray%p(1:iftan(i))   = profiles(icntr,iprof)%p(1:iftan(i))

      Do l = 1, iftan(i) - 1
        i_r = nlevels-l+1
        ray%t(l) = vlev(i, i_r, 1, 1)
        ray%q(l) = vlev(i, i_r, 2, 1)
        ray%o3(l)= vlev(i, i_r, 3, 1)
        ray%z(l) = vlev(i, i_r, 4, 1)

        ray%cgt(l+1)  = cgt(i, nlevels-l, 4, 1)
        ray%cgw(l+1)  = cgt(i, nlevels-l, 5, 1)
        geom%pth(l+1) = ds (i, nlevels-l, 1 )
      End Do
      ray%cgt(1)  = ray%cgt(2)
      ray%cgw(1)  = ray%cgw(2)
      geom%pth(1) = geom%pth(2)

      l = iftan(i)
      i_r = nlevels-l+1
      ray%t(l) = vlev(i, i_r, 1, 1)
      ray%q(l) = vlev(i, i_r, 2, 1)
      ray%o3(l)= vlev(i, i_r, 3, 1)
      ray%z(l) = vlev(i, i_r, 4, 1)

      Do l = 1, iftan(i) - 1

        j = iftan(i) + l
        k = nlevels-iftan(i) + 1 + l
        ray%t(j) = vlev(i, k, 1, 2)
        ray%q(j) = vlev(i, k, 2, 2)
        ray%o3(j)= vlev(i, k, 3, 2)
        ray%z(j) = vlev(i, k, 4, 2)
        ray%p(j) = ray%p(iftan(i)-l)

        ray%cgt(j)  = cgt(i, k-1, 4, 2)
        ray%cgw(j)  = cgt(i, k-1, 5, 2)
        geom%pth(j) = ds (i, k-1, 2 )

      End Do

    End Do    ! End rays loop (i)

  End Do      ! End slices loop (iprof) 

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_2D',1,zhook_handle)

  Return

End Subroutine rtlimb_traceray_2d
