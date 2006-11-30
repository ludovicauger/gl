!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_traceray_1d_ad(&
         errorstatus,  & ! out
         id_inst,      & ! in
         nprofiles,    & ! in
         nlevels,      & ! in 
         nftan,        & ! in
         iftan,        & ! in
         lcalc_z,      & ! in
         profiles,     & ! in
         profiles_ad,  & ! inout
         rays,         & ! in
         rays_ad,      & ! inout
         geoms,        & ! in
         geoms_ad)       ! inout

  ! Description
  ! AD routine performing 1d raytracing for several profiles for several
  ! pencil beams.
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   15/01/2004  Original - Niels Bormann
  !        19/12/2005  Modifications for MLS  (N. Bormann)

  Use rtlimb_const, Only :     &
        errorstatus_success,   &
        errorstatus_info,      &
        errorstatus_fatal,     &
        inst_id_mipas,         &
        inst_id_mls,           &
        inst_name,             &
        tref,                  &
        atmb,                  &
        runi,                  &
        avog,                  &
        gravity,               &
        argmin,                &
        logmin,                &
        mpath_split

  Use rtlimb_types, Only :    &
        profile_Type,         &
        geometry_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

#include "rtlimb_errorreport.h"
#include "rtlimb_calc_z.h"
#include "rtlimb_calc_z_ad.h"
#include "rtlimb_calc_zg.h"
#include "rtlimb_calc_zg_ad.h"
#include "rtlimb_calc_nr.h"
#include "rtlimb_calc_nr_ad.h"
#include "rtlimb_calc_path.h"
#include "rtlimb_calc_pathcg.h"
#include "rtlimb_calc_pathcg_ad.h"
#include "rtlimb_g_lat.h"
#include "rtlimb_e_rad.h"

  ! Arguments
  Integer(Kind=jpim),  Intent(in)    :: id_inst
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: nlevels  ! Number of levels per profile
  Integer(Kind=jpim),  Intent(in)    :: nftan
  Integer(Kind=jpim),  Intent(in)    :: iftan(nftan)  ! Indices for 
                                                          ! fixed pencil beams
  Logical,             Intent(in)    :: lcalc_z   ! Calculation of 
                                                   ! geometric height required?
  Type(profile_Type),  Intent(in),    Target :: profiles(nprofiles)
  Type(profile_Type),  Intent(inout), Target :: profiles_ad(nprofiles)
  Type(profile_Type),  Intent(in),    Target :: rays(nftan,nprofiles)
  Type(profile_Type),  Intent(inout), Target :: rays_ad(nftan,nprofiles)
  Type(geometry_Type), Intent(in),    Target :: geoms(nftan,nprofiles)
  Type(geometry_Type), Intent(inout), Target :: geoms_ad(nftan,nprofiles)
  Integer(Kind=jpim),  Intent (out),  Target :: errorstatus(nprofiles)! return code 

  ! Local Variables

  Type(profile_Type),  Pointer  :: prof
  Type(profile_Type),  Pointer  :: prof_ad
  Type(profile_Type),  Pointer  :: ray
  Type(profile_Type),  Pointer  :: ray_ad
  Type(geometry_Type), Pointer  :: geom
  Type(geometry_Type), Pointer  :: geom_ad

  Real(Kind=jprb)    :: a( nftan, nprofiles )
  Real(Kind=jprb)    :: a_ad( nftan )
  Real(Kind=jprb)    :: z(nlevels, nprofiles)     ! Height [m], increasing
  Real(Kind=jprb)    :: z_ad(nlevels)    
  Real(Kind=jprb)    :: t(nlevels, nprofiles)     ! Temperature [K], order as z
  Real(Kind=jprb)    :: t_ad(nlevels)     
  Real(Kind=jprb)    :: h2o(nlevels, nprofiles)   ! H2O vol.mix.rat.[ppmv],as z
  Real(Kind=jprb)    :: h2o_ad(nlevels)   
  Real(Kind=jprb)    :: o3(nlevels, nprofiles)    ! O3 vol.mix.rat.[ppmv], as z
  Real(Kind=jprb)    :: o3_ad(nlevels)    
  Real(Kind=jprb)    :: lndn(nlevels, nprofiles)  ! Log(number density)
  Real(Kind=jprb)    :: lndn_ad(nlevels)  
  Real(Kind=jprb)    :: dn(nlevels, nprofiles)    ! number density
  Real(Kind=jprb)    :: dn_ad(nlevels)   
  Real(Kind=jprb)    :: refrac(nlevels, nprofiles)! Refractivity
  Real(Kind=jprb)    :: refrac_ad(nlevels)
  Real(Kind=jprb)    :: radius(nlevels, nprofiles)! Radius from Earth's centre
  Real(Kind=jprb)    :: radius_ad(nlevels)
  Real(Kind=jprb)    :: nr(nlevels, nprofiles)    ! Impact parameter
  Real(Kind=jprb)    :: nr_ad(nlevels)   
  Real(Kind=jprb)    :: ds(nftan,nlevels-1)       ! Layer path lengths [m]
  Real(Kind=jprb)    :: ds_ad(nftan,nlevels-1)  
  Real(Kind=jprb)    :: dtheta(nftan,nlevels-1)   ! Angle theta
  Real(Kind=jprb)    :: dtheta_ad(nftan,nlevels-1) 
  Real(Kind=jprb)    :: cgt(nftan,nlevels-1,5)    ! CG temperatures [K]
  Real(Kind=jprb)    :: cgt_ad(nftan,nlevels-1,5) 
  Real(Kind=jprb)    :: sigma2  ! Middle wavenumber squared
  Real(Kind=jprb)    :: zgsurf      ! Surface geopotential
  Real(Kind=jprb)    :: zgsurf_ad     
  Real(Kind=jprb)    :: psurf_ad     

  Integer(Kind=jpim) :: npth    ! number of levels for one ray
  Integer(Kind=jpim) :: i, j, l
  Integer(Kind=jpim) :: i_r
  Integer(Kind=jpim) :: iprof
  Integer(Kind=jpim) :: ilowest

  Integer(Kind=jpim) :: alloc_status(12)
  Character (len=80) :: errMessage
  Character (len=21) :: NameOfRoutine = 'rtlimb_traceray_1d_ad'

  Real(Kind=jprb)    :: zhook_handle

!=====================================================

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_AD',0,zhook_handle)
  errorstatus     = errorstatus_success
  alloc_status(:) = 0
  ilowest         = Maxval(iftan)

  !------------------------------------
  ! Loop through profiles
  !------------------------------------

  Do iprof = 1, nprofiles

    prof    => profiles(iprof)
    prof_ad => profiles_ad(iprof)

    !------------------------------------
    ! 1. Calculate geometric height if requested
    !------------------------------------

    If ( lcalc_z ) Then

      Allocate(prof%zg(prof%nlevels), stat=alloc_status(1))

      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_AD',1,zhook_handle)
        Return
      End If

      zgsurf =  prof%z(ilowest) * rtlimb_g_lat( prof%lat )/ gravity     &
          &       /( prof%z(ilowest) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)
      Call rtlimb_calc_zg(prof,        &
          &        prof%p(ilowest),    &
          &        zgsurf)
      Call rtlimb_calc_z(prof)

    End If

    !-----------------------------------------------------------------
    ! 2. Fill profile quantities, map to orientation used in raytracing 
    !    routines (Note: raytracing routines have arrays in increasing height)
    !-----------------------------------------------------------------

    Do i = 1, nlevels
      i_r = nlevels + 1 - i
      z( i, iprof )   = prof%z( i_r )
      t( i, iprof )   = prof%t( i_r )
      h2o( i, iprof ) = prof%q( i_r )
      o3( i, iprof )  = prof%o3( i_r )

      ! Log(number density)
      dn( i, iprof ) =   prof%p( i_r ) * avog * 1.0E-4_jprb / runi           &
        &       / prof%t( i_r )

      ! refractivity
      Select Case (id_inst)
        Case (inst_id_mipas)
          sigma2 = (1342.5_jprb*0.0001_jprb)**2
          refrac( i, iprof ) =        &
            &  1.0E-8_jprb * prof%p( i_r ) / atmb               &
            &  * tref / prof%t( i_r )                           &
            &  *  (    8342.54_jprb                             &
            &       + 2406147.0_jprb / ( 130.0_jprb - sigma2 )  &
            &       +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
!  K&L Water Vapour correction only appropriate for 405-644nm, so comment out
!            &  - 1.0E-8 * WPP * ( 3.7345 - 0.0401 * sigma2 )
!            WPP - water vapour partial presure [mb]
        Case (inst_id_mls)
          refrac( i, iprof ) = (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r ))&
            &    * ( 1._jprb + 4810._jprb * prof%q( i_r )/1.6079272e+6_jprb  &
            &      / prof%t( i_r ) )
        Case Default
         errorstatus(:) = errorstatus_fatal
         Write( errMessage,                                              &
                '( "no refractivity implemented for ", A)' ) inst_name(id_inst)
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Return
      End Select
    End Do

    Where(dn(:, iprof) > argmin)
      lndn(:, iprof) = Log( dn(:, iprof) )
    Elsewhere
      lndn(:, iprof) = logmin
    End Where

    !-----------------------------------------------------------------
    ! 3. Calculate impact parameter values on given grid
    !-----------------------------------------------------------------

    Call rtlimb_calc_nr(nlevels,prof%radcrv, &
      &  z(:, iprof), refrac(:, iprof), radius(:, iprof), nr(:, iprof))

    !-----------------------------------------------------------------
    ! 4. Extract impact parameters for requested pencil beams and perform
    !    ray tracing
    !-----------------------------------------------------------------

    Do i = 1, nftan
      a(i, iprof) = nr( nlevels + 1 - iftan(i), iprof )
    End Do
    Call rtlimb_calc_pathCG( nftan, nlevels, mpath_split,     &
     &      a(:, iprof), refrac(:, iprof), radius(:, iprof),  &
     &      nr(:, iprof), t(:, iprof), h2o(:, iprof),         &
     &      o3(:, iprof), lndn(:, iprof),                     &
     &      ds, dtheta, cgt)

  End Do         ! End profile loop direct model

  !------------------------------------------
  !  Adjoint part
  !------------------------------------------

  Do iprof = 1, nprofiles

    prof    => profiles(iprof)
    prof_ad => profiles_ad(iprof)

    ! Initialise
    a_ad(:)        = 0.0_jprb
    z_ad(:)        = 0.0_jprb
    t_ad(:)        = 0.0_jprb
    h2o_ad(:)      = 0.0_jprb
    o3_ad(:)       = 0.0_jprb
    dn_ad(:)       = 0.0_jprb
    lndn_ad(:)     = 0.0_jprb
    refrac_ad(:)   = 0.0_jprb
    radius_ad(:)   = 0.0_jprb
    nr_ad(:)       = 0.0_jprb
    ds_ad(:,:)     = 0.0_jprb
    dtheta_ad(:,:) = 0.0_jprb
    cgt_ad(:,:,:)  = 0.0_jprb

    !-----------------------------------------------------------------
    ! AD.5 Fill output variables
    !-----------------------------------------------------------------

    Do i = nftan, 1, -1

      j = 2*iftan(i)-1
      Do l = 1, iftan(i)-1

        ray_ad  => rays_ad(i,iprof)
        geom    => geoms(i,iprof)
        geom_ad => geoms_ad(i,iprof)

        geom_ad%pth(l+1) = geom_ad%pth(l+1) + geom_ad%pth(j)
        ray_ad%cgw(l+1)  = ray_ad%cgw(l+1) + ray_ad%cgw(j)
        ray_ad%cgt(l+1)  = ray_ad%cgt(l+1) + ray_ad%cgt(j)

        prof_ad%z(l)  = prof_ad%z(l)  + ray_ad%z(j) 
        prof_ad%q(l)  = prof_ad%q(l)  + ray_ad%q(j) 
        prof_ad%o3(l) = prof_ad%o3(l) + ray_ad%o3(j) 
        prof_ad%t(l)  = prof_ad%t(l)  + ray_ad%t(j) 

        j = j - 1
      End Do

      geom_ad%pth(2) = geom_ad%pth(2) + geom_ad%pth(1)
      ray_ad%cgw(2)  = ray_ad%cgw(2)  + ray_ad%cgw(1)
      ray_ad%cgt(2)  = ray_ad%cgt(2)  + ray_ad%cgt(1)

      Do l = iftan(i)-1, 1, -1
        ds_ad (i, nlevels-l ) = ds_ad (i, nlevels-l )         &
          & +                                   geom_ad%pth(l+1)
        cgt_ad(i, nlevels-l, 5) = cgt_ad(i, nlevels-l, 5)     &
          & +                                   ray_ad%cgw(l+1)
        cgt_ad(i, nlevels-l, 4) = cgt_ad(i, nlevels-l, 4)     &
          & +                                   ray_ad%cgt(l+1)
      End Do

      prof_ad%z(1:iftan(i)) = prof_ad%z(1:iftan(i))                       &
       &                                           + ray_ad%z(1:iftan(i))
      prof_ad%q(1:iftan(i)) = prof_ad%q(1:iftan(i))                       &
       &                                           + ray_ad%q(1:iftan(i)) 
      prof_ad%o3(1:iftan(i)) = prof_ad%o3(1:iftan(i))                     &
       &                                           + ray_ad%o3(1:iftan(i))
      prof_ad%t(1:iftan(i)) = prof_ad%t(1:iftan(i))                       &
       &                                           + ray_ad%t(1:iftan(i))

    End Do

    !-----------------------------------------------------------------
    ! AD.4 Extract impact parameters for requested pencil beams and perform
    !    ray tracing
    !-----------------------------------------------------------------

    Call rtlimb_calc_pathcg_ad( nftan, nlevels, mpath_split,               &
     &      a(:, iprof), a_ad, refrac(:, iprof), refrac_ad,                &
     &      radius(:, iprof), radius_ad, nr(:, iprof), nr_ad,              &
     &      t(:, iprof), t_ad, h2o(:, iprof), h2o_ad,                      &
     &      o3(:, iprof), o3_ad, lndn(:, iprof), lndn_ad,                  &
     &      ds_ad, dtheta_ad, cgt_ad)
    Do i = nftan, 1, -1
      nr_ad( nlevels + 1 - iftan(i) ) =                                    &
     &                        nr_ad( nlevels + 1 - iftan(i) ) + a_ad(i)
    End Do

    !-----------------------------------------------------------------
    ! AD.3 Calculate impact parameter values on given grid
    !-----------------------------------------------------------------

    Call rtlimb_calc_nr_ad(nlevels,prof%radcrv, &
      &    z(:, iprof), z_ad, refrac(:, iprof), refrac_ad, radius_ad, nr_ad)

    Where(lndn(:, iprof) > argmin)
      dn_ad(:) = dn_ad(:)      + lndn_ad(:) / dn(:, iprof)
    End Where

    !-----------------------------------------------------------------
    ! AD.2 Fill profile quantities, map to orientation used raytracing
    !     routines (Note: raytracing routines have arrays in increasing height)
    !-----------------------------------------------------------------

    Do i = nlevels, 1, -1
      i_r = nlevels + 1 - i

      ! refractivity
      Select Case (id_inst)
        Case (inst_id_mipas)
          sigma2 = (1342.5_jprb*0.0001_jprb)**2    
          prof_ad%t( i_r ) =                                     &
            &     prof_ad%t( i_r )                               &
            &  - 1.0E-8_jprb * prof%p( i_r ) / atmb              &
            & * tref*refrac_ad( i )                              &
            & /(prof%t( i_r ) * prof%t( i_r ))                   &
            & *  (    8342.54_jprb                               &
            &    + 2406147.0_jprb / ( 130.0_jprb - sigma2 )      &
            &    +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
        Case (inst_id_mls)
          prof_ad%t( i_r ) = prof_ad%t( i_r )                              &
             & - 7.76e-5_jprb * prof%p( i_r )                              &
             &             / prof%t( i_r )**2                              &
             & * ( 1._jprb + 4810._jprb * prof%q( i_r )/1.6079272e+6_jprb  &
             &     / prof%t( i_r ) )  *            refrac_ad( i )          &
             & - (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r ))            &
             & *  4810._jprb / 1.6079272e+6_jprb                           &
             &    * prof%q( i_r ) / prof%t( i_r )**2 * refrac_ad( i )
          prof_ad%q( i_r ) = prof_ad%q( i_r )                              &
             & + (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r ))            &
             & *  4810._jprb / 1.6079272e+6_jprb                           &
             &    / prof%t( i_r )                     * refrac_ad( i )
       End Select

      ! Log(number density)
      prof_ad%t( i_r ) = prof_ad%t( i_r )         &
        & -1._jprb * prof%p( i_r ) * avog * 1.0E-4_jprb / runi       &
        & /(prof%t( i_r ) * prof%t( i_r ))        &
        & * dn_ad( i )

      prof_ad%o3( i_r ) = prof_ad%o3( i_r )  + o3_ad( i )
      prof_ad%q( i_r )  = prof_ad%q( i_r )   + h2o_ad( i )
      prof_ad%t( i_r )  = prof_ad%t(i_r  )   + t_ad( i )
      prof_ad%z( i_r )  = prof_ad%z( i_r )   + z_ad( i )
    End Do

    !------------------------------------
    ! AD.1. Calculate geometric height if requested
    !------------------------------------

    If ( lcalc_z ) Then

      zgsurf_ad = 0.0_jprb
      psurf_ad = 0.0_jprb

      Allocate( prof_ad%zg(prof%nlevels), stat=alloc_status(1))
      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of zg-ad for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_AD',1,zhook_handle)
        Return
      End If

      prof_ad%zg = 0.0_jprb

      zgsurf =  prof%z(ilowest) * rtlimb_g_lat( prof%lat )/ gravity     &
          &       /( prof%z(ilowest) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)

      Call rtlimb_calc_z_ad(prof,prof_ad)
      Call rtlimb_calc_zg_ad(prof,             &
                      prof_ad,          &
                      prof%p(ilowest),  &
                      psurf_ad,         &
                      zgsurf,           &
                      zgsurf_ad)
      prof_ad%z(ilowest) = prof_ad%z(ilowest)                           &
       &     + rtlimb_g_lat( prof%lat ) / gravity * zgsurf_ad           &
       &    /( prof%z(ilowest) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)**2

      Deallocate( prof%zg, stat=alloc_status(1))
      Deallocate( prof_ad%zg, stat=alloc_status(2))
      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of zg-ad for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_AD',1,zhook_handle)
        Return
      End If

    End If

  End Do

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_traceray_1d_ad
