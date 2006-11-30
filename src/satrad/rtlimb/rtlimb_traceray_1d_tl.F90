!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_traceray_1d_tl(&
         errorstatus,  & ! out
         id_inst,      & ! in
         nprofiles,    & ! in
         nlevels,      & ! in
         nftan,        & ! in
         iftan,        & ! in
         lcalc_z,      & ! in
         profiles,     & ! in
         profiles_tl,  & ! in
         rays,         & ! out
         rays_tl,      & ! out
         geoms,        & ! out
         geoms_tl)       ! out

  ! Description
  ! TL routine performing 1d raytracing for several profiles for several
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

  Use rtlimb_types, Only :   &
        profile_Type,        &
        geometry_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

#include "rtlimb_errorreport.h"
#include "rtlimb_calc_z.h"
#include "rtlimb_calc_z_tl.h"
#include "rtlimb_calc_zg.h"
#include "rtlimb_calc_zg_tl.h"
#include "rtlimb_calc_nr.h"
#include "rtlimb_calc_nr_tl.h"
#include "rtlimb_calc_path.h"
#include "rtlimb_calc_pathcg.h"
#include "rtlimb_calc_pathcg_tl.h"  
#include "rtlimb_g_lat.h"
#include "rtlimb_e_rad.h"

  Integer(Kind=jpim),  Intent(in)  :: id_inst
  Integer(Kind=jpim),  Intent(in)  :: nprofiles
  Integer(Kind=jpim),  Intent(in)  :: nlevels   ! Number of levels per profile
  Integer(Kind=jpim),  Intent(in)  :: nftan
  Integer(Kind=jpim),  Intent(in)  :: iftan(nftan)  ! Indices for 
                                                    ! fixed pencil beams
  Logical,             Intent(in)  :: lcalc_z   ! Calculation of 
                                               ! geometric height required?
  Type(profile_Type),  Intent(in),  Target :: profiles(nprofiles)
  Type(profile_Type),  Intent(in),  Target :: profiles_tl(nprofiles)
  Type(profile_Type),  Intent(out), Target :: rays(nftan,nprofiles)
  Type(profile_Type),  Intent(out), Target :: rays_tl(nftan,nprofiles)
  Type(geometry_Type), Intent(out), Target :: geoms(nftan,nprofiles)
  Type(geometry_Type), Intent(out), Target :: geoms_tl(nftan,nprofiles)
  Integer(Kind=jpim),  Intent(out) :: errorstatus(nprofiles) ! return code 

  ! Local Variables

  Type(profile_Type),  Pointer  :: prof
  Type(profile_Type),  Pointer  :: prof_tl
  Type(profile_Type),  Pointer  :: ray
  Type(profile_Type),  Pointer  :: ray_tl
  Type(geometry_Type), Pointer  :: geom
  Type(geometry_Type), Pointer  :: geom_tl

  Real(Kind=jprb)    :: a( nftan,nprofiles )
  Real(Kind=jprb)    :: a_tl( nftan )
  Real(Kind=jprb)    :: z(nlevels,nprofiles)     ! Height [m], increasing
  Real(Kind=jprb)    :: z_tl(nlevels)     
  Real(Kind=jprb)    :: t(nlevels,nprofiles)     ! Temperature [K], order as z
  Real(Kind=jprb)    :: t_tl(nlevels)     
  Real(Kind=jprb)    :: h2o(nlevels,nprofiles)   ! H2O vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)    :: h2o_tl(nlevels)   
  Real(Kind=jprb)    :: o3(nlevels,nprofiles)    ! O3 vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)    :: o3_tl(nlevels)    
  Real(Kind=jprb)    :: lndn(nlevels,nprofiles)  ! Log(number density)
  Real(Kind=jprb)    :: lndn_tl(nlevels)  
  Real(Kind=jprb)    :: dn(nlevels,nprofiles)    ! number density
  Real(Kind=jprb)    :: dn_tl(nlevels)    
  Real(Kind=jprb)    :: refrac(nlevels,nprofiles)! Refractivity
  Real(Kind=jprb)    :: refrac_tl(nlevels)
  Real(Kind=jprb)    :: radius(nlevels,nprofiles)! Radius from Earth's centre
  Real(Kind=jprb)    :: radius_tl(nlevels)
  Real(Kind=jprb)    :: nr(nlevels,nprofiles)    ! Impact parameter
  Real(Kind=jprb)    :: nr_tl(nlevels)    
  Real(Kind=jprb)    :: ds(nftan,nlevels-1)     ! Layer path lengths [m]
  Real(Kind=jprb)    :: ds_tl(nftan,nlevels-1)  
  Real(Kind=jprb)    :: dtheta(nftan,nlevels-1) ! Angle theta
  Real(Kind=jprb)    :: dtheta_tl(nftan,nlevels-1) 
  Real(Kind=jprb)    :: cgt(nftan,nlevels-1,5)  ! CG temperatures [K]
  Real(Kind=jprb)    :: cgt_tl(nftan,nlevels-1,5)  
  Real(Kind=jprb)    :: sigma2  ! Middle wavenumber squared
  Real(Kind=jprb)    :: zgsurf      ! Surface geopotential
  Real(Kind=jprb)    :: zgsurf_tl     

  Integer(Kind=jpim) :: npth    ! number of levels for one ray
  Integer(Kind=jpim) :: i, j, l
  Integer(Kind=jpim) :: i_r
  Integer(Kind=jpim) :: iprof
  Integer(Kind=jpim) :: ilowest


  Integer(Kind=jpim) :: alloc_status(8)
  Character (len=80) :: errMessage
  Character (len=21) :: NameOfRoutine = 'rtlimb_traceray_1d_tl'

  Real(Kind=jprb)    :: zhook_handle

!=====================================================

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',0,zhook_handle)
  errorstatus     = errorstatus_success
  alloc_status(:) = 0
  ilowest         = Maxval(iftan)

  !------------------------------------
  ! Loop through profiles
  !------------------------------------

  Do iprof = 1, nprofiles

    prof    => profiles(iprof)
    prof_tl => profiles_tl(iprof)

    !------------------------------------
    ! 1. Calculate geometric height if requested
    !------------------------------------

    If ( lcalc_z ) Then

      Allocate(prof%zg(prof%nlevels), stat=alloc_status(1))

      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)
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
      z( i,iprof )   = prof%z( i_r )
      t( i,iprof )   = prof%t( i_r )
      h2o( i,iprof ) = prof%q( i_r )
      o3( i,iprof )  = prof%o3( i_r )

      ! number density
      dn( i,iprof ) =   prof%p( i_r ) * avog * 1.0E-4_jprb / runi           &
        &       / prof%t( i_r  )

      ! refractivity
      Select Case (id_inst)
        Case (inst_id_mipas)
          sigma2 = (1342.5_jprb*0.0001_jprb)**2
          refrac( i,iprof ) =                                                &
            &  1.0E-8_jprb * prof%p( i_r ) / atmb                            &
            &  * tref / prof%t( i_r )                                        &
            &  *  (    8342.54_jprb                                          &
            &       + 2406147.0_jprb / ( 130.0_jprb - sigma2 )               &
            &       +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
!   K&L Water Vapour correction only appropriate for 405-644nm, so comment out
!           &  - 1.0E-8 * WPP * ( 3.7345 - 0.0401 * sigma2 )
!           WPP - water vapour partial presure [mb]
        Case (inst_id_mls)
          refrac( i,iprof ) = (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r )) &
            * ( 1._jprb + 4810._jprb * prof%q( i_r )/1.6079272e+6_jprb/prof%t( i_r ))
        Case Default
         errorstatus(:) = errorstatus_fatal
         Write( errMessage,                                              &
                '( "no refractivity implemented for ", A)' ) inst_name(id_inst)
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         Return
      End Select

    End Do

    Where(dn(:,iprof) > argmin)
      lndn(:,iprof) = Log( dn(:,iprof) )
    Elsewhere
      lndn(:,iprof) = logmin
    End Where

    !-----------------------------------------------------------------
    ! 3. Calculate impact parameter values on given grid
    !-----------------------------------------------------------------

    Call rtlimb_calc_nr(nlevels,prof%radcrv, &
     &         z(:,iprof), refrac(:,iprof), radius(:,iprof), nr(:,iprof))

    !-----------------------------------------------------------------
    ! 4. Extract impact parameters for requested pencil beams and perform
    !    ray tracing
    !-----------------------------------------------------------------

    Do i = 1, nftan
      a(i,iprof) = nr( nlevels + 1 - iftan(i),iprof )
    End Do
    Call rtlimb_calc_pathCG( nftan, nlevels, mpath_split,      &
     &      a(:,iprof), refrac(:,iprof), radius(:,iprof),      &
     &      nr(:,iprof), t(:,iprof), h2o(:,iprof), o3(:,iprof),&
     &      lndn(:,iprof),                                     &
     &      ds, dtheta, cgt)

  !-----------------------------------------------------------------
  ! 5. Fill output variables
  !-----------------------------------------------------------------

    Do i = 1, nftan

      ray => rays(i,iprof)
      geom => geoms(i,iprof)

      npth = 2*iftan(i) - 1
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
         errorstatus(:) = errorstatus_fatal
         Write( errMessage,                                         &
                '( "allocation of raytracing results for prof ", i2)' ) iprof
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)
         Return
      End If

      ray%p(1:iftan(i))   = prof%p(1:iftan(i))
      ray%t(1:iftan(i))   = prof%t(1:iftan(i))
      ray%o3(1:iftan(i))  = prof%o3(1:iftan(i))
      ray%q(1:iftan(i))   = prof%q(1:iftan(i))
      ray%z(1:iftan(i))   = prof%z(1:iftan(i))

      Do l = 1, iftan(i)-1
        ray%cgt(l+1)  = cgt(i, nlevels-l, 4)
        ray%cgw(l+1)  = cgt(i, nlevels-l, 5)
        geom%pth(l+1) = ds (i, nlevels-l )
      End Do

      ray%cgt(1)  = ray%cgt(2)
      ray%cgw(1)  = ray%cgw(2)
      geom%pth(1) = geom%pth(2)

      j = iftan(i)
      Do l = iftan(i)-1, 1, -1
        j = j + 1
        ray%p(j)    = prof%p(l)
        ray%t(j)    = prof%t(l)
        ray%o3(j)   = prof%o3(l)
        ray%q(j)    = prof%q(l)
        ray%z(j)    = prof%z(l)

        ray%cgt(j)  = ray%cgt(l+1) 
        ray%cgw(j)  = ray%cgw(l+1) 
        geom%pth(j) = geom%pth(l+1)

      End Do

    End Do

  End Do               ! End profile loop

  !------------------------------------------
  !  TL part
  !------------------------------------------

  !------------------------------------
  ! Loop through profiles
  !------------------------------------

  Do iprof = 1, nprofiles

    prof    => profiles(iprof)
    prof_tl => profiles_tl(iprof)

    !------------------------------------
    ! TL.1 Calculate geometric height if requested
    !------------------------------------

    If ( lcalc_z ) Then

      Allocate(prof_tl%zg(prof%nlevels), stat=alloc_status(1))
     prof_tl%zg = 0._jprb
      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of tl-zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)
        Return
      End If

      zgsurf =  prof%z(ilowest) * rtlimb_g_lat( prof%lat )/ gravity     &
          &       /( prof%z(ilowest) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)

      zgsurf_tl = rtlimb_g_lat( prof%lat ) / gravity                     &
          & /( prof%z(ilowest) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)**2 &
          & * prof_tl%z(ilowest)
      Call rtlimb_calc_zg_tl(prof,       &
          &           prof_tl,           &
          &           prof%p(ilowest),   &
          &           0.0_jprb,               &
          &           zgsurf,            &
          &           zgsurf_tl)
      Call rtlimb_calc_z_tl(prof, prof_tl)

      Deallocate(prof%zg, stat=alloc_status(1))
      Deallocate(prof_tl%zg, stat=alloc_status(2))

      If( Any( alloc_status(:) /= 0 ) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of tl-zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)
        Return
      End If

    End If

    !-----------------------------------------------------------------
    ! TL.2 Fill profile quantities, map to orientation in raytracing routines
    !    (Note: raytracing routines have arrays in increasing height)
    !-----------------------------------------------------------------

    Do i = 1, nlevels
      i_r = nlevels + 1 - i
      z_tl( i )   = prof_tl%z( i_r )
      t_tl( i )   = prof_tl%t( i_r )
      h2o_tl( i ) = prof_tl%q( i_r )
      o3_tl( i )  = prof_tl%o3( i_r )

      ! Log(number density)
      dn_tl( i ) =        &
        & -1._jprb * prof%p( i_r ) * avog * 1.0E-4_jprb / runi     &
        & /(prof%t( i_r ) * prof%t( i_r ))      &
        & * prof_tl%t( i_r )

      ! refractivity
      Select Case (id_inst)
        Case (inst_id_mipas)
          sigma2 = (1342.5_jprb*0.0001_jprb)**2
          refrac_tl( i ) =    &
            & - 1.0E-8_jprb * prof%p( i_r ) / atmb                &
            & * tref * prof_tl%t( i_r )                           & 
            & /(prof%t( i_r ) * prof%t( i_r ))                    &
            & *  (    8342.54_jprb                                &
            &    + 2406147.0_jprb / ( 130.0_jprb - sigma2 )       &
            &    +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
!   K&L Water Vapour correction only appropriate for 405-644nm, so comment out
!           &  - 1.0E-8 * WPP * ( 3.7345 - 0.0401 * sigma2 )
!           WPP - water vapour partial presure [mb]
        Case (inst_id_mls)
          refrac_tl( i ) = (-7.76e-5_jprb * prof%p( i_r )                  &
             &             / prof%t( i_r )**2) * prof_tl%t( i_r )          &
             & * ( 1._jprb + 4810._jprb * prof%q( i_r )/1.6079272e+6_jprb  &
             &     / prof%t( i_r ) )                                       &
             & + (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r ))            &
             & *  4810._jprb / 1.6079272e+6_jprb                           &
             &    * (    prof_tl%q( i_r ) / prof%t( i_r )                  &
             &         -  prof%q( i_r ) / prof%t( i_r )**2 * prof_tl%t( i_r ) )
      End Select


    End Do

    Where(lndn(:,iprof) > argmin)
      lndn_tl(:) = dn_tl(:)/dn(:,iprof) 
    Elsewhere
      lndn_tl(:) = 0.0_jprb
    End Where

    !-----------------------------------------------------------------
    ! TL.3 Calculate impact parameter values on given grid
    !-----------------------------------------------------------------

    Call rtlimb_calc_nr_tl(nlevels,prof%radcrv, z(:,iprof), z_tl, &
      &    refrac(:,iprof), refrac_tl, radius_tl, nr_tl)

    !-----------------------------------------------------------------
    ! TL.4 Extract impact parameters for requested pencil beams and perform
    !    ray tracing
    !-----------------------------------------------------------------

    Do i = 1, nftan
      a_tl(i) = nr_tl( nlevels + 1 - iftan(i) )
    End Do
    Call rtlimb_calc_pathcg_tl( nftan, nlevels, mpath_split,                 &
       &      a(:,iprof), a_tl, refrac(:,iprof), refrac_tl,                  &
       &      radius(:,iprof), radius_tl, nr(:,iprof), nr_tl,                &
       &      t(:,iprof), t_tl, h2o(:,iprof), h2o_tl,                        &
       &      o3(:,iprof), o3_tl, lndn(:,iprof), lndn_tl,                    &
       &      ds_tl, dtheta_tl, cgt_tl)

    !-----------------------------------------------------------------
    ! TL.5 Fill output variables
    !-----------------------------------------------------------------

    Do i = 1, nftan

      ray_tl  => rays_tl(i,iprof)
      geom    => geoms(i,iprof)
      geom_tl => geoms_tl(i,iprof)
      
      npth = 2*iftan(i) - 1
      ray_tl%nlevels = npth
      ray_tl%ozone_Data = .TRUE.
      Allocate( ray_tl%p(npth), stat= alloc_status(1) )
      Allocate( ray_tl%t(npth), stat= alloc_status(2) )
      Allocate( ray_tl%o3(npth), stat= alloc_status(3) )
      Allocate( ray_tl%q(npth), stat= alloc_status(4) )
      Allocate( ray_tl%z(npth), stat= alloc_status(5) )
      Allocate( ray_tl%cgt(npth), stat= alloc_status(6) )
      Allocate( ray_tl%cgw(npth), stat= alloc_status(7) )
      Allocate( geom_tl%pth(npth), stat= alloc_status(8) )

      If( Any(alloc_status(:) /= 0) ) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage,                                    &
                '( "allocation of raytracing tl results for prof ",i2)' ) iprof
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)
         Return
      End If

      ray_tl%t(1:iftan(i))   = prof_tl%t(1:iftan(i))
      ray_tl%o3(1:iftan(i))  = prof_tl%o3(1:iftan(i))
      ray_tl%q(1:iftan(i))   = prof_tl%q(1:iftan(i))
      ray_tl%z(1:iftan(i))   = prof_tl%z(1:iftan(i))

      Do l = 1, iftan(i)-1
        ray_tl%cgt(l+1)  = cgt_tl(i, nlevels-l, 4)
        ray_tl%cgw(l+1)  = cgt_tl(i, nlevels-l, 5)
        geom_tl%pth(l+1) = ds_tl (i, nlevels-l )
      End Do

      ray_tl%cgt(1)  = ray_tl%cgt(2)
      ray_tl%cgw(1)  = ray_tl%cgw(2)
      geom_tl%pth(1) = geom_tl%pth(2)

      j = iftan(i)
      Do l = iftan(i)-1, 1, -1
        j = j + 1
        ray_tl%t(j)    = prof_tl%t(l)
        ray_tl%o3(j)   = prof_tl%o3(l)
        ray_tl%q(j)    = prof_tl%q(l)
        ray_tl%z(j)    = prof_tl%z(l)

        ray_tl%cgt(j)  = ray_tl%cgt(l+1) 
        ray_tl%cgw(j)  = ray_tl%cgw(l+1) 
        geom_tl%pth(j) = geom_tl%pth(l+1)
      End Do

    End Do
 
  End Do      ! End profile loop for tl

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_traceray_1d_tl
