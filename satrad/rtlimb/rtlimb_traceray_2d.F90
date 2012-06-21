!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_traceray_2d(&
         errorstatus,  & ! out
         id_inst,      & ! in
         nprofiles,    & ! in
         nhoriz,       & ! in
         ntan,         & ! in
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
  !        08/12/2005  N.Bormann : Various updates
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
        mpath_split,           &
        deg2rad

  Use rtlimb_types, Only :     &
        profile_Type,          &
        geometry_Type,         &
        limb_geometry

  Use mod_rtlimb_cparam, Only :   &
        badval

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
  Integer(Kind=jpim),  Intent(in)         :: id_inst    ! Instrument ID
  Integer(Kind=jpim),  Intent(in)         :: nprofiles  ! Number of atmospheric situations
  Integer(Kind=jpim),  Intent(in)         :: nhoriz  ! Number of profiles per situation
  Integer(Kind=jpim),  Intent(in)         :: nlevels ! Number of levels per profile
  Integer(Kind=jpim),  Intent(in)         :: ntan   ! Maximum number of tngt hgts  
  Integer(Kind=jpim),  Intent(in)         :: nftan
  Type(limb_geometry), Intent(in), Target :: limb_views(nprofiles) ! Tangent point description etc.
  Integer(Kind=jpim),  Intent(in)         :: iftan(nftan) ! Indices for 
                                                           ! fixed pencil beams
  Logical,             Intent(in)         :: lcalc_z   ! Calculation of 
                                                ! geometric height required?
  Type(profile_Type),  Intent(inout), Target :: profiles(nhoriz, nprofiles)
  Type(profile_Type),  Intent(out),   Target :: rays(nftan, nprofiles)
  Type(geometry_Type), Intent(out),   Target :: geoms(nftan, nprofiles)
  Integer(Kind=jpim),  Intent (out)          :: errorstatus(nprofiles)! return code 

  ! Local Variables

  Type(profile_Type), Pointer   :: prof
  Type(profile_Type), Pointer   :: ray
  Type(geometry_Type), Pointer  :: geom
  Type(limb_geometry), Pointer  :: lv

  Real(Kind=jprb) :: a(nftan)
  Real(Kind=jprb) :: z(nlevels, nhoriz)      ! Height [m], increasing
  Real(Kind=jprb) :: p(nlevels, nhoriz)      ! Pressure [hPa]
  Real(Kind=jprb) :: t(nlevels, nhoriz)      ! Temperature [K], order as z
  Real(Kind=jprb) :: h2o(nlevels, nhoriz)    ! H2O vol.mix.rat. [ppmv], as z
  Real(Kind=jprb) :: o3(nlevels, nhoriz)     ! O3 vol.mix.rat. [ppmv], as z
  Real(Kind=jprb) :: lndn(nlevels, nhoriz)   ! Log(number density)
  Real(Kind=jprb) :: refrac(nlevels, nhoriz) ! Refractivity
  Real(Kind=jprb) :: radius(nlevels, nhoriz) ! Radius from Earth's centre
  Real(Kind=jprb) :: nr(nlevels, nhoriz)     ! Impact parameter
  Real(Kind=jprb) :: ds(nftan, nlevels-1, 2)   ! Layer path lengths [m]
  Real(Kind=jprb) :: vlev(nftan, nlevels, 4, 2) ! Values on pressure levels
  Real(Kind=jprb) :: cgt(nftan, nlevels-1, 5, 2) ! CG temperatures [K]
  Real(Kind=jprb) :: sigma2      ! Middle wavenumber squared
  Real(Kind=jprb) :: zgsurf      ! Surface geopotential
  Real(Kind=jprb) :: dzdth, dzdthf, z0f
  Real(Kind=jprb) :: thfdum(ntan,nftan)
  Real(Kind=jprb) :: theta_ftan(nprofiles, nftan) ! Thetas of fixed pressure tangent pts, rel. to icntr

  Integer(Kind=jpim)   :: ihoriz
  Integer(Kind=jpim)   :: iprof
  Integer(Kind=jpim)   :: icntr
  Integer(Kind=jpim)   :: npth
  Integer(Kind=jpim)   :: iobs
  Integer(Kind=jpim)   :: itan
  Integer(Kind=jpim)   :: itans_ok(ntan)
  Integer(Kind=jpim)   :: ntans_ok
  Integer(Kind=jpim)   :: i, j, k, l
  Integer(Kind=jpim)   :: i_r
  Integer(Kind=jpim)   :: ilowest
  Integer(Kind=jpim)   :: idx
  Integer(Kind=jpim)   :: jftan
  Integer(Kind=jpim)   :: idx_th_low, idx_th_hig

  Integer(Kind=jpim)   :: alloc_status(13)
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

      ntans_ok = Count( lv%p_tan(1:lv%ntan) /= badval )
      If ( ntans_ok == 0 ) Then
        theta_ftan(iprof, :) = 0._jprb
        Cycle
      End If
      idx = 1
      Do itan = 1, lv%ntan
        If ( lv%p_tan(itan) /= badval ) Then
          itans_ok(idx) = itan
          idx = idx + 1
        End If
      End Do

      Call rtlimb_intex(                            &
             ntans_ok,                              &
             nftan,                                 &
             Log(lv%p_tan(itans_ok(1:ntans_ok))),   &
             Log(profiles(lv%icntr,iprof)%p(iftan)),&
             lv%theta_tan(itans_ok(1:ntans_ok)),    & 
             theta_ftan(iprof, :))

    Else

      Do itan = 1, lv%ntan-1 
        ! Determine encompassing profile indices
        idx_th_low = Min(Max(1, &
         &          Floor(  lv%theta_tan(itan)  /lv%dtheta) + lv%icntr),nhoriz)
        idx_th_hig = Min(Max(1, &
         &          Ceiling(lv%theta_tan(itan+1)/lv%dtheta) + lv%icntr),nhoriz)
        If ( idx_th_low == idx_th_hig) Then
          If(idx_th_low > 1)Then
            idx_th_low = idx_th_low - 1
          Else
            idx_th_hig = idx_th_hig + 1
          End If
        End If

        ! d(z)/d(theta) for actual tangent points
        If( lv%theta_tan(itan+1) /= lv%theta_tan(itan))Then
          dzdth =   (lv%z_tan(itan+1)     - lv%z_tan(itan))      &
                 /  (lv%theta_tan(itan+1) - lv%theta_tan(itan))
        End If
     
        Do idx = 1, nftan
          jftan = iftan(idx)
          ! d(z)/d(theta) for fixed-level heights
          dzdthf = (  profiles(idx_th_hig,iprof)%z(jftan) &
                    - profiles(idx_th_low,iprof)%z(jftan))&
                  / ((idx_th_hig - idx_th_low) * lv%dtheta)
          ! Intercept for fixed, relative to lv%theta_tan(itan)
          z0f =  profiles(idx_th_low,iprof)%z(jftan) &
             - (  (idx_th_low-lv%icntr)*lv%dtheta - lv%theta_tan(itan) ) &
               * dzdthf

          ! Estimate for intercept
          If( lv%theta_tan(itan+1) /= lv%theta_tan(itan))Then
            thfdum(itan, idx ) = ( lv%z_tan(itan) - z0f ) /( dzdthf - dzdth )
          Else
            thfdum(itan, idx ) = 0.0_jprb
          End If
          ! Take value if it is an interpolation within actual tangent heights
          If(    Abs(thfdum(itan,idx)) &
              <= Abs(lv%theta_tan(itan+1) - lv%theta_tan(itan)) &
             .And. Sign(1._jprb,thfdum(itan,idx)) &
                == Sign(1._jprb,lv%theta_tan(itan+1) - lv%theta_tan(itan)) ) &
          Then
            theta_ftan(iprof, idx ) = thfdum(itan,idx) + lv%theta_tan(itan)
          Else
            ! Otherwise, allow extrapolation below and above
            If( itan == 1 ) Then
              theta_ftan(iprof, idx ) = thfdum(itan,idx) + lv%theta_tan(itan)
            Else If ( itan == lv%ntan-1 ) Then
              If ( Abs(thfdum(1,idx)) > Abs(thfdum(itan,idx)) ) Then
                theta_ftan(iprof, idx ) = thfdum(itan,idx) + lv%theta_tan(itan)
              End If
            End If
          End If
        End Do

      End Do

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
        Select Case (id_inst)
          Case (inst_id_mipas)
            sigma2 = (1342.5_jprb*0.0001_jprb)**2
            refrac( i, ihoriz ) =        & 
              &  1.0E-8_jprb * p(i, ihoriz) / atmb                &
              &  * tref / t(i, ihoriz)                            &
              &  *  (    8342.54_jprb                             &
              &       + 2406147.0_jprb / ( 130.0_jprb - sigma2 )  &
              &       +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
!  K&L Water Vapour correction only appropriate for 405-644nm, so comment out
!              &  - 1.0E-8 * WPP * ( 3.7345 - 0.0401 * sigma2 )
!              WPP - water vapour partial presure [mb]
          Case (inst_id_mls)
            refrac( i, ihoriz ) = (7.76e-5_jprb * p(i, ihoriz) / t(i, ihoriz))&
              &    * ( 1._jprb + 4810._jprb * h2o(i, ihoriz)/1.6079272e+6_jprb&
              &      / t(i, ihoriz) )
          Case Default
            errorstatus(:) = errorstatus_fatal
            Write( errMessage, '( "no refractivity implemented for ", A)' ) & 
                &      inst_name(id_inst)
            Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
            Return
        End Select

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

    !----------------------
    ! 4) Perform raytracing
    !----------------------

    Call rtlimb_calc_pathCG_2d( nftan, nlevels, nhoriz, mpath_split,      &
          &  limb_views(iprof)%dtheta*deg2rad, icntr,                     &
          &  theta_ftan(iprof,:)*deg2rad, nlevels+1-iftan(:),             &
          &  refrac, radius, nr, t, h2o, o3, lndn,                        &
          &  ds, vlev, cgt)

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
