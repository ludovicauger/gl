!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_traceray_1d(&
         errorstatus,  & ! out
         id_inst,      & ! in
         nprofiles,    & ! in
         nlevels,      & ! in 
         nftan,        & ! in
         iftan,        & ! in
         lcalc_z,      & ! in
         profiles,     & ! in
         rays,         & ! out
         geoms)          ! out

  ! Description
  ! Routine performing 1d raytracing for several profiles for several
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

  Use rtlimb_types, Only :     &
        profile_Type,          &
        geometry_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_errorreport.h"
#include "rtlimb_calc_z.h"
#include "rtlimb_calc_zg.h"
#include "rtlimb_calc_nr.h"
#include "rtlimb_calc_path.h"
#include "rtlimb_calc_pathcg.h"
#include "rtlimb_g_lat.h"
#include "rtlimb_e_rad.h"

  ! Subroutine arguments
  Integer(Kind=jpim),  Intent(in)   :: id_inst   ! Instrument ID
  Integer(Kind=jpim),  Intent(in)   :: nprofiles
  Integer(Kind=jpim),  Intent(in)   :: nlevels ! number of levels per profile
  Integer(Kind=jpim),  Intent(in)   :: nftan
  Integer(Kind=jpim),  Intent(in)   :: iftan(nftan) ! Indices for 
                                                    ! fixed pencil beams
  Logical,             Intent(in)   :: lcalc_z  ! Calculation of 
                                                ! geometric height required?
  Type(profile_Type),  Intent(inout), Target :: profiles(nprofiles)
  Type(profile_Type),  Intent(out),   Target :: rays(nftan,nprofiles)
  Type(geometry_Type), Intent(out),   Target :: geoms(nftan,nprofiles)
  Integer(Kind=jpim),  Intent (out) :: errorstatus(nprofiles)! return code 

  ! Local Variables

  Type(profile_Type), Pointer   :: prof
  Type(profile_Type), Pointer   :: ray
  Type(geometry_Type), Pointer  :: geom

  Real(Kind=jprb)    :: a( nftan )
  Real(Kind=jprb)    :: z(nlevels)        ! Height [m], increasing
  Real(Kind=jprb)    :: t(nlevels)        ! Temperature [K], order as z
  Real(Kind=jprb)    :: h2o(nlevels)      ! H2O vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)    :: o3(nlevels)       ! O3 vol.mix.rat. [ppmv], as z
  Real(Kind=jprb)    :: lndn(nlevels)     ! Log(number density)
  Real(Kind=jprb)    :: refrac(nlevels)   ! Refractivity
  Real(Kind=jprb)    :: radius(nlevels)   ! Radius from Earth's centre
  Real(Kind=jprb)    :: nr(nlevels)       ! Impact parameter
  Real(Kind=jprb)    :: ds(nftan,nlevels-1)     ! Layer path lengths [m]
  Real(Kind=jprb)    :: dtheta(nftan,nlevels-1) ! Angle theta
  Real(Kind=jprb)    :: cgt(nftan,nlevels-1,5)  ! CG temperatures [K]
  Real(Kind=jprb)    :: sigma2      ! Middle wavenumber squared
  Real(Kind=jprb)    :: zgsurf      ! Surface geopotential

  Integer(Kind=jpim) :: npth    ! number of levels for one ray
  Integer(Kind=jpim) :: i, j, l
  Integer(Kind=jpim) :: i_r
  Integer(Kind=jpim) :: iprof
  Integer(Kind=jpim) :: ilowest

  Integer(Kind=jpim) :: alloc_status(12)
  Character (len=80) :: errMessage
  Character (len=18) :: NameOfRoutine = 'rtlimb_traceray_1d'

  Real(Kind=jprb)    :: zhook_handle

!=====================================================

  !-------------
  !0. initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D',0,zhook_handle)

  errorstatus     = errorstatus_success
  alloc_status(:) = 0
  ilowest         = Maxval(iftan)

  !------------------------------------
  ! Loop through profiles
  !------------------------------------

  Do iprof = 1, nprofiles

    prof => profiles(iprof)

    !------------------------------------
    ! 1. Calculate geometric height if requested
    !------------------------------------

    If ( lcalc_z ) Then

      Allocate(prof%zg( prof%nlevels ), stat=alloc_status(1))

      If( alloc_status(1) /= 0 ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D',1,zhook_handle)
        Return
      End If

      zgsurf =  prof%z( ilowest ) * rtlimb_g_lat( prof%lat ) / gravity     &
       &    / ( prof%z( ilowest ) / rtlimb_e_rad( prof%lat ) + 1.0_jprb)
      Call rtlimb_calc_zg(prof,                          &
                   prof%p( ilowest ),                    &
                   zgsurf)

      Call rtlimb_calc_z(prof)

      Deallocate(prof%zg, stat=alloc_status(1))

      If( alloc_status(1) /= 0 ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "deallocation of zg for profile ",i2)' ) iprof 
        Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
        Return
      End If

    End If

    !-----------------------------------------------------------------
    ! 2. Fill profile quantities, map to orientation used in raytracing 
    !    routines (Note: raytracing routines have arrays in increasing height)
    !-----------------------------------------------------------------

    Do i = 1, nlevels
      i_r = nlevels + 1 - i
      z( i )   = prof%z( i_r )
      t( i )   = prof%t( i_r )
      h2o( i ) = prof%q( i_r )
      o3( i )  = prof%o3( i_r )

      ! Log(number density)
      lndn( i ) =   prof%p( i_r ) * avog * 1.0E-4_jprb / runi       &
        &         / prof%t( i_r )

      ! refractivity
      Select Case (id_inst)
        Case (inst_id_mipas)
          sigma2 = (1342.5_jprb*0.0001_jprb)**2
          refrac( i ) =        &
            &  1.0E-8_jprb * prof%p( i_r ) / atmb               &
            &  * tref / prof%t( i_r )                           &
            &  *  (    8342.54_jprb                             &
            &       + 2406147.0_jprb / ( 130.0_jprb - sigma2 )  &
            &       +   15998.0_jprb / (  38.9_jprb - sigma2 )    )
!  K&L Water Vapour correction only appropriate for 405-644nm, so comment out
!            &  - 1.0E-8 * WPP * ( 3.7345 - 0.0401 * sigma2 )
!            WPP - water vapour partial presure [mb]
        Case (inst_id_mls)
          refrac( i ) = (7.76e-5_jprb * prof%p( i_r ) / prof%t( i_r ))       &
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

    Where(lndn(:) > argmin)
      lndn(:) = Log( lndn(:) )
    Elsewhere
      lndn(:) = logmin
    End Where

    !-----------------------------------------------------------------
    ! 3. Calculate impact parameter values on given grid
    !-----------------------------------------------------------------

    Call rtlimb_calc_nr(nlevels,prof%radcrv, z, refrac, radius, nr)
  
    !-----------------------------------------------------------------
    ! 4. Extract impact parameters for requested pencil beams and perform
    !    ray tracing
    !-----------------------------------------------------------------

    Do i = 1, nftan
      a(i) = nr( nlevels + 1 - iftan(i) )
    End Do
    Call rtlimb_calc_pathCG( nftan, nlevels, mpath_split,         &
       &      a, refrac, radius, nr, t, h2o, o3, lndn,            &
       &      ds, dtheta, cgt)
 
    !-----------------------------------------------------------------
    ! 5. Fill output variables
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
         errorstatus(:) = errorstatus_fatal
         Write( errMessage,                                              &
                '( "allocation of raytracing results for prof ", i2)' ) iprof
         Call Rtlimb_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D',1,zhook_handle)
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

  End Do      ! End profile loop   

  If (lhook) Call dr_hook('RTLIMB_TRACERAY_1D',1,zhook_handle)

  Return

End Subroutine rtlimb_traceray_1d
