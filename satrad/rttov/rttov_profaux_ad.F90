Subroutine rttov_profaux_ad( &
     & prof,      &! in
     & prof_ad,   &! inout
     & coef,      &! in
     & aux,       &! in
     & aux_ad)     ! inout 

  Use rttov_const, Only : &
       & sensor_id_mw,     &! sensor id number for MW
       & mwcldtop ,        &! Upper level for lwp calcs
       & dcoeff             ! debye coefficients 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, Only : &
       & rttov_coef     ,&
       & profile_Type   ,&
       & profile_aux 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Type(profile_Type),  Intent(in)   :: prof
  Type(profile_Type),  Intent(inout):: prof_ad
  Type(rttov_coef)  ,  Intent(in)   :: coef
  Type(profile_aux) ,  Intent(in)   :: aux
  Type(profile_aux) ,  Intent(inOUT):: aux_ad



  ! local
  Integer(Kind=jpim) :: lev
  Real(Kind=jprb)    :: v            ! temperature ratio
  Real(Kind=jprb)    :: v_ad         ! temperature ratio
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  !-------------------------------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_AD',0,ZHOOK_HANDLE)
  If ( prof % clw_Data ) Then
     Do lev = prof % nlevels, mwcldtop, -1
        v    = 300.0_JPRB  / prof % t(lev) - 1.0_JPRB

        aux_ad % debye_prof(3,lev) = aux_ad % debye_prof(3,lev) +&
              & aux_ad % debye_prof(4,lev) * dcoeff(7) 

        v_ad = aux_ad % debye_prof(3,lev) * dcoeff(5)

        aux_ad % debye_prof(1,lev) = aux_ad % debye_prof(1,lev)  +&
              & aux_ad % debye_prof(2,lev) * dcoeff(4)  

        v_ad = v_ad + aux_ad % debye_prof(1,lev) *&
              & (- dcoeff(2) + 2 * dcoeff(3) * v) 

        prof_ad % t(lev) = prof_ad % t(lev) + v_ad *&
              & (-300.0_JPRB  / prof % t(lev)**2) 

     Enddo
     !aux_ad % debye_prof(:,:) = 0.
  Endif

  If( coef % id_sensor /= sensor_id_mw ) Then
     !nearest level above cloud top
     prof_ad%cfraction = prof_ad%cfraction + aux_ad % cfraction

     prof_ad % ctp = prof_ad % ctp - aux_ad % pfraction_ctp /&
           & coef % dp(aux % nearestlev_ctp) 
  !Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
  Endif

  !nearest level above surface
  prof_ad % s2m % p = prof_ad % s2m % p - aux_ad % pfraction_surf /&
        & coef % dp(aux % nearestlev_surf) 

  IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_AD',1,ZHOOK_HANDLE)

End Subroutine rttov_profaux_ad
