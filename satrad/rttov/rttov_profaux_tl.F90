Subroutine rttov_profaux_tl( &
     & prof,      &! in
     & prof_tl,   &! in
     & coef,      &! in
     & aux,       &! in
     & aux_tl)     ! out 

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
  Type(profile_Type),  Intent(in)  :: prof
  Type(profile_Type),  Intent(in)  :: prof_tl
  Type(rttov_coef)  ,  Intent(in)  :: coef
  Type(profile_aux) ,  Intent(in)  :: aux
  Type(profile_aux) ,  Intent(inout) :: aux_tl



  ! local
  Integer(Kind=jpim) :: lev
  Real(Kind=jprb)    :: v            ! temperature ratio
  Real(Kind=jprb)    :: v_tl         ! temperature ratio
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  !-------------------------------------------------------------------------------

  !-----------------------------------------
  !2. determine cloud top and surface levels
  !-----------------------------------------

  !nearest level above surface
  IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_TL',0,ZHOOK_HANDLE)
  aux_tl % pfraction_surf  =&
        & - prof_tl % s2m % p / coef % dp(aux % nearestlev_surf) 


  If( coef % id_sensor /= sensor_id_mw ) Then
     !nearest level above cloud top
     aux_tl % pfraction_ctp  =&
           & - prof_tl % ctp / coef % dp(aux % nearestlev_ctp) 
     aux_tl % cfraction = prof_tl%cfraction
  Else
     ! for micro waves do not consider clouds in the RTTOV basis routines
     aux_tl % pfraction_ctp  = 0._JPRB
     aux_tl % cfraction      = 0._JPRB
  Endif


  ! Description:
  !   To calculate individual debye terms for temperature
  !   at each level. There are five debye terms. These
  !   will be used in fastem and opdep to calculate 
  !   permittivity which is required for surface emissivity
  !   and cloud modelling
  !
  ! Method:
  !   The model is a hybrid of LIEBE MPM 1993 and the PIOM laboratory
  !   measurements reported by ELLISON et al. 1999.

  If ( prof % clw_Data ) Then
     Do lev = mwcldtop, prof % nlevels
        v    = 300.0_JPRB  / prof % t(lev) - 1.0_JPRB
        v_tl = -300.0_JPRB * prof_tl % t(lev) / prof % t(lev)**2
        aux_tl % debye_prof(1,lev) = - dcoeff(2) * v_tl +&
              & 2 * dcoeff(3) * v_tl * v 
        aux_tl % debye_prof(2,lev) = dcoeff(4) * aux_tl % debye_prof(1,lev)
        aux_tl % debye_prof(3,lev) = dcoeff(5) * v_tl
        aux_tl % debye_prof(4,lev) = dcoeff(7) * aux_tl % debye_prof(3,lev)
        aux_tl % debye_prof(5,lev) = 0._JPRB
     Enddo

  Endif
  IF (LHOOK) CALL DR_HOOK('RTTOV_PROFAUX_TL',1,ZHOOK_HANDLE)



End Subroutine rttov_profaux_tl
