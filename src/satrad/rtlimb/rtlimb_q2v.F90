!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_q2v (&
     & h2o_unit, & ! in
     & h2o,      & ! in
     & gaz_id,   & ! in
     & q_gaz,    & ! in
     & v_gaz     ) ! inout
  !
  ! Description:
  !   Conversion of specific concentration to volume mixing ratio gases.
  !   Gases are defined by the "gas_id_xxx" codes in the rtlimb_const module
  !   Method use an equivalent molecular weight of wet air
  !
  ! Copyright:
  !
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  ! History:
  ! Version    Date      Comment
  !  1.0    04/10/2004   Original, based on rttov_q2v (N.Bormann)
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  ! Imported Parameters:
  Use rtlimb_const, Only :  &
       mair                ,&
       mh2o                ,&
       mo3                 ,&
       mco2                ,&
       mn2o                ,&
       mco                 ,&
       mch4                ,&
       gas_id_mixed        ,&
       gas_id_watervapour  ,&
       gas_id_ozone        ,&
       gas_id_wvcont       ,&
       gas_id_co2          ,&
       gas_id_n2o          ,&
       gas_id_co           ,&
       gas_id_ch4          ,&
       gas_unit_specconc   ,&
       gas_unit_ppmv

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  ! Subroutine arguments
  !   Scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in)   :: h2o_unit ! Water vapour input unit
                                    ! 1 = specific concent. (kg/kg)
                                    ! 2 = volume mixing ratio (ppmv)
                                    ! (see gaz id codes in module rtlimb_const)
  Real(Kind=jprb),    Intent (in)   :: h2o      ! Water Vapour content in unit h2o_unit

  Integer(Kind=jpim), Intent (in)   :: gaz_id   ! Gaz identification number 
                                    ! (see gaz id codes in module rtlimb_const)
  Real(Kind=jprb),    Intent (in)   :: q_gaz  ! specific concentration for gaz (kg/kg)
  Real(Kind=jprb),    Intent (inout):: v_gaz  ! volume mixing ratio for gaz (ppmv)


  ! Local parameter
  Real(Kind=jprb), Parameter :: eps = mh2o / mair

  ! Local variables
  Real(Kind=jprb) :: Mwet  ! equivalent molecular weight of wet air (g)
  Real(Kind=jprb) :: v_h2o ! volume mixing ratio for Water Vapour (v/v)

  Real(Kind=jprb) :: zhook_handle

  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_Q2V',0,zhook_handle)

  ! Calculate volume mixing ratio (no unit: v/v) for Water Vapour
  If( h2o_unit == gas_unit_specconc ) then
     v_h2o = h2o / (eps * (1-h2o) + h2o)
  Else If( h2o_unit == gas_unit_ppmv ) then
     v_h2o = h2o * 1.e-06_jprb 
  Else
     v_h2o = 0._jprb
  End If

  ! Humid air molar mass
  Mwet = (1 - v_h2o)*Mair + v_h2o*Mh2o

  ! Calculate volume mixing ratio for gaz (ppmv)
  Select Case( gaz_id )
  Case( gas_id_mixed )
     ! keep same value for Mixed gases
     v_gaz = q_gaz

  Case( gas_id_watervapour )
     v_gaz = q_gaz * Mwet / Mh2o * 1.e+06_jprb
     !v_gaz = q_gaz * 1.60771704e6

  Case( gas_id_ozone )
     v_gaz = q_gaz * Mwet / Mo3  * 1.e+06_jprb
     !v_gaz = q_gaz * 6.03504e5

  Case( gas_id_wvcont )
     v_gaz = q_gaz * Mwet / Mh2o * 1.e+06_jprb

  Case( gas_id_co2 )
     v_gaz = q_gaz * Mwet / Mco2 * 1.e+06_jprb

  Case( gas_id_n2o )
     v_gaz = q_gaz * Mwet / Mn2o * 1.e+06_jprb

  Case( gas_id_co )
     v_gaz = q_gaz * Mwet / Mco  * 1.e+06_jprb

  Case( gas_id_ch4 )
     v_gaz = q_gaz * Mwet / Mch4 * 1.e+06_jprb

  Case Default
     v_gaz = 0._jprb        

  End Select

  If (lhook) Call dr_hook('RTLIMB_Q2V',1,zhook_handle)

  Return

End Subroutine rtlimb_q2v
