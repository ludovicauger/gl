!
Subroutine rttov_dealloc_coef (errorstatus, coef, coef_scatt_ir,optp)
  ! Description:
  ! de-allocation of a coefficient structure
  ! The allocation is done by the readcoef subroutine called by the user
  ! this subroutine should be called once per coef structure when
  ! all rttov calls are completed.
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       01/12/2002  New F90 code with structures (P Brunel A Smith)
  !  1.1       03/05/2004  Add specific RTTOV8 CO2 variable (P. Brunel)
  !  1.2       02/06/2004  Update for RTTOV8 coefS (P. Brunel)
  !  1.3       01/06/2005  Marco Matricardi (ECMWF):
  !               --       N2O,CO and CH4 variables added
  !  1.4       26/04/2007  Cloud/aerosol variables added (R Saunders)
  !  1.5       11/10/2007  Nullify unused coef pointers P.Marguinaud
  !  1.6       23/94/2008  Add some initialisation of scalars (P. Brunel)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :     &
         & sensor_id_mw        ,&
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     ,& 
        & rttov_optpar_ir ,&
        & rttov_coef_scatt_ir 

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus    ! return code
  Type( rttov_coef ), Intent (inout) :: coef           ! coefficients
  Type(rttov_optpar_ir),  Intent (inout)      :: optp
  Type(rttov_coef_scatt_ir),   Intent (inout) :: coef_scatt_ir


!INTF

#include "rttov_errorreport.h"

  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 200
  Integer(Kind=jpim)            :: io_status(n_ios)
  Integer(Kind=jpim)            :: ios
  Integer(Kind=jpim)            :: n
  Character (len=80) :: errMessage
  Character (len=18) :: NameOfRoutine = 'rttov_dealloc_coef'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_DEALLOC_COEF',0_jpim,ZHOOK_HANDLE)
  io_status(:) = 0
  errorstatus = errorstatus_success
  If(Associated(coef % fmv_gas_id)) &
      & Deallocate ( coef % fmv_gas_id , stat=io_status( 1) ) 
  If(Associated(coef % fmv_gas_pos)) &
      & Deallocate ( coef % fmv_gas_pos, stat=io_status( 2) ) 
  If(Associated(coef % fmv_var)) &
      & Deallocate ( coef % fmv_var    , stat=io_status( 3) ) 
  If(Associated(coef % fmv_coe)) &
      & Deallocate ( coef % fmv_coe    , stat=io_status( 4) ) 
  If(Associated(coef % fmv_lvl)) &
      & Deallocate ( coef % fmv_lvl    , stat=io_status( 6) ) 
  If(Associated(coef % ff_ori_chn)) &
      & Deallocate ( coef % ff_ori_chn , stat=io_status( 7) ) 
  If(Associated(coef % ff_val_chn)) &
      & Deallocate ( coef % ff_val_chn , stat=io_status( 8) ) 
  If(Associated(coef % ff_cwn)) &
      & Deallocate ( coef % ff_cwn     , stat=io_status( 9) ) 
  If(Associated(coef % ff_bco)) &
      & Deallocate ( coef % ff_bco     , stat=io_status( 10) ) 
  If(Associated(coef % ff_bcs)) &
      & Deallocate ( coef % ff_bcs     , stat=io_status( 11) ) 
  If(Associated(coef % ff_gam)) &
      & Deallocate ( coef % ff_gam     , stat=io_status(12) ) 
  If(Associated(coef % gaz_units)) &
      & Deallocate ( coef % gaz_units  , stat=io_status(13) ) 

  If( coef % fastem_ver >= 1 ) Then
     If(Associated(coef % fastem_coef)) &
      & Deallocate ( coef % fastem_coef   , stat=io_status(14) ) 
     If(Associated(coef % fastem_polar)) &
      & Deallocate ( coef % fastem_polar  , stat=io_status(15) ) 
  End If
  If( coef % ssirem_ver >= 1 ) Then
     If(Associated(coef % ssirem_chn)) &
      & Deallocate ( coef % ssirem_chn , stat=io_status(16) ) 
     If(Associated(coef % ssirem_a0)) &
      & Deallocate ( coef % ssirem_a0  , stat=io_status(17) ) 
     If(Associated(coef % ssirem_a1)) &
      & Deallocate ( coef % ssirem_a1  , stat=io_status(18) ) 
     If(Associated(coef % ssirem_a2)) &
      & Deallocate ( coef % ssirem_a2  , stat=io_status(19) ) 
     If(Associated(coef % ssirem_xzn1)) &
      & Deallocate ( coef % ssirem_xzn1, stat=io_status(20) ) 
     If(Associated(coef % ssirem_xzn2)) &
      & Deallocate ( coef % ssirem_xzn2, stat=io_status(21) ) 
  End If

 If(Associated(coef % ref_prfl_p)) &
      & Deallocate ( coef % ref_prfl_p , stat=io_status(22) ) 
  If(Associated(coef % ref_prfl_t)) &
      & Deallocate ( coef % ref_prfl_t , stat=io_status(23) ) 
  If(Associated(coef % ref_prfl_mr)) &
      & Deallocate ( coef % ref_prfl_mr, stat=io_status(24) ) 

  If(Associated(coef % lim_prfl_p)) &
      & Deallocate ( coef % lim_prfl_p   , stat=io_status(25) ) 
  If(Associated(coef % lim_prfl_tmax)) &
      & Deallocate ( coef % lim_prfl_tmax, stat=io_status(26) ) 
  If(Associated(coef % lim_prfl_tmin)) &
      & Deallocate ( coef % lim_prfl_tmin, stat=io_status(27) ) 
  If(Associated(coef % lim_prfl_gmin)) &
      & Deallocate ( coef % lim_prfl_gmin, stat=io_status(28) ) 
  If(Associated(coef % lim_prfl_gmax)) &
      & Deallocate ( coef % lim_prfl_gmax, stat=io_status(29) ) 

  If ( coef % nmixed > 0 ) Then
     If(Associated(coef % mixedgas)) &
      & Deallocate ( coef % mixedgas , stat= io_status(30) ) 
     If(Associated(coef % mixedgasint)) &
      & Deallocate ( coef % mixedgasint , stat= io_status(31) ) 
  End If


  If ( coef % nwater > 0 ) Then
     If(Associated(coef % watervapour)) &
      & Deallocate ( coef % watervapour, stat= io_status(32) ) 
     If(Associated(coef % watervapourint)) &
      & Deallocate ( coef % watervapourint, stat= io_status(33) )  
  End If

  If ( coef % nozone > 0 ) Then
     If(Associated(coef % ozone)) &
      & Deallocate ( coef % ozone , stat= io_status(34) ) 
     If(Associated(coef % ozoneint)) &
      & Deallocate ( coef % ozoneint , stat= io_status(35) ) 
  End If

  If ( coef % nwvcont > 0 ) Then
     If(Associated(coef % wvcont)) &
      & Deallocate ( coef % wvcont , stat= io_status(36) ) 
     If(Associated(coef % wvcontint)) &
      & Deallocate ( coef % wvcontint , stat= io_status(37) ) 
  End If

  If ( coef % nco2 > 0 ) Then
     If(Associated(coef % co2)) &
      & Deallocate ( coef % co2 , stat= io_status(38) ) 
     If(Associated(coef % co2int)) &
      & Deallocate ( coef % co2int , stat= io_status(39))  
  End If

  If ( coef % nn2o > 0 ) Then
     If(Associated(coef % n2o)) &
      & Deallocate ( coef % n2o , stat= io_status(40) ) 
     If(Associated(coef % n2oint)) &
      & Deallocate ( coef % n2oint , stat= io_status(41) ) 
  End If

  If ( coef % nco > 0 ) Then
     If(Associated(coef % co)) &
      & Deallocate ( coef % co , stat= io_status(42) ) 
     If(Associated(coef % coint)) &
      & Deallocate ( coef % coint , stat= io_status(43) ) 
  End If

  If ( coef % nch4 > 0 ) Then
     If(Associated(coef % ch4)) &
      & Deallocate ( coef % ch4 , stat= io_status(44) ) 
     If(Associated(coef % ch4int)) &
      & Deallocate ( coef % ch4int , stat= io_status(45) ) 
  End If

  ! planck variables
  If(Associated(coef % planck1)) &
      & Deallocate ( coef % planck1 , stat= io_status(46) ) 
  If(Associated(coef % planck2)) &
      & Deallocate ( coef % planck2 , stat= io_status(47) ) 
  ! frequency in GHz for MicroWaves
  If( coef % id_sensor == sensor_id_mw ) Then
     If(Associated(coef % frequency_ghz)) &
      & Deallocate ( coef % frequency_ghz , stat= io_status(48) ) 
  Endif

  If(Associated(coef % dp)) &
      & Deallocate ( coef % dp      , stat= io_status(49) ) 
  If(Associated(coef % dpp)) &
      & Deallocate ( coef % dpp     , stat= io_status(50) ) 
  If(Associated(coef % tstar)) &
      & Deallocate ( coef % tstar   , stat= io_status(51) ) 
  If(Associated(coef % to3star)) &
      & Deallocate ( coef % to3star , stat= io_status(52) ) 
  If(Associated(coef % wstar)) &
      & Deallocate ( coef % wstar   , stat= io_status(53) ) 
  If(Associated(coef % ostar)) &
      & Deallocate ( coef % ostar   , stat= io_status(54) ) 
  ! Specific variables for RTTOV8
  If( coef % fmv_model_ver == 8 ) Then
     If(Associated(coef % co2star)) &
      & Deallocate ( coef % co2star   , stat= io_status(55) ) 
  else if( coef % fmv_model_ver == 9 ) Then
     If(Associated(coef % co2star)) &
      & Deallocate ( coef % co2star   , stat= io_status(56) ) 
     If(Associated(coef % n2ostar)) &
      & Deallocate ( coef % n2ostar   , stat= io_status(57) ) 
     If(Associated(coef % costar)) &
      & Deallocate ( coef % costar   , stat= io_status(58) ) 
     If(Associated(coef % ch4star)) &
      & Deallocate ( coef % ch4star   , stat= io_status(59) ) 
     If(Associated(coef % tt_chn )) &
      & Deallocate ( coef % tt_chn   , stat= io_status(60) ) 
     If(Associated(coef % tt_val_chn)) &
      & Deallocate ( coef % tt_val_chn, stat= io_status(61) ) 
     If(Associated(coef % tt_cwn )) &
      & Deallocate ( coef % tt_cwn    , stat= io_status(62) ) 
     If(Associated(coef % tt_a0  )) &
      & Deallocate ( coef % tt_a0     , stat= io_status(63) ) 
     If(Associated(coef % tt_a1  )) &
      & Deallocate ( coef % tt_a1     , stat= io_status(64) ) 
     If(Associated(coef % ss_chn  )) &
      & Deallocate ( coef % ss_chn     , stat= io_status(65) ) 
     If(Associated(coef % ss_val_chn  )) &
      & Deallocate ( coef % ss_val_chn     , stat= io_status(66) ) 
     If(Associated(coef % ss_cwn  )) &
      & Deallocate ( coef % ss_cwn     , stat= io_status(67) ) 
     If(Associated(coef % ss_solar_spectrum  )) &
      & Deallocate ( coef % ss_solar_spectrum     , stat= io_status(68) ) 
     If(Associated(coef % woc_chn  )) &
      & Deallocate ( coef % woc_chn     , stat= io_status(69) ) 
     If(Associated(coef % woc_cwn  )) &
      & Deallocate ( coef % woc_cwn     , stat= io_status(70) ) 
     If(Associated(coef % woc_waopc_ow  )) &
      & Deallocate ( coef % woc_waopc_ow     , stat= io_status(71) ) 
     If(Associated(coef % woc_waopc_fw  )) &
      & Deallocate ( coef % woc_waopc_fw     , stat= io_status(72) ) 
     If(Associated(coef % ws_k_omega  )) &
      & Deallocate ( coef % ws_k_omega     , stat= io_status(73) ) 
     If(Associated(coef % ws_npoint  )) &
      & Deallocate ( coef % ws_npoint     , stat= io_status(74) ) 

     If(Associated(coef_scatt_ir % fmv_aer_rh )) &
      & Deallocate ( coef_scatt_ir % fmv_aer_rh ,stat= io_status(75) ) 
     If(Associated(coef_scatt_ir % fmv_wcl_rh )) &
      & Deallocate ( coef_scatt_ir % fmv_wcl_rh ,stat= io_status(76) ) 
     If(Associated(coef_scatt_ir % fmv_aer_rh_val )) &
      & Deallocate ( coef_scatt_ir % fmv_aer_rh_val ,stat= io_status(77) ) 
     If(Associated(coef_scatt_ir % fmv_wcl_rh_val )) &
      & Deallocate ( coef_scatt_ir % fmv_wcl_rh_val ,stat= io_status(78) ) 
     If(Associated(coef_scatt_ir % fmv_wcl_ph_val_cos )) &
      & Deallocate ( coef_scatt_ir % fmv_wcl_ph_val_cos ,stat= io_status(79) ) 
     If(Associated(coef_scatt_ir % ifmv_wcl_ph_val )) &
      & Deallocate ( coef_scatt_ir % ifmv_wcl_ph_val ,stat= io_status(80) ) 
     If(Associated(coef_scatt_ir % fmv_aer_ph_val )) &
      & Deallocate ( coef_scatt_ir % fmv_aer_ph_val  , stat= io_status(81) ) 
     If(Associated(coef_scatt_ir % fmv_aer_ph_val_cos )) &
      & Deallocate ( coef_scatt_ir % fmv_aer_ph_val_cos ,stat= io_status(82) ) 
     If(Associated(coef_scatt_ir % ifmv_aer_ph_val )) &
      & Deallocate ( coef_scatt_ir % ifmv_aer_ph_val ,stat= io_status(83) ) 
     If(Associated(coef_scatt_ir % fmv_wcl_ph_val )) &
      & Deallocate ( coef_scatt_ir % fmv_wcl_ph_val ,stat= io_status(84) ) 
     If(Associated(coef_scatt_ir % fmv_icl_ph_val )) &
      & Deallocate ( coef_scatt_ir % fmv_icl_ph_val ,stat= io_status(85) ) 
     If(Associated(coef_scatt_ir % fmv_icl_ph_val_cos )) &
      & Deallocate ( coef_scatt_ir % fmv_icl_ph_val_cos ,stat= io_status(86) ) 
     If(Associated(coef_scatt_ir % ifmv_icl_ph_val )) &
      & Deallocate ( coef_scatt_ir % ifmv_icl_ph_val ,stat= io_status(87) ) 
     If(Associated(coef_scatt_ir % fmv_icl_dg )) &
      & Deallocate ( coef_scatt_ir % fmv_icl_dg ,stat= io_status(88) ) 
     If(Associated(coef_scatt_ir % channels_solar )) &
      & Deallocate ( coef_scatt_ir % channels_solar ,stat= io_status(89) ) 
     If(Associated(coef_scatt_ir % abs )) &
      & Deallocate ( coef_scatt_ir % abs ,stat= io_status(90) ) 
     If(Associated(coef_scatt_ir % sca )) &
      & Deallocate ( coef_scatt_ir % sca ,stat= io_status(91) ) 
     If(Associated(coef_scatt_ir % bpr )) &
      & Deallocate ( coef_scatt_ir % bpr ,stat= io_status(92) ) 
     If(Associated(coef_scatt_ir % pha )) &
      & Deallocate ( coef_scatt_ir % pha ,stat= io_status(93) ) 
     If(Associated(coef_scatt_ir % confac )) &
      & Deallocate ( coef_scatt_ir % confac ,stat= io_status(94) ) 

     If ( coef_scatt_ir % fmv_aer_comp > 0 ) Then
       Do n = 1, coef_scatt_ir % fmv_aer_comp
         Deallocate ( optp%optpaer(n) % abs, stat= io_status(95)) 
         Deallocate ( optp%optpaer(n) % sca, stat= io_status(96)) 
         Deallocate ( optp%optpaer(n) % bpr, stat= io_status(97)) 
         Deallocate ( optp%optpaer(n) % pha, stat= io_status(98)) 
         Deallocate ( optp%optpaer(n) % fmv_aer_rh_val, stat= io_status(99)) 
       Enddo
     End If

     If( coef_scatt_ir % fmv_wcl_comp > 0 ) Then
       Do n = 1, coef_scatt_ir % fmv_wcl_comp
         Deallocate ( optp%optpwcl(n) % abs, stat= io_status(100)) 
         Deallocate ( optp%optpwcl(n) % sca, stat= io_status(101)) 
         Deallocate ( optp%optpwcl(n) % bpr, stat= io_status(102)) 
         Deallocate ( optp%optpwcl(n) % pha, stat= io_status(103)) 
         Deallocate ( optp%optpwcl(n) % fmv_wcl_rh_val, stat= io_status(104)) 
       Enddo
     End If

     If( coef_scatt_ir % fmv_wcl_comp > 0 .and. &
        &  coef_scatt_ir % fmv_aer_comp > 0 ) Then
       Do n = 1 , 2
         Deallocate( optp%optpicl(n) % abs, stat= io_status(105))
         Deallocate( optp%optpicl(n) % sca, stat= io_status(106))
         Deallocate( optp%optpicl(n) % bpr, stat= io_status(107))
         Deallocate( optp%optpicl(n) % pha, stat= io_status(108))
       Enddo
     End If
     If(Associated( optp%optpaer)) &
      & Deallocate( optp%optpaer, stat= io_status(109))
     If(Associated( optp%optpicl)) &
      & Deallocate( optp%optpicl, stat= io_status(110))
     If(Associated( optp%optpwcl)) &
      & Deallocate( optp%optpwcl, stat= io_status(111))

  Endif

  ! reinitialize coef structure for all single types
  coef % id_platform       = 0_JPIM
  coef % id_sat            = 0_JPIM
  coef % id_inst           = 0_JPIM
  coef % id_sensor         = 0_JPIM
  coef % id_comp_lvl       = 0_JPIM
  coef % id_creation_date  = (/ 0_JPIM, 0_JPIM, 0_JPIM /)
  coef % id_creation       = 'xxxx'
  coef % id_Common_name    = 'xxxx'
  coef % fmv_model_def     = 'xxxx'
  coef % fmv_model_ver     = 0_JPIM
  coef % fmv_chn           = 0_JPIM
  coef % fmv_gas           = 0_JPIM
  coef % nmixed            = 0_JPIM
  coef % nwater            = 0_JPIM
  coef % nozone            = 0_JPIM
  coef % nwvcont           = 0_JPIM
  coef % nco2              = 0_JPIM
  coef % nn2o              = 0_JPIM
  coef % nco               = 0_JPIM
  coef % nch4              = 0_JPIM
  coef % nlevels           = 0_JPIM
  coef % nlayers           = 0_JPIM
  coef % IncTop            = .false.
  coef % ncmixed           = 0_JPIM
  coef % ncwater           = 0_JPIM
  coef % ncozone           = 0_JPIM
  coef % ncwvcont          = 0_JPIM
  coef % ncco2             = 0_JPIM
  coef % ncn2o             = 0_JPIM
  coef % ncco              = 0_JPIM
  coef % ncch4             = 0_JPIM
  coef % nintmixed         = 0_JPIM
  coef % nintwater         = 0_JPIM
  coef % nintozone         = 0_JPIM
  coef % nintwvcont        = 0_JPIM
  coef % nintco2           = 0_JPIM
  coef % nintn2o           = 0_JPIM
  coef % nintco            = 0_JPIM
  coef % nintch4           = 0_JPIM
  coef % ws_nomega         = 1_JPIM ! used in automatic array declaration
                                    ! in rttov_tl, rttov_ad rttov_refsun*.F90
  coef % fc_speedl         = 0._JPRB
  coef % fc_planck_c1      = 0._JPRB
  coef % fc_planck_c2      = 0._JPRB
  coef % fc_sat_height     = 0._JPRB
  coef % fastem_ver        = 0_JPIM
  coef % fastem_coef_nb    = 0_JPIM
  coef % ssirem_ver        = 0_JPIM
  coef % ratoe             = 0._JPRB
  coef % mwcldtop          = 0_JPIM

  ! Check if any deallocation statement failed
  ! In case of failure send an error report for each case
  ! If more than 2 cases then the error is "Fatal"
  If( Any(io_status /= errorstatus_success) ) Then
     Do ios = 1, n_ios
        If( io_status(ios) /= errorstatus_success ) Then
           errorstatus = errorstatus_info
           Write( errMessage, '( "deallocation of coefficent structure number ",i3 )' ) ios
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        End If
     End Do
     If ( Count(io_status /= errorstatus_success) <= 2 ) Then
        errorstatus = errorstatus_warning
     Else
        errorstatus = errorstatus_fatal
     End If
     Write( errMessage, '( "deallocation of coefficent structure" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  Nullify(coef % gaz_units)
  Nullify(coef % mixedgas)
  Nullify(coef % watervapour)
  Nullify(coef % ozone)
  Nullify(coef % wvcont)
  Nullify(coef % co2)
  Nullify(coef % n2o)
  Nullify(coef % co)
  Nullify(coef % ch4)
  Nullify(coef % mixedgasint)
  Nullify(coef % watervapourint)
  Nullify(coef % ozoneint)
  Nullify(coef % wvcontint)
  Nullify(coef % co2int)
  Nullify(coef % n2oint)
  Nullify(coef % coint)
  Nullify(coef % ch4int)
  Nullify(coef % fmv_gas_id)
  Nullify(coef % fmv_gas_pos)
  Nullify(coef % fmv_var)
  Nullify(coef % fmv_coe)
  Nullify(coef % fmv_lvl)
  Nullify(coef % ff_ori_chn)
  Nullify(coef % ff_val_chn)
  Nullify(coef % ff_cwn)
  Nullify(coef % ff_bco)
  Nullify(coef % ff_bcs)
  Nullify(coef % ff_gam)
  Nullify(coef % fastem_polar)
  Nullify(coef % ssirem_chn)
  Nullify(coef % ssirem_a0)
  Nullify(coef % ssirem_a1)
  Nullify(coef % ssirem_a2)
  Nullify(coef % ssirem_xzn1)
  Nullify(coef % ssirem_xzn2)
  Nullify(coef % fastem_coef)
  Nullify(coef % ref_prfl_t)
  Nullify(coef % ref_prfl_mr)
  Nullify(coef % lim_prfl_p)
  Nullify(coef % lim_prfl_tmax)
  Nullify(coef % lim_prfl_tmin)
  Nullify(coef % lim_prfl_gmax)
  Nullify(coef % lim_prfl_gmin)
  Nullify(coef % ref_prfl_p)


  coef_scatt_ir % dim  = 0
  coef_scatt_ir % fmv_aer_chn = 0
  coef_scatt_ir % fmv_wcl_chn = 0
  coef_scatt_ir % fmv_icl_chn = 0
  coef_scatt_ir % fmv_aer_pha_chn = 0
  coef_scatt_ir % fmv_wcl_pha_chn = 0
  coef_scatt_ir % fmv_icl_pha_chn = 0
  coef_scatt_ir % fmv_aer_sun_chn = 0
  coef_scatt_ir % fmv_wcl_sun_chn = 0
  coef_scatt_ir % fmv_icl_sun_chn = 0
  coef_scatt_ir % fmv_aer_comp = 0
  coef_scatt_ir % fmv_wcl_comp = 0
  coef_scatt_ir % fmv_icl_comp = 0
  coef_scatt_ir % fmv_icl_ishp = 0
  coef_scatt_ir % fmv_aer_pha_ioff = 0
  coef_scatt_ir % fmv_wcl_pha_ioff = 0
  coef_scatt_ir % fmv_icl_pha_ioff = 0
  coef_scatt_ir % fmv_aer_ph = 0
  coef_scatt_ir % fmv_wcl_ph = 0
  coef_scatt_ir % fmv_icl_ph = 0
  coef_scatt_ir % icl_nabs = 0
  coef_scatt_ir % icl_nsca = 0
  coef_scatt_ir % icl_nbpr = 0
  Nullify( coef_scatt_ir % fmv_aer_rh )
  Nullify( coef_scatt_ir % fmv_wcl_rh )
  Nullify( coef_scatt_ir % fmv_aer_rh_val )
  Nullify( coef_scatt_ir % fmv_wcl_rh_val )
  Nullify( coef_scatt_ir % fmv_wcl_ph_val_cos )
  coef_scatt_ir % fmv_wcl_ph_val_min = 0._jprb
  Nullify( coef_scatt_ir % ifmv_wcl_ph_val )
  Nullify( coef_scatt_ir % fmv_aer_ph_val )
  Nullify( coef_scatt_ir % fmv_aer_ph_val_cos )
  Nullify( coef_scatt_ir % ifmv_aer_ph_val )
  coef_scatt_ir % fmv_aer_ph_val_min = 0._jprb
  Nullify( coef_scatt_ir % fmv_wcl_ph_val )
  Nullify( coef_scatt_ir % fmv_icl_ph_val )
  Nullify( coef_scatt_ir % fmv_icl_ph_val_cos )
  coef_scatt_ir % fmv_icl_ph_val_min = 0._jprb
  Nullify( coef_scatt_ir % ifmv_icl_ph_val )
  Nullify( coef_scatt_ir % fmv_icl_dg )
  Nullify( coef_scatt_ir % channels_solar )
  Nullify( coef_scatt_ir % abs )
  Nullify( coef_scatt_ir % sca )
  Nullify( coef_scatt_ir % bpr )
  Nullify( coef_scatt_ir % pha )
  Nullify( coef_scatt_ir % confac )



  Nullify( optp % optpaer )
  Nullify( optp % optpwcl )
  Nullify( optp % optpicl )

IF (LHOOK) CALL DR_HOOK('RTTOV_DEALLOC_COEF',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_dealloc_coef
