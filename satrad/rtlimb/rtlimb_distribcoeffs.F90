!
Subroutine rtlimb_distribcoeffs  (&
      & kmyproc,       &! id proc
      & kioproc,       &! proc for io
      & coef           )! inout
  ! Description:
  !
  ! Communicate the coefficient reading by proc 1 to other procs
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  ! Method:
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      08/11/2005 Niels Bormann
  !           19/12/2005 Modifications for MLS  (N. Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rtlimb_const, Only :  gas_id_mixed, ngases_max
  USE MPL_MODULE, ONLY : MPL_BROADCAST
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       & rtlimb_coef 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim),  Intent(in)     :: kmyproc  ! logical processor id
  Integer(Kind=jpim),  Intent(in)     :: kioproc  ! processor  dedicated for io

  ! scalar arguments with intent(inout):
  Type( rtlimb_coef ), Intent (inout) :: coef   ! coefficients 

  ! Local Scalars:
  Integer(Kind=jpim)  :: kcoef(71)
  Real(Kind=JPRB)     :: zcoef(5)
  Character (len=144) :: ccoef
  Integer(Kind=jpim)  :: kdim,itag
  Integer(Kind=jpim)  :: i
  Logical             :: lallo

  ! Functions:
  REAL(KIND=JPRB)     :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  ! 0 Initialise variables
  !---------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTLIMB_DISTRIBCOEFFS',0,ZHOOK_HANDLE)

  kcoef(:) = 0
  zcoef(:) = 0.0
  ccoef =  'xxxx'
  lallo = kmyproc.ne.kioproc

  If (kmyproc == kioproc) Then
    kcoef(1)= coef % id_platform
    kcoef(2)= coef % id_sat
    kcoef(3)= coef % id_inst
    kcoef(4)= coef % id_sensor
    kcoef(5)= coef % id_comp_lvl
    kcoef(6:8)= coef % id_creation_date
    kcoef(9)= coef % fmv_chn
    kcoef(10)= coef % fmv_nobs
    kcoef(11)= coef % fmv_max_nsc
    kcoef(12)= coef % fmv_gas
    kcoef(13)= coef % nmixed
    kcoef(14)= coef % nwater
    kcoef(15)= coef % nozone
    kcoef(16)= coef % nwvcont
    kcoef(17)= coef % nco2
    kcoef(18)= coef % nn2o
    kcoef(19)= coef % nco
    kcoef(20)= coef % nch4
    kcoef(21)= coef % nlevels
    kcoef(22)= coef % fastem_ver
    kcoef(23)= coef % fastem_coef_nb
    kcoef(24)= coef % ssirem_ver
    kcoef(25)= coef % nfov
    kcoef(26)= coef % mfov
    kcoef(27)= coef % nftan

! Check if array are associated in PE1 to send the information to other PEs

    kcoef(28:68)=0

    If (Associated( coef % fmv_gas_id))  kcoef(28)=1
    If (Associated( coef % fmv_gas_pos)) kcoef(29)=1
    If (Associated( coef % fmv_var))     kcoef(30)=1
    If (Associated( coef % fmv_lvl))     kcoef(31)=1
    If (Associated( coef % ff_ori_chn))  kcoef(32)=1
    If (Associated( coef % ff_val_chn))  kcoef(33)=1
    If (Associated( coef % ff_cwn))      kcoef(34)=1
    If (Associated( coef % ff_bco))      kcoef(35)=1
    If (Associated( coef % ff_bcs))      kcoef(36)=1
    If (Associated( coef % ff_gam))      kcoef(37)=1
    If (Associated( coef % ff_nsc))      kcoef(38)=1
    If (Associated( coef % ff_isc))      kcoef(39)=1
    If (Associated( coef % ff_wsc))      kcoef(40)=1
    If (Associated( coef % fastem_polar)) kcoef(41)=1
    If (Associated( coef % ssirem_chn))  kcoef(42)=1
    If (Associated( coef % ssirem_a0))   kcoef(43)=1
    If (Associated( coef % ssirem_a1))   kcoef(44)=1
    If (Associated( coef % ssirem_a2))   kcoef(45)=1
    If (Associated( coef % ssirem_xzn1)) kcoef(46)=1
    If (Associated( coef % ssirem_xzn2)) kcoef(47)=1
    If (Associated( coef % fastem_coef)) kcoef(48)=1
    If (Associated( coef % gaz_units))   kcoef(49)=1
    If (Associated( coef % ref_prfl_p))  kcoef(50)=1
    If (Associated( coef % ref_prfl_z))  kcoef(51)=1
    If (Associated( coef % ref_prfl_t))  kcoef(52)=1
    If (Associated( coef % ref_prfl_mr)) kcoef(53)=1
    If (Associated( coef % lim_prfl_p))  kcoef(54)=1
    If (Associated( coef % lim_prfl_tmax)) kcoef(55)=1
    If (Associated( coef % lim_prfl_tmin)) kcoef(56)=1
    If (Associated( coef % lim_prfl_gmax)) kcoef(57)=1
    If (Associated( coef % lim_prfl_gmin)) kcoef(58)=1
    If (Associated( coef % mixedgas))    kcoef(59)=1
    If (Associated( coef % watervapour)) kcoef(60)=1
    If (Associated( coef % ozone))       kcoef(61)=1
    If (Associated( coef % wvcont))      kcoef(62)=1
    If (Associated( coef % co2))         kcoef(63)=1
    If (Associated( coef % n2o))         kcoef(64)=1
    If (Associated( coef % co))          kcoef(65)=1
    If (Associated( coef % ch4))         kcoef(66)=1
    If (Associated( coef % spthstar))    kcoef(67)=1
    If (Associated( coef % fov_z))       kcoef(68)=1
    If (Associated( coef % fov_y))       kcoef(69)=1
    If (Associated( coef % fov_a))       kcoef(70)=1
    If (Associated( coef % iftan))       kcoef(71)=1

    ccoef= coef % id_creation//coef % id_Common_name//coef % fmv_model_def

    zcoef(1)= coef % fc_speedl
    zcoef(2)= coef % fc_planck_c1
    zcoef(3)= coef % fc_planck_c2
    zcoef(4)= coef % fc_sat_height
    zcoef(5)= coef % fov_int 

  End If

! Send 'constant' information to other PEs

  itag=7500
  call gstats(1766,2)
  Call MPL_BROADCAST(kcoef(1:71),KROOT=kioproc,KTAG=ITAG+1,CDSTRING='rtlimb_distribcoeffs:')
  Call MPL_BROADCAST(zcoef(1:5),KROOT=kioproc,KTAG=ITAG+2,CDSTRING='rtlimb_distribcoeffs:')
  Call MPL_BROADCAST(ccoef(1:144),KROOT=kioproc,KTAG=ITAG+3,CDSTRING='rtlimb_distribcoeffs:')
  call gstats(1766,3)

  If (kmyproc.ne.kioproc) Then
    coef % id_platform=kcoef(1)
    coef % id_sat=kcoef(2)
    coef % id_inst=kcoef(3)
    coef % id_sensor=kcoef(4)
    coef % id_comp_lvl=kcoef(5)
    coef % id_creation_date=kcoef(6:8)
    coef % fmv_chn=kcoef(9)
    coef % fmv_nobs=kcoef(10)
    coef % fmv_max_nsc=kcoef(11)
    coef % fmv_gas=kcoef(12)
    coef % nmixed=kcoef(13)
    coef % nwater=kcoef(14)
    coef % nozone=kcoef(15)
    coef % nwvcont=kcoef(16)
    coef % nco2=kcoef(17)
    coef % nn2o=kcoef(18)
    coef % nco=kcoef(19)
    coef % nch4=kcoef(20)
    coef % nlevels=kcoef(21)
    coef % fastem_ver=kcoef(22)
    coef % fastem_coef_nb=kcoef(23)
    coef % ssirem_ver=kcoef(24)
    coef % nfov=kcoef(25)
    coef % mfov=kcoef(26)
    coef % nftan=kcoef(27)

    coef % id_creation=ccoef(1:80)
    coef % id_Common_name=ccoef(81:112)
    coef % fmv_model_def=ccoef(113:144)
  
    coef % fc_speedl=zcoef(1)
    coef % fc_planck_c1=zcoef(2)
    coef % fc_planck_c2=zcoef(3)
    coef % fc_sat_height=zcoef(4)
    coef % fov_int=zcoef(5)
  End If
  
! Send 'arrays' information if associated to other PEs

  call gstats(1766,2)
  If( kcoef(28) == 1 ) Then
    if (lallo) Allocate(coef % fmv_gas_id ( coef % fmv_gas ))
    Call MPL_BROADCAST(coef % fmv_gas_id(1:coef % fmv_gas), &
                      & KROOT=kioproc,KTAG=ITAG+28,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(29) == 1 ) Then
    if (lallo) Allocate(coef % fmv_gas_pos (  ngases_max ))
    Call MPL_BROADCAST(coef % fmv_gas_pos(1: ngases_max), &
                     & KROOT=kioproc,KTAG=ITAG+29,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(30) == 1 ) Then
    if (lallo) Allocate(coef % fmv_var ( coef % fmv_gas ))
    Call MPL_BROADCAST(coef % fmv_var(1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+30,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(31) == 1 ) Then
    if (lallo) Allocate(coef % fmv_lvl ( coef % fmv_gas ))
    Call MPL_BROADCAST(coef % fmv_lvl(1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+31,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(32) == 1 ) Then
    if (lallo) Allocate(coef % ff_ori_chn ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_ori_chn(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+32,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(33) == 1 ) Then
    if (lallo) Allocate(coef % ff_val_chn ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_val_chn(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+33,CDSTRING='rtlimb_distribcoeffs:')
  End If 
  If( kcoef(34) == 1 ) Then
    if (lallo) Allocate(coef % ff_cwn ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_cwn(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+34,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(35) == 1 ) Then
    if (lallo) Allocate(coef % ff_bco ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_bco(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+35,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(36) == 1 ) Then
    if (lallo) Allocate(coef % ff_bcs ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_bcs(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+36,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(37) == 1 ) Then
    if (lallo) Allocate(coef % ff_gam ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ff_gam(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+37,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(38) == 1 ) Then
    if (lallo) Allocate(coef % ff_nsc ( coef % fmv_nobs ))
    Call MPL_BROADCAST(coef % ff_nsc(1:coef % fmv_nobs), &
                     & KROOT=kioproc,KTAG=ITAG+38,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(39) == 1 ) Then
    if (lallo) Allocate(coef % ff_isc ( coef % fmv_max_nsc, coef % fmv_nobs ))
    Kdim= coef%fmv_max_nsc * coef%fmv_nobs
    Call MPL_BROADCAST(coef % ff_isc(1:coef%fmv_max_nsc,1:coef%fmv_nobs), &
                     & KROOT=kioproc,KTAG=ITAG+39,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(40) == 1 ) Then
    if (lallo) Allocate(coef % ff_wsc (coef % fmv_max_nsc, coef % fmv_nobs ))
    Kdim= coef%fmv_max_nsc * coef%fmv_nobs
    Call MPL_BROADCAST(coef % ff_wsc(1:coef%fmv_max_nsc,1:coef%fmv_nobs), &
                     & KROOT=kioproc,KTAG=ITAG+40,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(41) == 1 ) Then
    if (lallo) Allocate(coef % fastem_polar ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % fastem_polar(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+41,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(42) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_chn ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_chn(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+42,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(43) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_a0 ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_a0(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+43,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(44) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_a1 ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_a1(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+44,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(45) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_a2 ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_a2(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+45,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(46) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_xzn1 ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_xzn1(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+46,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(47) == 1 ) Then
    if (lallo) Allocate(coef % ssirem_xzn2 ( coef % fmv_chn ))
    Call MPL_BROADCAST(coef % ssirem_xzn2(1:coef % fmv_chn), &
                     & KROOT=kioproc,KTAG=ITAG+47,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(48) == 1 ) Then
    if (lallo) Allocate(coef % fastem_coef ( coef % fastem_coef_nb ))
    Call MPL_BROADCAST(coef % fastem_coef(1:coef % fastem_coef_nb), &
                     & KROOT=kioproc,KTAG=ITAG+48,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(49) == 1 ) Then
    if (lallo) Allocate(coef % gaz_units ( coef % fmv_gas ))
    Call MPL_BROADCAST(coef % gaz_units(1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+49,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(50) == 1 ) Then
    Kdim= coef % fmv_lvl(gas_id_mixed)
    if (lallo) Allocate(coef % ref_prfl_p ( kdim ))
    Call MPL_BROADCAST(coef % ref_prfl_p(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+50,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(51) == 1 ) Then
    Kdim= coef % fmv_lvl(gas_id_mixed)
    if (lallo) Allocate(coef % ref_prfl_z ( kdim ))
    Call MPL_BROADCAST(coef % ref_prfl_z(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+51,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(52) == 1 ) Then
    if (lallo) Allocate(coef % ref_prfl_t (coef % fmv_lvl(gas_id_mixed),coef % fmv_gas ) )
    Kdim= coef % fmv_lvl(gas_id_mixed)*coef % fmv_gas
    Call MPL_BROADCAST(coef % ref_prfl_t(1:coef % fmv_lvl(gas_id_mixed),1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+52,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(53) == 1 ) Then
    if (lallo) Allocate(coef % ref_prfl_mr (coef % fmv_lvl(gas_id_mixed),coef % fmv_gas ) )
    Kdim= coef % fmv_lvl(gas_id_mixed)*coef % fmv_gas
    Call MPL_BROADCAST(coef % ref_prfl_mr(1:coef % fmv_lvl(gas_id_mixed),1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+53,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(54) == 1 ) Then
    if (lallo) Allocate(coef % lim_prfl_p (coef % fmv_lvl(gas_id_mixed)))
    Kdim= coef % fmv_lvl(gas_id_mixed)
    Call MPL_BROADCAST(coef % lim_prfl_p(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+54,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(55) == 1 ) Then
    if (lallo) Allocate(coef % lim_prfl_tmax (coef % fmv_lvl(gas_id_mixed)))
    Kdim= coef % fmv_lvl(gas_id_mixed)
    Call MPL_BROADCAST(coef % lim_prfl_tmax(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+55,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(56) == 1 ) Then
    if (lallo) Allocate(coef % lim_prfl_tmin (coef % fmv_lvl(gas_id_mixed)))
    Kdim= coef % fmv_lvl(gas_id_mixed)
    Call MPL_BROADCAST(coef % lim_prfl_tmin(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+56,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(57) == 1 ) Then
    if (lallo) Allocate(coef % lim_prfl_gmax (coef % fmv_lvl(gas_id_mixed),coef % fmv_gas ) )
    Kdim= coef % fmv_lvl(gas_id_mixed)*coef % fmv_gas
    Call MPL_BROADCAST(coef % lim_prfl_gmax(1:coef % fmv_lvl(gas_id_mixed),1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+57,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(58) == 1 ) Then
    if (lallo) Allocate(coef % lim_prfl_gmin (coef % fmv_lvl(gas_id_mixed),coef % fmv_gas ) )
    Kdim= coef % fmv_lvl(gas_id_mixed)*coef % fmv_gas
    Call MPL_BROADCAST(coef % lim_prfl_gmin(1:coef % fmv_lvl(gas_id_mixed),1:coef % fmv_gas), &
                     & KROOT=kioproc,KTAG=ITAG+58,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(59) == 1 ) Then
    if (lallo) Allocate(coef % mixedgas ( coef % nlevels,coef % fmv_chn, coef % nmixed)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nmixed
    Call MPL_BROADCAST(coef % mixedgas(1:coef % nlevels,1:coef % fmv_chn,1:coef % nmixed), &
                     & KROOT=kioproc,KTAG=ITAG+59,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(60) == 1 ) Then
    if (lallo) Allocate(coef % watervapour ( coef % nlevels, coef % fmv_chn, coef % nwater)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nwater
    Call MPL_BROADCAST(coef % watervapour(1:coef % nlevels,1: coef % fmv_chn,1:coef % nwater), &
                     & KROOT=kioproc,KTAG=ITAG+60,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(61) == 1 ) Then
    if (lallo) Allocate(coef % ozone ( coef % nlevels, coef % fmv_chn, coef % nozone)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nozone
    Call MPL_BROADCAST(coef % ozone(1: coef % nlevels,1:coef % fmv_chn,1:coef % nozone), &
                     & KROOT=kioproc,KTAG=ITAG+61,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(62) == 1 ) Then
    if (lallo) Allocate(coef % wvcont ( coef % nlevels, coef % fmv_chn, coef % nwvcont)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nwvcont
    Call MPL_BROADCAST(coef % wvcont(1:coef % nlevels,1:coef % fmv_chn,1:coef % nwvcont), &
                     & KROOT=kioproc,KTAG=ITAG+62,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(63) == 1 ) Then
    if (lallo) Allocate(coef % co2 ( coef % nlevels, coef % fmv_chn, coef % nco2)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nco2
    Call MPL_BROADCAST(coef % co2(1:coef % nlevels,1:coef % fmv_chn,1:coef % nco2), &
                     & KROOT=kioproc,KTAG=ITAG+63,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(64) == 1 ) Then
    if (lallo) Allocate(coef % n2o ( coef % nlevels, coef % fmv_chn, coef % nn2o)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nn2o
    Call MPL_BROADCAST(coef % n2o(1:coef % nlevels,1:coef % fmv_chn,1:coef % nn2o), &
                     & KROOT=kioproc,KTAG=ITAG+64,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(65) == 1 ) Then
    if (lallo) Allocate(coef % co ( coef % nlevels, coef % fmv_chn, coef % nco)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nco
    Call MPL_BROADCAST(coef % co(1: coef % nlevels,1:coef % fmv_chn,1:coef % nco), &
                     & KROOT=kioproc,KTAG=ITAG+65,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(66) == 1 ) Then
    if (lallo) Allocate(coef % ch4 ( coef % nlevels, coef % fmv_chn, coef % nch4)) 
    Kdim=  coef % nlevels*coef % fmv_chn*coef % nch4
    Call MPL_BROADCAST(coef % ch4(1: coef % nlevels,1:coef % fmv_chn,1:coef % nch4), &
                     & KROOT=kioproc,KTAG=ITAG+66,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(67) == 1 ) Then
    Kdim= coef % fmv_lvl(gas_id_mixed)
    if (lallo) Allocate(coef % spthstar ( kdim ))
    Call MPL_BROADCAST(coef % spthstar(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+67,CDSTRING='rtlimb_distribcoeffs:')
  End If


  If( kcoef(68) == 1 ) Then
    Kdim= coef % nfov
    if (lallo) Allocate(coef % fov_z ( kdim ))
    Call MPL_BROADCAST(coef % fov_z(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+68,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(69) == 1 ) Then
    Kdim= coef % nfov
    if (lallo) Allocate(coef % fov_y ( kdim ))
    Call MPL_BROADCAST(coef % fov_y(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+69,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(70) == 1 ) Then
    Kdim= coef % nfov - 1
    if (lallo) Allocate(coef % fov_a ( kdim ))
    Call MPL_BROADCAST(coef % fov_a(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+70,CDSTRING='rtlimb_distribcoeffs:')
  End If

  If( kcoef(71) == 1 ) Then
    Kdim= coef % nftan
    if (lallo) Allocate(coef % iftan ( kdim) )
    Call MPL_BROADCAST(coef % iftan(1:kdim), &
                     & KROOT=kioproc,KTAG=ITAG+71,CDSTRING='rtlimb_distribcoeffs:')
  End If
  call gstats(1766,3)

  IF (LHOOK) CALL DR_HOOK('RTLIMB_DISTRIBCOEFFS',1,ZHOOK_HANDLE)

  Return

End Subroutine rtlimb_distribcoeffs
