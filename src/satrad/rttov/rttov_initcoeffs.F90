!
Subroutine rttov_initcoeffs  (&
       & errorstatus,   &! out
       & laerosol,      &! in
       & lcloud,        &! in
       & coef,          &! inout
       & coef_scatt_ir, &! inout
       & optp,          &! inout
       & knproc,        &! in Optional
       & kmyproc,       &! in Optional
       & kioproc        )! in Optional 
  ! Description:
  !
  !   coef arrays initialisation for all pes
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
  !  1.0       17/05/2004  Original (based on rttov_readcoeffs)
  !  1.1       01/06/2005  Marco Matricardi (ECMWF):
  !               --       Added variables for CO2,N2O, CO and CH4.
  !  1.2       2/11/2007   Made mwcldtop variable (R Saunders)
  !  1.3       2/11/2007   Included polarimetric type for GHz calc (RS)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
        & sensor_id_mw        ,&
        & sensor_id_po        ,&
        & errorstatus_success ,&
        & errorstatus_fatal   ,&
        & gas_id_mixed        ,&
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_wvcont       ,&
        & gas_id_co2          ,&
        & gas_id_n2o          ,&
        & gas_id_co           ,&
        & gas_id_ch4          ,&
        & gas_unit_specconc   ,&
        & gas_unit_ppmv       ,&
        & earthradius         ,&
        & mwcldtp             ,&
        & pressure_top 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  ! Imported Type Definitions:
  Use rttov_types, Only :      &
        & rttov_coef,          &
        & rttov_coef_scatt_ir, &
        & rttov_optpar_ir  

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Optional, Intent(in) :: knproc   ! number of procs
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! procs dedicated for io
  Logical, Intent(in) :: laerosol  ! Switch for aerosol 
  Logical, Intent(in) :: lcloud    ! Switch for cloud

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code
  Type( rttov_coef ), Intent (inout) :: coef   ! coefficients
  Type( rttov_coef_scatt_ir),Intent (inout) :: coef_scatt_ir
  Type( rttov_optpar_ir),Intent (inout)     :: optp

!INTF

#include "rttov_errorreport.h"
#include "rttov_distribcoeffs.h"
#include "rttov_q2v.h"

  ! Local Scalars:
  Integer(Kind=jpim) :: inproc,imyproc,iioproc
  Integer(Kind=jpim) :: alloc_status(10)
  Integer(Kind=jpim) :: i,n,h

  Character (len=80) :: errMessage
  Character (len=16) :: NameOfRoutine = 'rttov_initcoeffs'
REAL(KIND=JPRB) :: ZHOOK_HANDLE


  !- End of header --------------------------------------------------------

  ! 0 Initialise variables
  !---------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',0_jpim,ZHOOK_HANDLE)
  errorstatus     = errorstatus_success
  alloc_status(:) = 0

  If ( .Not. Present (knproc) ) Then
     inproc = 1
  Else
     inproc = knproc
  Endif

  If ( .Not. Present (kmyproc) ) Then
     imyproc = 1
  Else
     imyproc = kmyproc
  Endif

  If ( .Not. Present (kioproc) ) Then
     iioproc = 1
  Else
     iioproc = kioproc
  Endif

  If ( inproc > 1 ) then
    Call rttov_distribcoeffs  (&
         & imyproc,       &! logical processor id
         & iioproc,       &! processor dedicated for reading
         & laerosol,      &!
         & lcloud,        &!
         & coef,          &! inout 
         & coef_scatt_ir, &! inout
         & optp)           ! inout
  Endif

  ! 5 Now compute auxillary variables and change unit for mixing ratios
  !--------------------------------------------------------------------

  ! ratio satellite altitude to earth radius
  coef % ratoe = ( earthradius + coef % fc_sat_height ) / earthradius

  ! planck variables
  Allocate ( coef % planck1 ( coef % fmv_chn ), stat= alloc_status(1))
  Allocate ( coef % planck2 ( coef % fmv_chn ), stat= alloc_status(2))
  If( Any(alloc_status /= 0) ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "allocation of Planck arrays")' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)
     Return
  End If
  coef % planck1(:) = coef % fc_planck_c1 * coef % ff_cwn(:) **3
  coef % planck2(:) = coef % fc_planck_c2 * coef % ff_cwn(:)

  ! frequency in GHz for MicroWaves
  If( coef % id_sensor == sensor_id_mw .or.coef % id_sensor == sensor_id_po ) Then
     Allocate ( coef % frequency_ghz ( coef % fmv_chn ), stat= alloc_status(1))
     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of frequency array")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)
        Return
     End If
     coef % frequency_ghz(:) = coef % fc_speedl * 1.0e-09_JPRB * coef % ff_cwn(:)
  Endif


  ! Conversion of gas mixing ratio units, if needed
  ! The correct unit for RTTOV calculations is ppmv
  ! Take care this conversion is only valid
  ! if all gases have the same unit
  h = coef % fmv_gas_pos(gas_id_watervapour)
  Do n = 1,  coef % fmv_gas
     If( coef % gaz_units( n ) == gas_unit_specconc ) Then
        ! Unit of gaz n is specific concentration
        Do i = 1, coef % nlevels
           ! Convert reference profile mixing ratio
           call rttov_q2v(                     &
                  & coef % gaz_units( h )       ,&
                  & coef % ref_prfl_mr ( i, h ) ,&
                  & coef % fmv_gas_id( n )      ,&
                  & coef % ref_prfl_mr ( i, n ) ,&
                  & coef % ref_prfl_mr ( i, n ) ) 
           ! Now unit of gaz n is ppmv for the reference
           ! in particular for H2O
           coef % gaz_units( n ) = gas_unit_ppmv
           ! Convert profile minimum limit mixing ratio
           call rttov_q2v(                       &
                  & coef % gaz_units( h )         ,&
                  & coef % ref_prfl_mr ( i, h )   ,&
                  & coef % fmv_gas_id( n )        ,&
                  & coef % lim_prfl_gmin ( i, n ) ,&
                  & coef % lim_prfl_gmin ( i, n ) ) 
           ! Convert profile maximum limit mixing ratio
           call rttov_q2v(                       &
                  & coef % gaz_units( h )         ,&
                  & coef % ref_prfl_mr ( i, h )   ,&
                  & coef % fmv_gas_id( n )        ,&
                  & coef % lim_prfl_gmax ( i, n ) ,&
                  & coef % lim_prfl_gmax ( i, n ) ) 
        End Do
     End If
  End Do


  ! 6 Compute specific variables for RTTOV7
  ! ---------------------------------------
  ! Test on model and coeff versions
  If( coef % fmv_model_ver == 7 ) Then
     Allocate ( coef % dp      ( coef % nlevels ), stat= alloc_status(1))
     Allocate ( coef % dpp     ( coef % nlevels ), stat= alloc_status(2))
     Allocate ( coef % tstar   ( coef % nlevels ), stat= alloc_status(3))
     Allocate ( coef % to3star ( coef % nlevels ), stat= alloc_status(4))
     Allocate ( coef % wstar   ( coef % nlevels ), stat= alloc_status(5))
     Allocate ( coef % ostar   ( coef % nlevels ), stat= alloc_status(6))
     Allocate ( coef % co2star   ( coef % nlevels ), stat= alloc_status(7))
     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of specific RTTOV7 arrays")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)
        Return
     End If

     ! pressure intervals between levels
     coef % dp(1) = coef % ref_prfl_p(1)
     coef % dp(2:coef % nlevels) = coef % ref_prfl_p(2:coef % nlevels) -&
                                   & coef % ref_prfl_p(1:coef % nlevels-1) 

     ! pressure quantity
     coef % dpp(1) = ( coef % ref_prfl_p(1)-pressure_top ) * pressure_top
     coef % dpp(2) = ( coef % ref_prfl_p(1)-pressure_top ) * coef % ref_prfl_p(1)
     Do i = 3, coef % nlevels
        coef % dpp(i) = ( coef % ref_prfl_p(i-1)-coef % ref_prfl_p(i-2) ) * &
                & coef % ref_prfl_p(i-1) 
        if( coef % ref_prfl_p(i) < mwcldtp )coef%mwcldtop = i
     Enddo

     ! reference layer quantities
     ! temperature
     n = coef % fmv_gas_pos(gas_id_mixed)
     coef % tstar(1) = coef % ref_prfl_t(1 , n)
     coef % tstar(2:coef % nlevels) = &
              & ( coef % ref_prfl_t(1:coef % nlevels-1 , n)  +   &
                & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 

     ! temperature for O3 profiles
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % to3star(1) = coef % ref_prfl_t(1 , n)
        coef % to3star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_t(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 
        n = coef % fmv_gas_pos(gas_id_ozone)
     Endif

     ! water vapour
     n = coef % fmv_gas_pos(gas_id_watervapour)
     coef % wstar(1) = coef % ref_prfl_mr(1 , n)
     coef % wstar(2:coef % nlevels) = &
              & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 

     ! ozone
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % ostar(1) = coef % ref_prfl_mr(1 , n)
        coef % ostar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CO2
     If ( coef % nco2 > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_co2)
        coef % co2star(1) = coef % ref_prfl_mr(1 , n)
        coef % co2star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2  
     End If
   End If
  !----------------------------------------------------------------------
  ! 7. Compute specific variables for RTTOV8
  ! AT PRESENT SAME VARIABLES AS RTTOV7
  ! ---------------------------------------
  ! Test on model and coeff versions
  If( coef % fmv_model_ver == 8 ) Then
     Allocate ( coef % dp      ( coef % nlevels ), stat= alloc_status(1))
     Allocate ( coef % dpp     ( coef % nlevels ), stat= alloc_status(2))
     Allocate ( coef % tstar   ( coef % nlevels ), stat= alloc_status(3))
     Allocate ( coef % to3star ( coef % nlevels ), stat= alloc_status(4))
     Allocate ( coef % wstar   ( coef % nlevels ), stat= alloc_status(5))
     Allocate ( coef % ostar   ( coef % nlevels ), stat= alloc_status(6))
     Allocate ( coef % co2star ( coef % nlevels ), stat= alloc_status(7))
     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of specific RTTOV8 arrays")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)
        Return
     End If

     ! pressure intervals between levels
     coef % dp(1) = coef % ref_prfl_p(1)
     coef % dp(2:coef % nlevels) = coef % ref_prfl_p(2:coef % nlevels) -&
                                   & coef % ref_prfl_p(1:coef % nlevels-1) 

     ! pressure quantity
     coef % dpp(1) = ( coef % ref_prfl_p(1)-pressure_top ) * pressure_top
     coef % dpp(2) = ( coef % ref_prfl_p(1)-pressure_top ) * coef % ref_prfl_p(1)
     Do i = 3, coef % nlevels
        coef % dpp(i) = ( coef % ref_prfl_p(i-1)-coef % ref_prfl_p(i-2) ) * &
                & coef % ref_prfl_p(i-1) 
        if( coef % ref_prfl_p(i) < mwcldtp )coef%mwcldtop = i
     Enddo

     ! reference layer quantities
     ! temperature
     n = coef % fmv_gas_pos(gas_id_mixed)
     coef % tstar(1) = coef % ref_prfl_t(1 , n)
     coef % tstar(2:coef % nlevels) = &
              & ( coef % ref_prfl_t(1:coef % nlevels-1 , n)  +   &
                & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 

     ! temperature for O3 profiles
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % to3star(1) = coef % ref_prfl_t(1 , n)
        coef % to3star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_t(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! water vapour
     n = coef % fmv_gas_pos(gas_id_watervapour)
     coef % wstar(1) = coef % ref_prfl_mr(1 , n)
     coef % wstar(2:coef % nlevels) = &
              & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 

     ! ozone
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % ostar(1) = coef % ref_prfl_mr(1 , n)
        coef % ostar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CO2
     If ( coef % nco2 > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_co2)
        coef % co2star(1) = coef % ref_prfl_mr(1 , n)
        coef % co2star(2:coef % nlevels) = &
                & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                  & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! N2O
     If ( coef % nn2o > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_n2o)
        coef % n2ostar(1) = coef % ref_prfl_mr(1 , n)
        coef % n2ostar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CO
     If ( coef % nco > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_co)
        coef % costar(1) = coef % ref_prfl_mr(1 , n)
        coef % costar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CH4
     If ( coef % nch4 > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ch4)
        coef % ch4star(1) = coef % ref_prfl_mr(1 , n)
        coef % ch4star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

  End If


  ! 8 Compute specific variables for RTTOV9
  ! AT PRESENT SAME VARIABLES AS RTTOV8
  ! ---------------------------------------
  ! Test on model and coeff versions
  If( coef % fmv_model_ver == 9 ) Then
     Allocate ( coef % dp      ( coef % nlevels ), stat= alloc_status(1))
     Allocate ( coef % dpp     ( coef % nlevels ), stat= alloc_status(2))
     Allocate ( coef % tstar   ( coef % nlevels ), stat= alloc_status(3))
     Allocate ( coef % to3star ( coef % nlevels ), stat= alloc_status(4))
     Allocate ( coef % wstar   ( coef % nlevels ), stat= alloc_status(5))
     Allocate ( coef % ostar   ( coef % nlevels ), stat= alloc_status(6))
     Allocate ( coef % co2star ( coef % nlevels ), stat= alloc_status(7))
     Allocate ( coef % n2ostar ( coef % nlevels ), stat= alloc_status(8))
     Allocate ( coef % costar  ( coef % nlevels ), stat= alloc_status(9))
     Allocate ( coef % ch4star ( coef % nlevels ), stat= alloc_status(10))
     If( Any(alloc_status /= 0) ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "allocation of specific RTTOV9 arrays")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)
        Return
     End If

     ! pressure intervals between levels
     coef % dp(1) = coef % ref_prfl_p(1)
     coef % dp(2:coef % nlevels) = coef % ref_prfl_p(2:coef % nlevels) -&
                                    & coef % ref_prfl_p(1:coef % nlevels-1) 

     ! pressure quantity
     coef % dpp(1) = ( coef % ref_prfl_p(1)-pressure_top ) * pressure_top
     coef % dpp(2) = ( coef % ref_prfl_p(1)-pressure_top ) * coef % ref_prfl_p(1)
     Do i = 3, coef % nlevels 
        coef % dpp(i) = ( coef % ref_prfl_p(i-1)-coef % ref_prfl_p(i-2) ) * &
                 & coef % ref_prfl_p(i-1)  
        if( coef % ref_prfl_p(i) < mwcldtp )coef%mwcldtop = i
     Enddo

     ! reference layer quantities
     ! temperature
     n = coef % fmv_gas_pos(gas_id_mixed)
     coef % tstar(1) = coef % ref_prfl_t(1 , n)
     coef % tstar(2:coef % nlevels) = &
               & ( coef % ref_prfl_t(1:coef % nlevels-1 , n)  +   &
                 & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 

     ! temperature for O3 profiles
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % to3star(1) = coef % ref_prfl_t(1 , n)
        coef % to3star(2:coef % nlevels) = &
                  & ( coef % ref_prfl_t(1:coef % nlevels-1 , n) + &
                    & coef % ref_prfl_t(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! water vapour
     n = coef % fmv_gas_pos(gas_id_watervapour)
     coef % wstar(1) = coef % ref_prfl_mr(1 , n)
     coef % wstar(2:coef % nlevels) = &
               & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                 & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 

     ! ozone
     If ( coef % nozone > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ozone)
        coef % ostar(1) = coef % ref_prfl_mr(1 , n)
        coef % ostar(2:coef % nlevels) = &
                  & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                    & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CO2
     If ( coef % nco2 > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_co2)
        coef % co2star(1) = coef % ref_prfl_mr(1 , n)
        coef % co2star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! N2O
     If ( coef % nn2o > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_n2o)
        coef % n2ostar(1) = coef % ref_prfl_mr(1 , n)
        coef % n2ostar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CO
     If ( coef % nco > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_co)
        coef % costar(1) = coef % ref_prfl_mr(1 , n)
        coef % costar(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif

     ! CH4
     If ( coef % nch4 > 0 ) Then
        n = coef % fmv_gas_pos(gas_id_ch4)
        coef % ch4star(1) = coef % ref_prfl_mr(1 , n)
        coef % ch4star(2:coef % nlevels) = &
                 & ( coef % ref_prfl_mr(1:coef % nlevels-1 , n) + &
                   & coef % ref_prfl_mr(2:coef % nlevels   , n)  ) / 2 
     Endif
  
  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_INITCOEFFS',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_initcoeffs
