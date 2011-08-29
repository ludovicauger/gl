!
Subroutine rttov_readcoeffs  (&
       & errorstatus,   &! out
       & aerosl,        &
       & clouds,        &
       & coef,          &! out
       & coef_scatt_ir, &! out
       & optp,          &
       & instrument,    &! in Optional
       & kmyproc,       &! in Optional
       & kioproc,       &! in Optional
       & file_id,       &! in Optional
       & file_id_scatt_ir, &! in Optional
       & file_id_optp,     &! in Optional
       & channels      ) ! in Optional 
  ! Description:
  !
  ! Read an ASCII or binary coefficient file and allocate coeff structure
  !   arrays according to the optional list of channels.
  !!!!!!!
  ! This version can run in a distibuted mode :
  ! IO PE will read the data which are broadcasted to the other pes.
  ! Be careful any 'reading' modifications in rttov_readcoeffs_ascii or
  ! rttov_readcoeffs_binary may have to be reported in rttov_distribcoeffs
  !!!!!!!
  ! The optional arguments instrument and file_id determines whether the
  !   file is already opened or not
  ! if  "instrument" is present the routine will try to open
  !         the corresponding binary file  (extension .bin) in read only mode.
  !         If it fails then it tries to open the ASCII file (extension .dat)
  !         File is closed before return.
  ! if  "instrument" is not present but file_id is present the  routine will
  !  access to the coefficient file already opened with the logical unit file_id.
  !  The ASCII/binary test is performed by reading the first characters, binary
  !  files will always start by "%RTTOV_COEFF" characters. An ASCII file cannot
  !  contain such a string at the beginning of the file because it will be
  !  considered as a section name which will not be recognised. File is NOT
  !  closed on return.
  ! The user can provide an optional list of channels in "channels" argument
  !  array to reduce the output coefficient structure to this list. This
  ! can be important for reducing the memory allocation required when running
  ! with advanced IR sounders (e.g. AIRS or IASI). If the user
  !  wants all channels the "channels" argument shall not be present.
  !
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
  !  1.1       02/01/2003  A few comments added (R Saunders)
  !  1.2       03/05/2004  Add specific RTTOV8 CO2 variable (P. Brunel)
  !  1.3       02/06/2004  Change tests on id_comp_lvl == 7 by tests on fmv_model_ver (P. Brunel)
  !  1.4       08/09/2004  Change ascii/binary file test to use Inquire (J. Cameron)
  !  1.5       05/07/2007  Nullify coef_scatt_ir structure (P. Marguinaud)
  !  1.6       11/10/2007  Nullify other unused pointers (P. Marguinaud)
  !  1.7       23/94/2008  Add some initialisation of scalars (P. Brunel)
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
        & version             ,&
        & release             ,&
        & minor_version       ,&
        & errorstatus_info    ,&
        & errorstatus_success ,&
        & errorstatus_fatal 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef,          &
        & rttov_coef_scatt_ir, &
        & rttov_optpar_ir 

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(in):
  Logical                     , Intent(in) :: aerosl
  Logical                     , Intent(in) :: clouds
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! procs dedicated for io
  Integer(Kind=jpim), Optional, Intent (in) :: instrument(3)  ! (platform, satellite identification, instrument) number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id      ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id_scatt_ir  ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id_optp      ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: channels(:)      ! list of channels to extract


  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code
  Type( rttov_coef ), Intent (out) :: coef   ! coefficients
  Type( rttov_coef_scatt_ir),Intent (out) :: coef_scatt_ir
  Type( rttov_optpar_ir),Intent (out)     :: optp

!INTF

#include "rttov_coeffname.h"
#include "rttov_opencoeff.h"
#include "rttov_errorreport.h"
#include "rttov_readcoeffs_binary.h"
#include "rttov_readcoeffs_ascii.h"

  ! Local Scalars:
  Logical           :: file_toclose
  Logical           :: file_binary
  Logical           :: existence
  Integer(Kind=jpim)   :: file_lu
  Integer(Kind=jpim)   :: imyproc,iioproc

  Character (len=256):: coeffname  ! file name for coefficient file
  Character (len=20) :: file_form
  Character (len=80) :: errMessage
  Character (len=16) :: NameOfRoutine = 'rttov_readcoeffs'
REAL(KIND=JPRB) :: ZHOOK_HANDLE


  !- End of header --------------------------------------------------------

  ! 0 Initialise variables
  !---------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',0_jpim,ZHOOK_HANDLE)
  errorstatus     = errorstatus_success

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

  If (imyproc == iioproc ) then
     file_toclose = .False.
     file_binary  = .False.

     If ( .Not. Present (file_id) ) Then
        file_lu = 0
     Else
        file_lu = file_id
     Endif

     Write( errMessage, '( "RTTOV library version ",i2,1x,i1,".",i1 )' )&
               & version, release, minor_version 
     Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)

     ! 1 Beginning of coefficient opening sequence
     !---------------------------------------------

     ! test arguments instrument and file_id to decide whether to open
     ! the file or not.
     If ( Present (instrument ) ) Then

        ! Binary filename
        Call rttov_coeffname ( errorstatus, instrument, coeffname, lbinary = .True.  )
        If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif

        ! test existence of binary file
        Inquire( FILE = coeffname, EXIST = existence )
        If ( existence ) Then
           Write( errMessage, '( "open binary coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open binary file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu, lbinary = .True. )
           If ( errorstatus /= errorstatus_success ) Then
              ! Binary open fails, try ASCII access
              ! ASCII filename
              Call rttov_coeffname ( errorstatus, instrument, coeffname )
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
              ! Open ASCII file
              Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
           Endif

        Else
           ! Try to open ASCII format
           ! ASCII filename
           Call rttov_coeffname ( errorstatus, instrument, coeffname )
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif
           Write( errMessage, '( "open ASCII coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open ASCII file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif

        End If
        file_toclose = .True.

     Else
        ! instrument argument missing
        If ( .Not. Present (file_id) ) Then
           ! file_id argument missing
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "instrument and file_id missing arguments." )' )
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif
     Endif

     ! Find out if the file is ascii or binary
     ! The inquire should work even if the file was opened externally
     INQUIRE(file_lu,FORM=file_form)
     IF ( file_form == 'FORMATTED' ) THEN
       file_binary = .FALSE.
     ELSEIF ( file_form == 'UNFORMATTED' ) THEN
       file_binary = .TRUE.
     ELSE
       errorstatus = errorstatus_fatal
       Write( errMessage, '(a)' ) 'Unknown file format: '//file_form
       CALL Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       RETURN
     ENDIF

     ! End of coefficient opening sequence
     !-------------------------------------
  Endif


  ! 2 initialize coef and coef_scatt_ir structures for all single types
  !--------------------------------------------------------------------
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

  Nullify(coef % fmv_gas_id)
  Nullify(coef % fmv_gas_pos)
  Nullify(coef % fmv_var)
  Nullify(coef % fmv_coe)
  Nullify(coef % fmv_int)
  Nullify(coef % fmv_lvl)

  Nullify(coef % gaz_units)
  Nullify(coef % ff_ori_chn)
  Nullify(coef % ff_val_chn)
  Nullify(coef % ff_cwn)
  Nullify(coef % ff_bco)
  Nullify(coef % ff_bcs)
  Nullify(coef % ff_gam)

  Nullify(coef % tt_chn)
  Nullify(coef % tt_val_chn)
  Nullify(coef % tt_cwn)
  Nullify(coef % tt_a0)
  Nullify(coef % tt_a1)

  Nullify(coef % ss_chn)
  Nullify(coef % ss_val_chn)
  Nullify(coef % ss_cwn)
  Nullify(coef % ss_solar_spectrum)

  Nullify(coef % woc_chn)
  Nullify(coef % woc_cwn)
  Nullify(coef % woc_waopc_ow)
  Nullify(coef % woc_waopc_fw)

  Nullify(coef % ws_npoint)
  Nullify(coef % ws_k_omega)

  Nullify(coef % fastem_coef)
  Nullify(coef % fastem_polar)
  
  Nullify(coef % ssirem_chn)
  Nullify(coef % ssirem_a0)
  Nullify(coef % ssirem_a1)
  Nullify(coef % ssirem_a2)
  Nullify(coef % ssirem_xzn1)
  Nullify(coef % ssirem_xzn2)

  Nullify(coef % ref_prfl_p)
  Nullify(coef % ref_prfl_t)
  Nullify(coef % ref_prfl_mr)

  Nullify(coef % lim_prfl_p)
  Nullify(coef % lim_prfl_tmax)
  Nullify(coef % lim_prfl_tmin)
  Nullify(coef % lim_prfl_gmax)
  Nullify(coef % lim_prfl_gmin)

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
  
  Nullify(coef % planck1)
  Nullify(coef % planck2)
  Nullify(coef % frequency_ghz)
  
  Nullify(coef % dp)
  Nullify(coef % dpp)
  Nullify(coef % tstar)
  Nullify(coef % to3star)
  Nullify(coef % wstar)
  Nullify(coef % ostar)
  Nullify(coef % co2star)
  Nullify(coef % n2ostar)
  Nullify(coef % costar)
  Nullify(coef % ch4star)
  

  coef_scatt_ir % dim  = 0_JPIM
  coef_scatt_ir % fmv_aer_chn = 0_JPIM
  coef_scatt_ir % fmv_wcl_chn = 0_JPIM
  coef_scatt_ir % fmv_icl_chn = 0_JPIM
  coef_scatt_ir % fmv_aer_pha_chn = 0_JPIM
  coef_scatt_ir % fmv_wcl_pha_chn = 0_JPIM
  coef_scatt_ir % fmv_icl_pha_chn = 0_JPIM
  coef_scatt_ir % fmv_aer_sun_chn = 0_JPIM
  coef_scatt_ir % fmv_wcl_sun_chn = 0_JPIM
  coef_scatt_ir % fmv_icl_sun_chn = 0_JPIM
  coef_scatt_ir % fmv_aer_comp = 0_JPIM
  coef_scatt_ir % fmv_wcl_comp = 0_JPIM
  coef_scatt_ir % fmv_icl_comp = 0_JPIM
  coef_scatt_ir % fmv_icl_ishp = 0_JPIM
  coef_scatt_ir % fmv_aer_pha_ioff = 0_JPIM
  coef_scatt_ir % fmv_wcl_pha_ioff = 0_JPIM
  coef_scatt_ir % fmv_icl_pha_ioff = 0_JPIM
  coef_scatt_ir % fmv_aer_ph = 0_JPIM
  coef_scatt_ir % fmv_wcl_ph = 0_JPIM
  coef_scatt_ir % fmv_icl_ph = 0_JPIM
  coef_scatt_ir % icl_nabs = 0_JPIM
  coef_scatt_ir % icl_nsca = 0_JPIM
  coef_scatt_ir % icl_nbpr = 0_JPIM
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


  If (imyproc == iioproc ) then
    ! 3 Read binary file
    !-------------------
    If( file_binary ) Then
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu,       &! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu       ) ! in 
       Endif

    ! 4 If no Binary file then read ASCII file
    !-----------------------------------------
    Else
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu,       &! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu       ) ! in 
       Endif

    Endif

    If( errorstatus /= errorstatus_success ) then
       ! Do not add any fatal/warning messages
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       Return
    End If

    If( file_toclose ) Then
       Close ( unit = file_lu )
    Endif

  Write( errMessage, '( "fast model version compatibility ",i2 )' )coef % fmv_model_ver
  Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
  Endif

    If(aerosl)then
     If (imyproc == iioproc ) then
     file_toclose = .False.
     file_binary  = .False.

     If ( .Not. Present (file_id_scatt_ir) ) Then
        file_lu = 0
     Else
        file_lu = file_id_scatt_ir
     Endif

     ! 2 Beginning of coefficient opening sequence for aerosols file
     !---------------------------------------------

     ! test arguments instrument and file_id to decide whether to open
     ! the file or not.
     If ( Present (instrument ) ) Then

        ! Binary filename
        Call rttov_coeffname ( errorstatus, instrument, coeffname,aerosl=.True., lbinary = .True.  )
        If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif

        ! test existence of binary file
        Inquire( FILE = coeffname, EXIST = existence )
        If ( existence ) Then
           Write( errMessage, '( "open binary coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open binary file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu, lbinary = .True. )
           If ( errorstatus /= errorstatus_success ) Then
              ! Binary open fails, try ASCII access
              ! ASCII filename
              Call rttov_coeffname ( errorstatus, instrument, coeffname,aerosl=.True. )
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
              ! Open ASCII file
              Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
           Endif
        Else
           ! Try to open ASCII format

           ! ASCII filename
           Call rttov_coeffname ( errorstatus,instrument, coeffname ,aerosl=.True.)
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif
           Write( errMessage, '( "open ASCII coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open ASCII file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif

        End If
        file_toclose = .True.

     Else
        ! instrument argument missing
        If ( .Not. Present (file_id) ) Then
           ! file_id argument missing
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "instrument and file_id missing arguments." )' )
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif
     Endif

     ! Find out if the file is ascii or binary
     ! The inquire should work even if the file was opened externally
     INQUIRE(file_lu,FORM=file_form)
     IF ( file_form == 'FORMATTED' ) THEN
       file_binary = .FALSE.
     ELSEIF ( file_form == 'UNFORMATTED' ) THEN
       file_binary = .TRUE.
     ELSE
       errorstatus = errorstatus_fatal
       Write( errMessage, '(a)' ) 'Unknown file format: '//file_form
       CALL Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       RETURN
     ENDIF

     ! End of coefficient opening sequence
     !-------------------------------------

    endif

  If (imyproc == iioproc ) then
    ! 3 Read binary file
    !-------------------
    If( file_binary ) Then
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &! inout
                 & file_lu,       &! in
                 & aerosl=.true. ,&! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &! inout
                 & file_lu,       &! in 
                 & aerosl=.true. ) ! in
       Endif

    ! 4 If no Binary file then read ASCII file
    !-----------------------------------------
    Else
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu,       &! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu       ) ! in 
       Endif

    Endif

    If( errorstatus /= errorstatus_success ) then
       ! Do not add any fatal/warning messages
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       Return
    End If

    If( file_toclose ) Then
       Close ( unit = file_lu )
    Endif

  Write( errMessage, '( "fast model version compatibility ",i2 )' )coef % fmv_model_ver
  Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
  Endif

endif

    If(clouds)then
     If (imyproc == iioproc ) then
     file_toclose = .False.
     file_binary  = .False.

     If ( .Not. Present (file_id_optp) ) Then
        file_lu = 0
     Else
        file_lu = file_id_optp
     Endif

     ! 3 Beginning of coefficient opening sequence for water clouds file
     !---------------------------------------------

     ! test arguments instrument and file_id to decide whether to open
     ! the file or not.
     If ( Present (instrument ) ) Then

        ! Binary filename
        Call rttov_coeffname ( errorstatus, instrument, coeffname,clouds=.True., lbinary = .True.  )  !
        If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif


        ! test existence of binary file
        Inquire( FILE = coeffname, EXIST = existence )
        If ( existence ) Then
           Write( errMessage, '( "open binary coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open binary file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu, lbinary = .True. )
           If ( errorstatus /= errorstatus_success ) Then
              ! Binary open fails, try ASCII access
              ! ASCII filename
              Call rttov_coeffname ( errorstatus, instrument, coeffname,clouds=.True. ) !
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
              ! Open ASCII file
              Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
              If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
                 Return
              Endif
           Endif
        Else

           ! Try to open ASCII format
           ! ASCII filename
           Call rttov_coeffname ( errorstatus,instrument,coeffname,clouds=.True. ) !
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif
           Write( errMessage, '( "open ASCII coefficient file ",a )' )&
            & Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open ASCII file
           Call rttov_opencoeff ( errorstatus, coeffname, file_lu)
           If ( errorstatus /= errorstatus_success ) Then
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
              Return
           Endif

        End If
        file_toclose = .True.

     Else
        ! instrument argument missing
        If ( .Not. Present (file_id) ) Then
           ! file_id argument missing
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "instrument and file_id missing arguments." )' )
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
           Return
        Endif
     Endif

     ! Find out if the file is ascii or binary
     ! The inquire should work even if the file was opened externally
     INQUIRE(file_lu,FORM=file_form)
     IF ( file_form == 'FORMATTED' ) THEN
       file_binary = .FALSE.
     ELSEIF ( file_form == 'UNFORMATTED' ) THEN
       file_binary = .TRUE.
     ELSE
       errorstatus = errorstatus_fatal
       Write( errMessage, '(a)' ) 'Unknown file format: '//file_form
       CALL Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       RETURN
     ENDIF

     ! End of coefficient opening sequence
     !-------------------------------------

    endif

  If (imyproc == iioproc ) then
    ! 3 Read binary file
    !-------------------
    If( file_binary ) Then
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &! inout
                 & file_lu,       &! in
                 & clouds=.true., &! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_binary  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &! inout
                 & file_lu,       &! in 
                 & clouds=.true.  )! in
       Endif

    ! 4 If no Binary file then read ASCII file
    !-----------------------------------------
    Else
       If( Present ( channels ) ) Then
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu,       &! in
                 & channels = channels ) ! in Optional 
       Else
          Call rttov_readcoeffs_ascii  (&
                 & errorstatus,   &! out
                 & coef,          &! inout
                 & coef_scatt_ir, &! inout
                 & optp,          &
                 & file_lu       ) ! in 
       Endif

    Endif

    If( errorstatus /= errorstatus_success ) then
       ! Do not add any fatal/warning messages
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)
       Return
    End If

    If( file_toclose ) Then
       Close ( unit = file_lu )
    Endif

  Write( errMessage, '( "fast model version compatibility ",i2 )' )coef % fmv_model_ver
  Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
  Endif

endif
IF (LHOOK) CALL DR_HOOK('RTTOV_READCOEFFS',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_readcoeffs
