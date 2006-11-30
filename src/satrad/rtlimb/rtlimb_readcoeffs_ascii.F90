!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_readcoeffs_ascii  (&
     & errorstatus,  & ! out
     & coef,         & ! inout
     & file_lu,      & ! in
     & channels      ) ! in Optional
  ! Description:
  !
  ! Read an ASCII coefficient file and fills coeff structure 
  !   arrays according to the optional list of channels. 
  !
  ! The user can provide an optional list of channels in "channels" argument 
  !  array to reduce the output coefficient structure to this list. This
  ! can be important for reducing the memory allocation required when running
  ! with advanced IR sounders (e.g. AIRS or IASI). If the user 
  !  wants all channels the "channels" argument shall not be present.
  !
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
  !
  ! Method:
  !
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    04/11/2003  Original, adapted from rttov_readcoeffs_ascii (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rtlimb_const, Only :  &
       version_compatible_min  ,&
       version_compatible_max  ,&
       sensor_id_hi        ,&
       sensor_id_mw        ,&
       sensor_id_ir        ,&
       errorstatus_success ,&
       errorstatus_info    ,&
       errorstatus_fatal   ,&
       gas_id_mixed        ,&
       gas_id_watervapour  ,&
       gas_id_ozone        ,&
       gas_id_wvcont       ,&
       gas_id_co2          ,&
       gas_id_n2o          ,&
       gas_id_co           ,&
       gas_id_ch4          ,&
       platform_name       ,&
       inst_name           ,&
       sensor_name         ,& 
       ngases_max          ,&
       gas_name            ,& 
       gas_unit_specconc   ,&
       gas_unit_ppmv

  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_opencoeff.h"
#include "rtlimb_errorreport.h"
#include "rtlimb_skipcommentline.h"
#include "rtlimb_deletecomment.h"
#include "rtlimb_findnextsection.h"
#include "rtlimb_cmpuc.h"

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in)           :: file_lu      ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: channels(:)  ! list of channels to extract

  ! scalar arguments with intent(inout):
  Type( rtlimb_coef ), Intent (inout) :: coef   ! coefficients 

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code 

  ! Local Scalars:
  Logical                         :: for_output
  Logical                         :: all_channels
  Integer(Kind=jpim)              :: file_lu_coef
  Integer(Kind=jpim)              :: file_channels
  Integer(Kind=jpim)              :: file_schannels
  Integer(Kind=jpim), Allocatable :: schannels(:)
  Integer(Kind=jpim)              :: io_status
  Integer(Kind=jpim)              :: alloc_status(10)
  Integer(Kind=jpim)              :: i,j,k,l,n
  Integer(Kind=jpim) :: index
  Real(Kind=jprb) :: p, z, pth

  ! pointers for generic inputs
  Integer(Kind=jpim)          :: nvalues
  Real(Kind=jprb),    Pointer :: values0(:)
  Real(Kind=jprb),    Pointer :: values1(:)
  Real(Kind=jprb),    Pointer :: values2(:)
  Real(Kind=jprb),    Pointer :: values3(:)
  Real(Kind=jprb),    Pointer :: values4(:)
  Real(Kind=jprb),    Pointer :: values01(:,:)
  Integer(Kind=jpim), Pointer :: ivalues0(:)
  Integer(Kind=jpim), Pointer :: ivalues1(:)
  Integer(Kind=jpim), Pointer :: ivalues01(:,:)
  Real(Kind=jprb),    Pointer :: coeffsarray(:,:,:)

  Character(len=16)  :: input_string
  Character(len=32)  :: gas_Type
  Character(len=21)  :: section
  Character (len=80) :: errMessage
  Character (len=22) :: NameOfRoutine = 'rtlimb_readcoeff_ascii'

  Real(Kind=jprb)    :: zhook_handle

  !- End of header --------------------------------------------------------

  ! 0 Initialise variables
  !---------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',0,zhook_handle)
  errorstatus     = errorstatus_success
  alloc_status(:) = 0

  ! test presence of channels argument
  If( Present ( channels ) ) Then
     all_channels = .False.
  Else
     all_channels = .True.
  Endif


  !read the file
  readfile: Do
     Call rtlimb_findnextsection( file_lu, io_status, section )
     If ( io_status < 0 ) Exit !end-of-file

     ! error message if any problem when reading
     errMessage = 'io status while reading section '//section

     Select Case( Trim(section) )


     Case( 'IDENTIFICATION' )
        ! Identification section
        ! 6 lines 
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Read( file_lu, *, iostat = io_status )&
             & coef % id_platform,&
             & coef % id_sat,&
             & coef % id_inst
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Read( file_lu, *, iostat = io_status ) coef % id_Common_name
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Read( file_lu, *, iostat = io_status ) input_string
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif
        Select Case (input_string)
        Case (sensor_name(sensor_id_ir))
           coef % id_sensor = sensor_id_ir   ! Infrared
        Case (sensor_name(sensor_id_mw))
           coef % id_sensor = sensor_id_mw   ! Micro Wave
        Case (sensor_name(sensor_id_hi))
           coef % id_sensor = sensor_id_hi   ! High resolution	
        Case default
           coef % id_sensor = sensor_id_ir
        End Select

        Read( file_lu, *, iostat = io_status ) coef % id_comp_lvl
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif
        ! Error if the compatibility version of the coefficient file
        ! is not in the range defined by the constant module
        If(    coef % id_comp_lvl < version_compatible_min .Or.&
             & coef % id_comp_lvl > version_compatible_max ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage,&
                & '( "Version of coefficient file is incompatible with RTLIMB library")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Read( file_lu, *, iostat = io_status ) coef % id_creation
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Read( file_lu, *, iostat = io_status ) coef % id_creation_date
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

     Case ('LINE-BY-LINE')

     Case ('FAST_MODEL_VARIABLES')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! fast model variables definition
        Read( file_lu, *, iostat = io_status ) coef % fmv_model_def
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! number of channels stored
        Read( file_lu, *, iostat = io_status ) coef % fmv_chn
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        If ( coef % id_comp_lvl > 1 ) Then
          Read(file_lu,*,iostat=io_status) coef % fmv_nobs
          Read(file_lu,*,iostat=io_status) coef % fmv_max_nsc
        Else
          coef % fmv_nobs    = coef % fmv_chn
          coef % fmv_max_nsc = 1
        End If

        ! Take care of the user list of channels
        ! file_channels store the number of channels in the file
        ! coef % fmv_chn is the number of channels that the user requests
        file_schannels = coef % fmv_chn
        file_channels  = coef % fmv_nobs
        If( .Not. all_channels ) Then
           coef % fmv_nobs = Size( channels )
           coef % fmv_chn  = coef % fmv_nobs   ! This may be overwritten later
        Endif

        ! number of gases in file 
        Read( file_lu, *, iostat = io_status ) coef % fmv_gas
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! allocate arrays of FAST_MODEL_VARIABLES section
        Allocate ( coef % fmv_gas_id ( coef % fmv_gas ), stat=alloc_status(1))
        Allocate ( coef % fmv_gas_pos( coef % fmv_gas ), stat=alloc_status(2))
        Allocate ( coef % fmv_var ( coef % fmv_gas ), stat=alloc_status(3))
        Allocate ( coef % fmv_lvl ( coef % fmv_gas ), stat=alloc_status(4))
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of fmv coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        index = 0
        Do n = 1, coef % fmv_gas
           ! gas id. number i gas_id list (fmv_gas)
           Read(file_lu,'(a)',iostat=io_status) gas_Type
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif
           Call Rtlimb_deletecomment(gas_Type)

           Do i = 1, ngases_max
              If ( rtlimb_cmpuc( gas_Type , gas_name(i) ) ) Then
                 index = index + 1
                 coef % fmv_gas_id(index) = i
                 Exit
              End If
           End Do
           If ( index == 0 ) Write(*,'(a)') &
                'Error: gas type ' // Trim(gas_Type) // ' not recognised'
           ! store also the indice of this gas in the 
           ! identification list
           ! so fmv_gas_pos(1) will give position of MxG in the file
           coef % fmv_gas_pos(coef % fmv_gas_id(index)) = index

           ! number of variables/predictors by gaz
           ! number of levels(pres/absorber) by gaz (fmv_gas
           Read(file_lu,* ,iostat=io_status)&
                & coef % fmv_var(index), coef % fmv_lvl(index) 
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           ! Transfer information to some "classical" variables 
           ! with more common names
           ! Note that the number of levels is taken from the Mixed Gases line
           Select Case( coef % fmv_gas_id(index) )
           Case( gas_id_mixed )
              coef % nmixed  = coef % fmv_var(index)
              coef % nlevels = coef % fmv_lvl(index)
           Case( gas_id_watervapour )
              coef % nwater  = coef % fmv_var(index)
           Case( gas_id_ozone )
              coef % nozone  = coef % fmv_var(index)
           Case( gas_id_wvcont )
              coef % nwvcont  = coef % fmv_var(index)
           Case( gas_id_co2 )
              coef % nco2  = coef % fmv_var(index)
           Case( gas_id_n2o )
              coef % nn2o  = coef % fmv_var(index)
           Case( gas_id_co )
              coef % nco  = coef % fmv_var(index)
           Case( gas_id_ch4 )
              coef % nch4  = coef % fmv_var(index)
           End Select
        End Do

        ! Initialise the gaz units arary with defaults values 
        ! (specific concetration kg/kg)
        Allocate ( coef % gaz_units  ( coef % fmv_gas ), stat=alloc_status(1) )
        If( Any(alloc_status /= 0) ) Then
           Write( errMessage, '( "allocation of gaz units coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If
        coef % gaz_units( : ) = gas_unit_specconc

     Case ('FILTER_FUNCTIONS')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! Read sub-channel info if version > 1. This is to allow the use
        ! of two parameterisations for different sidebands (for MLS)
        If ( coef % id_comp_lvl > 1 ) Then
           Allocate ( coef % ff_nsc(coef%fmv_nobs), stat=alloc_status(1) )
           Allocate ( coef % ff_isc(coef%fmv_max_nsc, coef%fmv_nobs), stat=alloc_status(2) )
           Allocate ( coef % ff_wsc(coef%fmv_max_nsc, coef%fmv_nobs), stat=alloc_status(3) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "allocation of ff subchan arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If

           If( all_channels ) Then         
              Read(file_lu,*,iostat=io_status) coef%ff_nsc(:)
              Do i = 1, coef%fmv_nobs
                 Read(file_lu,*,iostat=io_status)     &
                    coef%ff_isc(1:coef%ff_nsc(i),i)
                 Read(file_lu,*,iostat=io_status)     &
                    coef%ff_wsc(1:coef%ff_nsc(i),i)
              End Do
           Else
              Allocate ( ivalues0( file_channels ), stat=alloc_status(1) )
              Allocate ( ivalues01( coef%fmv_max_nsc, file_channels ), stat=alloc_status(2) )
              Allocate ( values01( coef%fmv_max_nsc, file_channels ), stat=alloc_status(3) )

              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of ff sub arrays1")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              Read(file_lu,*,iostat=io_status) ivalues0(:)
              Do i = 1, file_channels
                 Read(file_lu,*,iostat=io_status)     &
                    ivalues01(1:ivalues0(i),i)
                  Read(file_lu,*,iostat=io_status)     &
                   values01(1:ivalues0(i),i)
              End Do

              coef % fmv_chn = Sum( ivalues0 ( channels ) )
              Allocate ( schannels( coef % fmv_chn ), stat=alloc_status(1) )

              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of sub channel array")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If

              k = 1
              Do i = 1, coef%fmv_nobs
                 coef%ff_nsc(i) = ivalues0( channels( i ) )
                 Do j = 1, coef%ff_nsc(i)
                    coef%ff_isc(1:coef%ff_nsc(i),i) = k 
                    schannels( k ) = ivalues01(j, channels( i ) )
                    k = k + 1
                 End Do
                 coef%ff_wsc(1:coef%ff_nsc(i),i) =    &
                     values01(1:coef%ff_nsc(i), channels( i ) )
              End Do
              Deallocate ( ivalues0, stat=alloc_status(1) )
              Deallocate ( ivalues01, stat=alloc_status(2) )
              Deallocate (  values01, stat=alloc_status(3) )

              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "deallocation of ff coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If

           End If
        Else
           Allocate ( coef % ff_nsc(coef%fmv_nobs), stat=alloc_status(1) )
           Allocate ( coef % ff_isc(coef%fmv_max_nsc, coef%fmv_nobs), stat=alloc_status(2) )
           Allocate ( coef % ff_wsc(coef%fmv_max_nsc, coef%fmv_nobs), stat=alloc_status(3) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "allocation of ff subchan arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
           coef%ff_nsc(:) = 1
           Do i = 1, coef%fmv_nobs
              coef%ff_isc(1,i) = i
              coef%ff_wsc(1,i) = 1.0_jprb
           End Do
           If( .Not. all_channels ) Then    
              Allocate ( schannels( coef % fmv_chn ), stat=alloc_status(1) )
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of ff sub arrays3")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              schannels = channels
           End If
        End If

        !allocate FILTER_FUNCTIONS section  array size is fmv_chn
        Allocate ( coef % ff_ori_chn( coef % fmv_chn ), stat=alloc_status(1) )
        Allocate ( coef % ff_val_chn( coef % fmv_chn ), stat=alloc_status(2) )
        Allocate ( coef % ff_cwn( coef % fmv_chn ), stat=alloc_status(3) )
        Allocate ( coef % ff_bco( coef % fmv_chn ), stat=alloc_status(4) )
        Allocate ( coef % ff_bcs( coef % fmv_chn ), stat=alloc_status(5) )
        Allocate ( coef % ff_gam( coef % fmv_chn ), stat=alloc_status(6) )
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of ff coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If


        If ( all_channels ) Then
           Do i = 1, coef % fmv_chn
              Read( file_lu, *, iostat = io_status )&
                   & coef % ff_ori_chn(i), &
                   & coef % ff_val_chn(i), &
                   & coef % ff_cwn(i),     &
                   & coef % ff_bco(i),     &
                   & coef % ff_bcs(i),     &
                   & coef % ff_gam(i)
              If(io_status /= 0) Then
                 errorstatus = errorstatus_fatal
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
           End Do
        Else
           Allocate ( ivalues0( file_schannels ), stat=alloc_status(1) )
           Allocate ( ivalues1( file_schannels ), stat=alloc_status(2) )
           Allocate (  values0( file_schannels ), stat=alloc_status(3) )
           Allocate (  values1( file_schannels ), stat=alloc_status(4) )
           Allocate (  values2( file_schannels ), stat=alloc_status(5) )
           Allocate (  values3( file_schannels ), stat=alloc_status(6) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "allocation of ff coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
           Do i = 1, file_schannels
              Read( file_lu, *, iostat = io_status )&
                   & ivalues0(i),&
                   & ivalues1(i),&
                   & values0(i) ,&
                   & values1(i) ,&
                   & values2(i) ,&
                   & values3(i)
              If(io_status /= 0) Then
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
           End Do
           coef % ff_ori_chn(:) = ivalues0 ( schannels(:) )
           coef % ff_val_chn(:) = ivalues1 ( schannels(:) )
           coef % ff_cwn(:)     =  values0 ( schannels(:) )
           coef % ff_bco(:)     =  values1 ( schannels(:) )
           coef % ff_bcs(:)     =  values2 ( schannels(:) )
           coef % ff_gam(:)     =  values3 ( schannels(:) )
           Deallocate ( ivalues0, stat=alloc_status(1) )
           Deallocate ( ivalues1, stat=alloc_status(2) )
           Deallocate (  values0, stat=alloc_status(3) )
           Deallocate (  values1, stat=alloc_status(4) )
           Deallocate (  values2, stat=alloc_status(5) )
           Deallocate (  values3, stat=alloc_status(6) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "deallocation of ff coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
        Endif

     Case ('FUNDAMENTAL_CONSTANTS')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! speed of light (cm/s)
        Read(file_lu,*,iostat=io_status) coef % fc_speedl
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! first radiation constant (mW/(m2*sr*cm-4))
        ! second radiation constant (cm*K)
        Read(file_lu,*,iostat=io_status) coef % fc_planck_c1, coef % fc_planck_c2
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! satellite nominal altitude (km)
        Read(file_lu,*,iostat=io_status) coef % fc_sat_height
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

     Case ('FASTEM')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! fastem version number
        Read(file_lu,*,iostat=io_status) coef % fastem_ver
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! number of coefficients
        Read(file_lu,*,iostat=io_status) coef % fastem_coef_nb
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif


        Allocate ( coef % fastem_coef  ( coef % fastem_coef_nb ), stat=alloc_status(1) ) 
        Allocate ( coef % fastem_polar ( coef % fmv_chn ), stat=alloc_status(2) ) 
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of fastem coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        ! coefficients (fastem_coef_nb)
        Read(file_lu,*,iostat=io_status) (coef % fastem_coef(i), i= 1, coef % fastem_coef_nb)
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! polarisation of each channel
        If( all_channels ) Then
           Read(file_lu,*,iostat=io_status) (coef % fastem_polar(i), i= 1, coef % fmv_chn)
        Else
           Allocate ( ivalues0( file_schannels ), stat=alloc_status(1) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "allocation of fastem coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
           Read(file_lu,*,iostat=io_status) ( ivalues0(i), i= 1, file_schannels)
           coef % fastem_polar(:) = ivalues0( schannels (:) )
           Deallocate ( ivalues0, stat=alloc_status(1) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "deallocation of fastem coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
        Endif
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif


        !-------------------------------------------------------
     Case ('SSIREM')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! version number
        Read(file_lu,*,iostat=io_status) coef % ssirem_ver
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Allocate ( coef % ssirem_chn ( coef % fmv_chn ), stat=alloc_status(1) ) 
        Allocate ( coef % ssirem_a0  ( coef % fmv_chn ), stat=alloc_status(2) ) 
        Allocate ( coef % ssirem_a1  ( coef % fmv_chn ), stat=alloc_status(3) ) 
        Allocate ( coef % ssirem_a2  ( coef % fmv_chn ), stat=alloc_status(4) ) 
        Allocate ( coef % ssirem_xzn1( coef % fmv_chn ), stat=alloc_status(5) ) 
        Allocate ( coef % ssirem_xzn2( coef % fmv_chn ), stat=alloc_status(6) ) 
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of ssirem coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        If( all_channels ) Then
           Do i = 1, coef % fmv_chn

              ! original chan number
              ! constant coef 
              ! first order coef
              ! second order coef
              ! 1st exponent on zenith angle
              ! 2nd exponent on zenith angle
              Read(file_lu,*,iostat=io_status)&
                   & coef % ssirem_chn(i), &
                   & coef % ssirem_a0(i),  &
                   & coef % ssirem_a1(i),  &
                   & coef % ssirem_a2(i),  &
                   & coef % ssirem_xzn1(i),&
                   & coef % ssirem_xzn2(i)
              If(io_status /= 0) Then
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif

           End Do
        Else
           Allocate ( ivalues0( file_schannels ), stat=alloc_status(1) )
           Allocate (  values0( file_schannels ), stat=alloc_status(2) )
           Allocate (  values1( file_schannels ), stat=alloc_status(3) )
           Allocate (  values2( file_schannels ), stat=alloc_status(4) )
           Allocate (  values3( file_schannels ), stat=alloc_status(5) )
           Allocate (  values4( file_schannels ), stat=alloc_status(6) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "allocation of ssirem coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
           Do i = 1, file_schannels
              Read( file_lu, *, iostat = io_status )&
                   & ivalues0(i),&
                   & values0(i) ,&
                   & values1(i) ,&
                   & values2(i) ,&
                   & values3(i) ,&
                   & values4(i)
              If(io_status /= 0) Then
                 errorstatus = errorstatus_fatal
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
           End Do
           coef % ssirem_chn(:)    = ivalues0 ( schannels(:) )
           coef % ssirem_a0(:)     =  values0 ( schannels(:) )
           coef % ssirem_a1(:)     =  values1 ( schannels(:) )
           coef % ssirem_a2(:)     =  values2 ( schannels(:) )
           coef % ssirem_xzn1(:)   =  values3 ( schannels(:) )
           coef % ssirem_xzn2(:)   =  values4 ( schannels(:) )
           Deallocate ( ivalues0, stat=alloc_status(1) )
           Deallocate (  values0, stat=alloc_status(2) )
           Deallocate (  values1, stat=alloc_status(3) )
           Deallocate (  values2, stat=alloc_status(4) )
           Deallocate (  values3, stat=alloc_status(5) )
           Deallocate (  values4, stat=alloc_status(6) )
           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "deallocation of ssirem coefs arrays")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
        Endif

        !-------------------------------------------------------
     Case ('GAZ_UNITS')
        ! the array has already been allocated and initialised 
        ! to specific concentration (kg/kg)
        !
        ! This section needs one input line per gaz 
        ! in the same order as the gaz list defined inside 
        ! 
        ! This is defining the units used for the sections 
        ! REFERENCE_PROFILE and PROFILE_LIMITS
        !
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Do n = 1, coef % fmv_gas
           Call rtlimb_skipcommentline (file_lu, io_status)
           If(io_status /= 0) Then
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           Read( file_lu, *, iostat=io_status ) coef % gaz_units( n )
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

        End Do

        !-------------------------------------------------------
     Case ('REFERENCE_PROFILE')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Allocate ( coef % ref_prfl_p ( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(1) )
        Allocate ( coef % ref_prfl_t ( coef % fmv_lvl(gas_id_mixed), coef % fmv_gas ), stat=alloc_status(2) )
        Allocate ( coef % ref_prfl_mr( coef % fmv_lvl(gas_id_mixed), coef % fmv_gas ), stat=alloc_status(3) )
        Allocate ( coef % ref_prfl_z( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(4) )
        Allocate ( coef % spthstar( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(5) )
        If( Any(alloc_status /= 0) ) Then
           Write( errMessage, '( "allocation of ref profile coefs arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        Do n = 1, coef % fmv_gas
           Call rtlimb_skipcommentline (file_lu, io_status)
           If(io_status /= 0) Then
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           ! units for reference gaz concentration is 
           ! specified in GAZ_UNITS section (default is specific concentration (kg/kg))
           !
           Do i = 1, coef % nlevels 
              Read( file_lu, *, iostat=io_status ) &
                   & p                            ,&
                   & coef % ref_prfl_t  ( i, n )  ,&
                   & coef % ref_prfl_mr ( i, n )  ,&
                   & z, pth
              If(io_status /= 0) Then
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
              If( coef % fmv_gas_id(n) == gas_id_mixed) Then
                coef % ref_prfl_p( i ) = p
                coef % ref_prfl_z( i ) = z
                coef % spthstar( i ) = pth
              End If
           End Do

        End Do

        !-------------------------------------------------------
     Case ('PROFILE_LIMITS')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        Allocate ( coef % lim_prfl_p( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(1) )
        Allocate ( coef % lim_prfl_tmax( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(2) )
        Allocate ( coef % lim_prfl_tmin( coef % fmv_lvl(gas_id_mixed) ), stat=alloc_status(3) )
        Allocate ( coef % lim_prfl_gmin( coef % fmv_lvl(gas_id_mixed), coef % fmv_gas ), stat=alloc_status(4) )
        Allocate ( coef % lim_prfl_gmax( coef % fmv_lvl(gas_id_mixed), coef % fmv_gas ), stat=alloc_status(5) )
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of profile limits arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        Do l = 1, coef % nlevels
           ! pressure  (hPa)       (levels)
           ! max temperature (K)   (levels)
           ! min temperature (K)   (levels)
           Read(file_lu,*,iostat=io_status)&
                & coef % lim_prfl_p(l), coef % lim_prfl_tmax(l), coef % lim_prfl_tmin(l) 
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif
        End Do

        Do n = 1, coef % fmv_gas
           Call rtlimb_skipcommentline ( file_lu, io_status )
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           Do i = 1, coef % nlevels
              ! max specific concentration (kg/kg) (levels, gases)
              ! min specific concentration (kg/kg) (levels, gases)
              ! or
              ! max volume mixing r (ppmv) (levels, gases)
              ! min volume mixing r (ppmv) (levels, gases)
              ! according to
              ! units specified in GAZ_UNITS section (default is specific concentration (kg/kg))
              Read(file_lu,*,iostat=io_status) &
                   & p , coef % lim_prfl_gmax( i , n ), coef % lim_prfl_gmin( i , n) 
              If(io_status /= 0) Then
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
           End Do

        End Do

        !-------------------------------------------------------
     Case ('TANGENT_LEVELS')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif
        Read( file_lu, *, iostat = io_status ) coef % nftan
        Allocate ( coef % iftan( coef % nftan), stat=alloc_status(1) )
        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of tangent level arrays")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        Do l = 1, coef % nftan
           Read(file_lu,*,iostat=io_status)&
                & coef % iftan(l), p, z
           If(io_status /= 0) Then
              Write( errMessage, '( "Reading tangent levels")' )
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif
        End Do

        !-------------------------------------------------------
     Case ('FOV')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif
        Read( file_lu, *, iostat = io_status ) coef % nfov
        If(io_status /= 0) Then
          Write( errMessage, '( "Reading FOV n")' )
          Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
          errorstatus = errorstatus_fatal
          If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
          Return
        Endif
        Allocate ( coef % fov_z( coef % nfov), stat=alloc_status(1) )
        Allocate ( coef % fov_y( coef % nfov), stat=alloc_status(2) )
        Allocate ( coef % fov_a( coef % nfov - 1), stat=alloc_status(3) )

        If( Any(alloc_status /= 0) ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "allocation of FOV tabulation")' )
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        End If

        Read(file_lu,*,iostat=io_status) coef % fov_z
        If(io_status /= 0) Then
          Write( errMessage, '( "Reading FOV z")' )
          Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
          errorstatus = errorstatus_fatal
          If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
          Return
        Endif

        Read(file_lu,*,iostat=io_status) coef % fov_y
        If(io_status /= 0) Then
          Write( errMessage, '( "Reading FOV y")' )
          Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
          errorstatus = errorstatus_fatal
          If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
          Return
        Endif
        
        Read( file_lu, *, iostat = io_status ) coef % mfov
        If(io_status /= 0) Then
          Write( errMessage, '( "Reading FOV m")' )
          Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
          errorstatus = errorstatus_fatal
          If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
          Return
        Endif

        coef % fov_a = ( coef%fov_y(2:coef%nfov) - coef%fov_y(1:coef%nfov-1) )&
                      /( coef%fov_z(2:coef%nfov) - coef%fov_z(1:coef%nfov-1) )
        coef % fov_int = DOT_PRODUCT( &
                    coef%fov_z(2:coef%nfov) - coef%fov_z(1:coef%nfov-1) ,  &
            0.5_jprb * ( coef%fov_y(2:coef%nfov) + coef%fov_y(1:coef%nfov-1) ))

        !-------------------------------------------------------
     Case ('FAST_COEFFICIENTS','COEF_SUB_FILES')
        Call rtlimb_skipcommentline ( file_lu, io_status )
        If(io_status /= 0) Then
           Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
           If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
           Return
        Endif

        ! If section is COEF_SUB_FILES then coefficients for each gaz is stored
        ! in separate files.
        ! This possibility could be used to store very large coefficient files
        ! (large number of channels or gases)
        ! Section contains 1 line per gaz in the same order as the 
        ! FAST_MODEL_VARIABLES section
        ! line indicates the filename of the coefficient for that gas
        !
        ! No verification is done on the file. 
        ! header lines starting with "!" sign are skipped

        ! loop on gases
        Do n = 1, coef % fmv_gas
           Call rtlimb_skipcommentline ( file_lu, io_status )
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           ! read dummy string of gas name or filename of the sub_coefficient file
           Read( file_lu, *, iostat=io_status ) input_string
           If(io_status /= 0) Then
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           ! Case of Sub coefficient files
           ! Open the file and skip the header
           If( Trim(section) == 'COEF_SUB_FILES') Then
              file_lu_coef = 0
              for_output = .False.
              Call rtlimb_opencoeff (errorstatus, input_string, file_lu_coef,  for_output)
              If ( errorstatus /= 0 ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "Error opening sub_coef file" )' ) 
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
              Call rtlimb_skipcommentline ( file_lu_coef, io_status )
              If(io_status /= 0) Then
                 Write( errMessage, &
                      & '( "I/O error while reading sub_coef file ",i5 )' ) io_status
                 Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
                 errorstatus = errorstatus_fatal
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              Endif
           Else
              file_lu_coef = file_lu
           Endif

           Select Case( coef % fmv_gas_id(n) )

           Case(gas_id_mixed)
              nvalues      = coef % nmixed
              Allocate ( coef % mixedgas ( coef % nlevels, coef % fmv_chn, coef % nmixed), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of MxG coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % mixedgas
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nmixed ), stat= alloc_status(1))
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of MxG coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If

              Endif

           Case(gas_id_watervapour)
              nvalues      = coef % nwater
              Allocate ( coef % watervapour ( coef % nlevels, coef % fmv_chn, coef % nwater), stat= io_status) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of WV coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % watervapour
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nwater ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of WV coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_ozone)
              nvalues      = coef % nozone
              Allocate ( coef % ozone ( coef % nlevels, coef % fmv_chn, coef % nozone), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of O3 coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % ozone
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nozone ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of O3 coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_wvcont)
              nvalues      = coef % nwvcont
              Allocate ( coef % wvcont ( coef % nlevels, coef % fmv_chn, coef % nwvcont), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of WV continuum coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % wvcont
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nwvcont ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of WV continuum coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_co2)
              nvalues      = coef % nco2
              Allocate ( coef % co2 ( coef % nlevels, coef % fmv_chn, coef % nco2), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of CO2 coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % co2
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nco2 ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of CO2 coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_n2o)
              nvalues      = coef % nn2o
              Allocate ( coef % n2o ( coef % nlevels, coef % fmv_chn, coef % nn2o), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of N2O coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % n2o
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nn2o ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of N2O coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_co)
              nvalues      = coef % nco
              Allocate ( coef % co ( coef % nlevels, coef % fmv_chn, coef % nco), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of CO coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % co
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nco ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of CO coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif

           Case(gas_id_ch4)
              nvalues      = coef % nch4
              Allocate ( coef % ch4 ( coef % nlevels, coef % fmv_chn, coef % nch4), stat= alloc_status(1)) 
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "allocation of CH4 coefs arrays")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
              If( all_channels ) Then
                 coeffsarray => coef % ch4
              Else
                 Allocate( coeffsarray( coef % nlevels, file_schannels, coef % nch4 ), stat= alloc_status(1)) 
                 If( Any(alloc_status /= 0) ) Then
                    errorstatus = errorstatus_fatal
                    Write( errMessage, '( "allocation of CH4 coefs arrays")' )
                    Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                    If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                    Return
                 End If
              Endif


           End Select

           Read( file_lu_coef, *, iostat=io_status ) (((coeffsarray(i,j,k), &
                & i = 1, coef % nlevels),&
                & j = 1, file_schannels),&
                & k = 1, nvalues)
           If(io_status /= 0) Then
              errmessage = 'erreur lecture'
              Call Rtlimb_ErrorReport (io_status, errMessage, NameOfRoutine)
              errorstatus = errorstatus_fatal
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           Endif

           If( .Not. all_channels ) Then
              Select Case( coef % fmv_gas_id(n) )

              Case(gas_id_mixed)
                 coef % mixedgas( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_watervapour)
                 coef % watervapour( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_ozone)
                 coef % ozone( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_wvcont)
                 coef % wvcont( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_co2)
                 coef % co2( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_n2o)
                 coef % n2o( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_co)
                 coef % co( : , : , : ) = coeffsarray( : , schannels(:) , : )
              Case(gas_id_ch4)
                 coef % ch4( : , : , : ) = coeffsarray( : , schannels(:) , : )
                 !
              End Select
              Deallocate ( coeffsarray, stat=alloc_status(1) )
              If( Any(alloc_status /= 0) ) Then
                 errorstatus = errorstatus_fatal
                 Write( errMessage, '( "deallocation of intermediate coefs array")' )
                 Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
                 Return
              End If
           Endif

           ! For COEF_SUB_FILES close the intermediate coef file
           If( Trim(section) == 'COEF_SUB_FILES') Then
              Close( unit = file_lu_coef )
           Endif

        End Do


        !-------------------------------------------------------
     Case ('END')
        If( .Not. all_channels ) Then
           Deallocate ( schannels, stat=alloc_status(1) )

           If( Any(alloc_status /= 0) ) Then
              errorstatus = errorstatus_fatal
              Write( errMessage, '( "deallocation of sub channel array")' )
              Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
              Return
           End If
        End If

        If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)
        Return

     Case default

        Cycle readfile

     End Select

  End Do readfile

  If (lhook) Call dr_hook('RTLIMB_READCOEFFS_ASCII',1,zhook_handle)

  Return

End Subroutine rtlimb_readcoeffs_ascii
