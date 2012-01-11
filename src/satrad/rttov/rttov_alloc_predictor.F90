!
Subroutine rttov_alloc_predictor (errorstatus,npredictors,predictors, &
  & coef,asw,addsolar,init,blob)
  ! Description:
  ! allocation/deallocation of a profile structure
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
  !    Copyright 2007, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       01/12/2002  New F90 code 
  !  1.1       11/10/2007  Add addclouds, addaerosl, init logicals
  !                        nullify unused pointers P.Marguinaud
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only :       &
        & rttov_coef ,          &
        & predictors_Type,       &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: npredictors
  Type( predictors_Type ), Intent (inout)     :: predictors
  Type( rttov_coef ), Intent (in) :: coef
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in) :: addsolar( npredictors )
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob

!INTF

#include "rttov_errorreport.h"


  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 100
  Integer(Kind=jpim)            :: alloc_status(n_ios)
  Integer(Kind=jpim)            :: ios
  Integer(Kind=jpim)            :: j
  Character (len=80) :: errMessage
  Character (len=22) :: NameOfRoutine = 'rttov_alloc_predictor'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  Logical :: init1, addsolar1
  Integer(Kind=jpim) :: nlevels, nvars, ivars, fact

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PREDICTOR',0_jpim,ZHOOK_HANDLE)

  init1 = .false.
  If( Present( init ) ) init1 = init
  addsolar1 = any( addsolar )           ! could be optimized

  If( .not. Present( blob ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "blob argument is mandatory")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PREDICTOR',1_jpim,ZHOOK_HANDLE)
    Return
  EndIf
  
  nlevels = coef%nlevels

  alloc_status(:) = 0
  errorstatus = errorstatus_success
  !  Allocate section


  If( asw .eq. 1 ) Then
    Nullify( predictors % mixedgas        )       
    Nullify( predictors % watervapour     )    
    Nullify( predictors % ozone           )          
    Nullify( predictors % wvcont          )         
    Nullify( predictors % co2             )            
    Nullify( predictors % n2o             )            
    Nullify( predictors % co              )             
    Nullify( predictors % ch4             )            
    Nullify( predictors % clw             )              
    Nullify( predictors % mixedgas_sun    )   
    Nullify( predictors % watervapour_sun )
    Nullify( predictors % ozone_sun       )      
    Nullify( predictors % wvcont_sun      )     
    Nullify( predictors % co2_sun         )        
    Nullify( predictors % n2o_sun         )        
    Nullify( predictors % co_sun          )         
    Nullify( predictors % ch4_sun         ) 

           
    predictors % nlevels  = coef % nlevels
    predictors % nmixed   = coef % nmixed
    predictors % nwater   = coef % nwater
    predictors % nozone   = coef % nozone
    predictors % nwvcont  = coef % nwvcont
    predictors % nco2     = coef % nco2
    predictors % nn2o     = coef % nn2o
    predictors % nco      = coef % nco
    predictors % nch4     = coef % nch4
    predictors % ncloud   = 0 
  EndIf


  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then
  
#include "nullify_blob.h"
    
    Allocate( blob%predictors_mixed( coef%nmixed, nlevels, npredictors ), stat = alloc_status(1) )
    Allocate( blob%predictors_water( coef%nwater, nlevels, npredictors ), stat = alloc_status(2) )
    Allocate( blob%predictors_clw( nlevels, npredictors ), stat = alloc_status(3) )
    If( coef%nozone > 0 ) Then
    Allocate( blob%predictors_ozone( coef%nozone, nlevels, npredictors ), stat = alloc_status(4) )
    Endif
    If( coef%nwvcont > 0 ) Then
    Allocate( blob%predictors_wvcont( coef%nwvcont, nlevels, npredictors ), stat = alloc_status(5) )
    Endif
    If( coef%nco2 > 0 ) Then
    Allocate( blob%predictors_co2( coef%nco2, nlevels, npredictors ), stat = alloc_status(6) )
    Endif
    If( coef%nn2o > 0 ) Then
    Allocate( blob%predictors_n2o( coef%nn2o, nlevels, npredictors ), stat = alloc_status(7) )
    Endif
    If( coef%nco > 0 ) Then
    Allocate( blob%predictors_co( coef%nco, nlevels, npredictors ), stat = alloc_status(8) )
    Endif
    If( coef%nch4 > 0 ) Then
    Allocate( blob%predictors_ch4( coef%nch4, nlevels, npredictors ), stat = alloc_status(9) )
    Endif

    If(addsolar1)then
       Allocate( blob%predictors_mixed_sun( coef%nmixed, nlevels, npredictors ), stat = alloc_status(10) )
       Allocate( blob%predictors_water_sun( coef%nwater, nlevels, npredictors ), stat = alloc_status(11) )
       If( coef%nozone > 0 ) Then
          Allocate( blob%predictors_ozone_sun( coef%nozone, nlevels, npredictors ), stat = alloc_status(12) )
       Endif
       If( coef%nwvcont > 0 ) Then
          Allocate( blob%predictors_wvcont_sun( coef%nwvcont, nlevels, npredictors ), stat = alloc_status(13) )
       Endif
       If( coef%nco2 > 0 ) Then
          Allocate( blob%predictors_co2_sun( coef%nco2, nlevels, npredictors ), stat = alloc_status(14) )
       Endif
       If( coef%nn2o > 0 ) Then
          Allocate( blob%predictors_n2o_sun( coef%nn2o, nlevels, npredictors ), stat = alloc_status(15) )
       Endif
       If( coef%nco > 0 ) Then
          Allocate( blob%predictors_co_sun( coef%nco, nlevels, npredictors ), stat = alloc_status(16) )
       Endif
       If( coef%nch4 > 0 ) Then
          Allocate( blob%predictors_ch4_sun( coef%nch4, nlevels, npredictors ), stat = alloc_status(17) )
       Endif
    Endif


    
    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PREDICTOR',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
    
    predictors % mixedgas           => blob%predictors_mixed( :, :, : )
    predictors % watervapour        => blob%predictors_water( :, :, : ) 
    predictors % clw                => blob%predictors_clw( :, : ) 
    If( coef%nozone > 0 ) Then
      predictors % ozone            => blob%predictors_ozone( :, :, : )
    EndIf
    If( coef%nwvcont > 0 ) Then
      predictors % wvcont           => blob%predictors_wvcont( :, :, : )
    EndIf
    If( coef%nco2 > 0 ) Then
      predictors % co2              => blob%predictors_co2( :, :, : )
    EndIf
    If( coef%nn2o > 0 ) Then
      predictors % n2o              => blob%predictors_n2o( :, :, : )
    EndIf
    If( coef%nco > 0 ) Then
      predictors % co               => blob%predictors_co( :, :, : )
    EndIf
    If( coef%nch4 > 0 ) Then
      predictors % ch4              => blob%predictors_ch4( :, :, : )
    EndIf

    If( addsolar1 ) Then

       predictors % mixedgas_sun       => blob%predictors_mixed_sun( :, :, : )
       predictors % watervapour_sun    => blob%predictors_water_sun( :, :, : )
       If( coef%nozone > 0 ) Then
         predictors % ozone_sun        => blob%predictors_ozone_sun( :, :, : )
       EndIf
       If( coef%nwvcont > 0 ) Then
         predictors % wvcont_sun       => blob%predictors_wvcont_sun( :, :, : )
       EndIf
       If( coef%nco2 > 0 ) Then
         predictors % co2_sun          => blob%predictors_co2_sun( :, :, : )
       EndIf
       If( coef%nn2o > 0 ) Then
         predictors % n2o_sun          => blob%predictors_n2o_sun( :, :, : )
       EndIf
       If( coef%nco > 0 ) Then
         predictors % co_sun           => blob%predictors_co_sun( :, :, : )
       EndIf
       If( coef%nch4 > 0 ) Then
         predictors % ch4_sun          => blob%predictors_ch4_sun( :, :, : )
       EndIf

    EndIf
    
  EndIf 
   
  If( Present( blob ) .and. ( asw .eq. 0 ) ) Then
   
    
#include "deallocate_blob.h"    
#include "nullify_blob.h"

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PREDICTOR',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
    
    
  EndIf
  
  
  
 


  If( init1 .and. ( asw .eq. 1 ) ) Then
    If( Associated( predictors % mixedgas ) ) &
      predictors % mixedgas        = 0._jprb
    If( Associated( predictors % watervapour ) ) &
      predictors % watervapour     = 0._jprb
    If( Associated( predictors % ozone ) ) &
      predictors % ozone           = 0._jprb
    If( Associated( predictors % wvcont ) ) &
      predictors % wvcont          = 0._jprb
    If( Associated( predictors % co2 ) ) &
      predictors % co2             = 0._jprb
    If( Associated( predictors % n2o ) ) &
      predictors % n2o             = 0._jprb
    If( Associated( predictors % co ) ) &
      predictors % co              = 0._jprb
    If( Associated( predictors % ch4 ) ) &
      predictors % ch4             = 0._jprb
    If( Associated( predictors % clw ) ) &
      predictors % clw             = 0._jprb
    If( Associated( predictors % mixedgas_sun ) ) &
      predictors % mixedgas_sun    = 0._jprb
    If( Associated( predictors % watervapour_sun ) ) &
      predictors % watervapour_sun = 0._jprb
    If( Associated( predictors % ozone_sun ) ) &
      predictors % ozone_sun       = 0._jprb
    If( Associated( predictors % wvcont_sun ) ) &
      predictors % wvcont_sun      = 0._jprb
    If( Associated( predictors % co2_sun ) ) &
      predictors % co2_sun         = 0._jprb
    If( Associated( predictors % n2o_sun ) ) &
      predictors % n2o_sun         = 0._jprb
    If( Associated( predictors % co_sun ) ) &
      predictors % co_sun          = 0._jprb
    If( Associated( predictors % ch4_sun ) ) &
      predictors % ch4_sun         = 0._jprb
  EndIf

  If( asw .eq. 0 ) Then 
    Nullify( predictors % mixedgas        )       
    Nullify( predictors % watervapour     )    
    Nullify( predictors % ozone           )          
    Nullify( predictors % wvcont          )         
    Nullify( predictors % co2             )            
    Nullify( predictors % n2o             )            
    Nullify( predictors % co              )             
    Nullify( predictors % ch4             )            
    Nullify( predictors % clw             )              
    Nullify( predictors % mixedgas_sun    )   
    Nullify( predictors % watervapour_sun )
    Nullify( predictors % ozone_sun       )      
    Nullify( predictors % wvcont_sun      )     
    Nullify( predictors % co2_sun         )        
    Nullify( predictors % n2o_sun         )        
    Nullify( predictors % co_sun          )         
    Nullify( predictors % ch4_sun         )        
  EndIf
 
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PREDICTOR',1_jpim,ZHOOK_HANDLE)

  Return

End Subroutine rttov_alloc_predictor
