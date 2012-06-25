!+ routine to read Mie coeficient file
!
Subroutine rttov_readscattcoeffs  (&
      & errorstatus,   &! out
      & coef_rttov,    &! in
      & coef_scatt,    &! inout
      & kmyproc,       &! my proc
      & knproc,        &! number of processors
      & kioproc,       &! proc for io
      & file_id       ) ! in  

  !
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
  ! Description:
  ! to initialise Mie look-up table
  !
  ! Method:
  !
  ! Current code owner: saf nwp
  !
  ! History:
  ! version   date        comment
  ! -------   ----        -------
  !   1.0    09/2002      RTTOV7 compatible  (ECMWF)
  !   1.1    05/2003      RTTOV7.3 compatible (ECMWF)
  !   1.2    10/2004      Change stop to return (J Cameron)
  !   1.3    10/2004      Make file_id optional in analogy with rttov_readcoeffs (J Cameron)
  !   1.4    11/2007      Merge with IFS version for RTTOV9 (A Geer)  
  !   1.5    03/2010      Stop adding 1 to nhydro (A Geer)
  !   1.6    04/2010      Add binary option (T Wilhelmsson)

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef, &
       & rttov_scatt_coef 
  USE MPL_MODULE, ONLY : MPL_BROADCAST
  Use yomhook   ,Only : lhook, dr_hook

  Use rttov_const, Only :   &
       & rttov_magic_string  ,     rttov_magic_number  ,&
       & inst_name           ,&
       & platform_name       ,&
       & errorstatus_info    ,&
       & errorstatus_success ,&
       & errorstatus_fatal   ,&
       & lensection  

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: knproc   ! Number of processors
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! processor  dedicated for io
  Integer(Kind=jpim), Optional, Intent(in) :: file_id  ! file logical unit number

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus      ! return code

  ! array arguments with intent(in):
  Type( rttov_coef ), Intent (in) :: coef_rttov        ! clear-sky coefficients

  ! array arguments with intent(inout):
  Type( rttov_scatt_coef ), Intent (inout) :: coef_scatt ! coefficients

!INTF

#include "rttov_errorreport.h"
#include "rttov_findnextsection.h"
#include "rttov_skipcommentline.h"
#include "rttov_opencoeff.h"
 
! local variables
  Integer(Kind=jpim)    :: file_lu, io_status, inst, platform, i, j, k
  Logical               :: existence
  Logical               :: file_toclose
  Logical               :: file_open
  Logical               :: file_binary
  Character (len=20)    :: file_form
  Character (len=32)    :: NameOfRoutine = 'rttov_readscattcoeffs' ! name for error message
  Character (len=16)    :: bin_check_string
  Real(Kind=jprb)       :: bin_check_number
  Real(Kind=jprb)       :: bin_check_value
  Real(Kind=jprb)       :: ztemp(7)
  Character (len=132)   :: ErrMessage    ! error message string
  Character (len=256)   :: coeffname     ! file name for coefficient file
  Character (len=lensection) :: section
  Integer(Kind=jpim)    :: ITAG,iioproc,inproc,imyproc
  Real(kind=jprb)       :: zhook_handle

  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTTOV_READSCATTCOEFFS',0_jpim,zhook_handle)

  errorstatus = errorstatus_success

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

  If ( .Not. Present (knproc) ) Then
     inproc = 1
  Else
     inproc = knproc
  Endif

#ifndef _RTTOV_DO_DISTRIBCOEF
  If (inproc /= 1) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "Multiple processors need routine compiled with _RTTOV_DO_DISTRIBCOEF" )' ) 
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    If (lhook) Call dr_hook('RTTOV_READSCATTCOEFFS',1_jpim,zhook_handle)
    Return  
  Endif
#endif

  ITAG=1

  If(imyproc == iioproc .Or. inproc == 1) Then

     If ( Present (file_id) ) Then
        ! Scatt coefficient file has been opened externally
        file_lu = file_id
        file_toclose = .False.
     
        Inquire( file_lu, OPENED = file_open )
        If ( .Not. file_open ) Then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "File is not open on unit: ",i5 )' ) file_lu
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        Endif
     Else
        ! Open the scatt coefficients internally
        file_lu = 0
        file_toclose = .True.
        
        platform = coef_rttov % id_platform
        inst     = coef_rttov % id_inst
        ! Binary filename
        coeffname = 'mietable_'//Trim(platform_name(platform))//'_'//Trim(inst_name(inst))//'.bin'
        
        Inquire( FILE = coeffname, EXIST = existence )
        If ( existence ) Then        
           Write( errMessage, '( "Open binary Mie coefficient file ",a )' )  Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           ! Open binary file
           Call rttov_opencoeff (errorstatus, coeffname, file_lu, lbinary = .True.)
           If ( errorstatus /= errorstatus_success ) Then
              ! Binary open fails, try ASCII access
              coeffname = 'mietable_'//Trim(platform_name(platform))//'_'//Trim(inst_name(inst))//'.dat'
              Call rttov_opencoeff (errorstatus, coeffname, file_lu)
           Endif
        Else
           ! ASCII filename
           coeffname = 'mietable_'//Trim(platform_name(platform))//'_'//Trim(inst_name(inst))//'.dat'
           Write( errMessage, '( "Open ASCII Mie coefficient file ",a )' )  Trim(coeffname) 
           Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
           Call rttov_opencoeff (errorstatus, coeffname, file_lu)
        Endif

        ! Find out if the file is ascii or binary
        ! The inquire should work even if the file was opened externally
        If (errorstatus == errorstatus_success ) Then
           Inquire(file_lu,FORM=file_form)
           If ( file_form == 'FORMATTED' ) Then
              file_binary = .False.
           Elseif ( file_form == 'UNFORMATTED' ) Then
              file_binary = .True.
           Else
              errorstatus = errorstatus_fatal
              Write( errMessage, '(a)' ) 'Unknown file format: '//file_form
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           Endif
        Endif
     Endif
  Endif

#ifdef _RTTOV_DO_DISTRIBCOEF
  If(inproc /= 1)Then
     Call MPL_BROADCAST(errorstatus,KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
  Endif
#endif        
  If (errorstatus /= errorstatus_success) Then
     ! rttov_opencoeff will have already reported an error
     errorstatus = errorstatus_fatal
     Write(0,*) 'RTTOV_READSCATTCOEFFS: Error Opening File ' // coeffname
     If (lhook) Call dr_hook('RTTOV_READSCATTCOEFFS',1_jpim,zhook_handle)
     Return
  Endif

  If(imyproc == iioproc .Or. inproc == 1) Then
     If (file_binary) Then

        read_binary_file: Do
           Read(file_lu, iostat=io_status ) bin_check_string, bin_check_number
           If(io_status /= 0) Then
              errorstatus = errorstatus_fatal
              errMessage = 'io status while reading header'
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              Exit read_binary_file
           Endif
           ! Verification of header string
           If ( bin_check_string /= rttov_magic_string ) Then
              errorstatus = errorstatus_fatal
              errMessage = 'Wrong header string in file'
              Call Rttov_ErrorReport (errorstatus, errMessage,NameOfRoutine)
              Exit read_binary_file
           Endif
           ! Verification of single/double precision using a 5 digit number
           ! with exponent 12, which is always Ok for single precision
           bin_check_value = 1._JPRB - Abs ( bin_check_number - rttov_magic_number )
           If ( bin_check_value > 1.01_JPRB .Or. bin_check_value < 0.99_JPRB ) Then
              errorstatus = errorstatus_fatal
              errMessage = 'File created with a different real precision (R4<->R8)'
              Call Rttov_ErrorReport (errorstatus, errMessage,NameOfRoutine)
              Exit read_binary_file
           End If
        
           errMessage = 'io status while reading DIMENSIONS'
           Read(file_lu, iostat=io_status) &
                 & coef_scatt%mfreqm,      &
                 & coef_scatt%mtype,       &
                 & coef_scatt%mtemp,       &
                 & coef_scatt%mwc        
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif
           If (coef_scatt%mtype /= 5) Then
              errorstatus = errorstatus_fatal
              errMessage = 'Wrong no of hydrometeors in parameter file (should be 5)'
              ! liquid prec., solid prec., ice water, liquid water, total ice
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
              Exit read_binary_file
           Endif

           Allocate (coef_scatt % mie_freq(coef_scatt%mfreqm))
           Allocate (coef_scatt % ext(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
           Allocate (coef_scatt % ssa(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
           Allocate (coef_scatt % asp(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))

           errMessage = 'io status while reading FREQUENCIES'
           Read(file_lu, iostat=io_status) coef_scatt%mie_freq (:)
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif

           errMessage = 'io status while reading CONVERSIONS'
           Read(file_lu, iostat=io_status)          &
                 & coef_scatt%conv_rain(:),         &
                 & coef_scatt%conv_sp(:),           &
                 & coef_scatt%conv_liq(:),          &
                 & coef_scatt%conv_ice(:),          &
                 & coef_scatt%conv_totalice(:),     &
                 & coef_scatt%offset_temp_rain,     &
                 & coef_scatt%offset_temp_sp,       &
                 & coef_scatt%offset_temp_liq,      &
                 & coef_scatt%offset_temp_ice,      &
                 & coef_scatt%offset_temp_totalice, &
                 & coef_scatt%scale_water,          &
                 & coef_scatt%offset_water
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif
           
           errMessage = 'io status while reading EXTINCTION'
           Read(file_lu, iostat=io_status) coef_scatt % ext(:,:,:,:)
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif
           
           errMessage = 'io status while reading ALBEDO'
           Read(file_lu, iostat=io_status) coef_scatt % ssa(:,:,:,:)
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif
           
           errMessage = 'io status while reading ASSYMETRY'
           Read(file_lu, iostat=io_status) coef_scatt % asp(:,:,:,:)
           If(io_status /= 0) Then
              Call Rttov_ErrorReport (io_status, errMessage,NameOfRoutine)
              errorstatus = errorstatus_fatal
              Exit read_binary_file
           Endif
           Exit read_binary_file
        Enddo read_binary_file

     Else

        read_ascii_file: Do
           Call rttov_findnextsection( file_lu, io_status, section )
           If ( io_status < 0 ) Exit !end-of-file
           
           ! error message if any problem when reading
           errMessage = 'io status while reading section '//section
           Call rttov_skipcommentline ( file_lu, io_status )
           If(io_status /= 0) Then
              errorstatus = errorstatus_fatal
              Call Rttov_ErrorReport (io_status, errMessage, NameOfRoutine)
              Exit read_ascii_file
           Endif
           
           Select Case( Trim(section) )
              
           Case( 'IDENTIFICATION' )
              Read(file_lu,*)  ! platform instrument in id
              Read(file_lu,*)  ! platform instrument in letters
              Read(file_lu,*)  ! sensor type [ir,mw,hi]
              Read(file_lu,*)  ! RTTOV compatibility version
              Read(file_lu,*)  ! version
              Read(file_lu,*)  ! creation date
              
           Case( 'DIMENSIONS')
              
              Read(file_lu,*)  coef_scatt%mfreqm,  coef_scatt%mtype,  coef_scatt%mtemp,  coef_scatt%mwc 
              
              If (coef_scatt%mtype /= 5) Then
                 errorstatus = errorstatus_fatal
                 errMessage = 'Wrong no of hydrometeors in parameter file (should be 5)'
                 ! liquid prec., solid prec., ice water, liquid water, total ice
                 Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
                 Exit read_ascii_file
              Endif
              
              Allocate (coef_scatt % mie_freq(coef_scatt%mfreqm))
              Allocate (coef_scatt % ext(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
              Allocate (coef_scatt % ssa(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
              Allocate (coef_scatt % asp(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))

           Case( 'FREQUENCIES')
              
              Read(file_lu,*)  coef_scatt%mie_freq (:)
              
           Case( 'HYDROMETEOR')
              
              Read(file_lu,*)  
              
           Case( 'CONVERSIONS')
              
              Read(file_lu,*) coef_scatt%conv_rain(:)
              Read(file_lu,*) coef_scatt%conv_sp  (:)
              Read(file_lu,*) coef_scatt%conv_liq(:)
              Read(file_lu,*) coef_scatt%conv_ice(:)
              Read(file_lu,*) coef_scatt%conv_totalice(:)
              Read(file_lu,*) 
              Read(file_lu,*) coef_scatt%offset_temp_rain
              Read(file_lu,*) coef_scatt%offset_temp_sp
              Read(file_lu,*) coef_scatt%offset_temp_liq
              Read(file_lu,*) coef_scatt%offset_temp_ice
              Read(file_lu,*) coef_scatt%offset_temp_totalice
              Read(file_lu,*)
              Read(file_lu,*) coef_scatt%scale_water, coef_scatt%offset_water
              
           Case( 'EXTINCTION')
              
              ! The loops should be inverted for better efficiency, 
              ! but generation program currently not appropriate
              Do i = 1, coef_scatt%mfreqm
                 Do j = 1, coef_scatt%mtype
                    Do k = 1, coef_scatt%mtemp
                       Read(file_lu,'(5(1x,e23.16))') coef_scatt % ext(i,j,k,:)
                    Enddo
                 Enddo
              Enddo
              
           Case( 'ALBEDO')
              
              Do i = 1, coef_scatt%mfreqm
                 Do j = 1, coef_scatt%mtype
                    Do k = 1, coef_scatt%mtemp
                       Read(file_lu,'(5(1x,e23.16))') coef_scatt % ssa(i,j,k,:)
                    Enddo
                 Enddo
              Enddo
              
           Case( 'ASYMMETRY')
              
              Do i = 1, coef_scatt%mfreqm
                 Do j = 1, coef_scatt%mtype
                    Do k = 1, coef_scatt%mtemp
                       Read(file_lu,'(5(1x,e23.16))') coef_scatt % asp(i,j,k,:)
                    Enddo
                 Enddo
              Enddo
              
           Case default
              
              Cycle read_ascii_file
              
           End Select
        Enddo read_ascii_file
     Endif
    
     If ( file_toclose ) Then
        Close ( unit = file_lu )
     Endif
  Endif
     
#ifdef _RTTOV_DO_DISTRIBCOEF
  If(inproc /= 1)Then
     Call MPL_BROADCAST(errorstatus, KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
  Endif
#endif        
  
  If (errorstatus /= errorstatus_success) Then
     errorstatus = errorstatus_fatal
     If (lhook) Call dr_hook('RTTOV_READSCATTCOEFFS',1_jpim,zhook_handle)
     Return
  Endif
  
#ifdef _RTTOV_DO_DISTRIBCOEF
  If(inproc /= 1)Then
     Call MPL_BROADCAST(coef_scatt % mfreqm, KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % mtype , KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % mtemp , KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % mwc   , KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')

     If (imyproc /= iioproc) Then
        Allocate (coef_scatt % mie_freq(coef_scatt%mfreqm))
        Allocate (coef_scatt % ext(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
        Allocate (coef_scatt % ssa(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
        Allocate (coef_scatt % asp(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
     Endif

     Call MPL_BROADCAST(coef_scatt % mie_freq(1:coef_scatt%mfreqm),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')

     Call MPL_BROADCAST(coef_scatt % conv_rain(1:2),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % conv_sp(1:2),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % conv_liq(1:2),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % conv_ice(1:2),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     Call MPL_BROADCAST(coef_scatt % conv_totalice(1:2),KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     ztemp(1)=coef_scatt % offset_temp_rain
     ztemp(2)=coef_scatt % offset_temp_sp
     ztemp(3)=coef_scatt % offset_temp_liq
     ztemp(4)=coef_scatt % offset_temp_ice
     ztemp(5)=coef_scatt % offset_temp_totalice
     ztemp(6)=coef_scatt % scale_water
     ztemp(7)=coef_scatt % offset_water
     Call MPL_BROADCAST(ztemp(1:7), KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
     coef_scatt % offset_temp_rain=ztemp(1)
     coef_scatt % offset_temp_sp=ztemp(2)
     coef_scatt % offset_temp_liq=ztemp(3)
     coef_scatt % offset_temp_ice=ztemp(4)
     coef_scatt % offset_temp_totalice=ztemp(5)
     coef_scatt % scale_water=ztemp(6)
     coef_scatt % offset_water=ztemp(7)

     Call MPL_BROADCAST(coef_scatt % ext(1:coef_scatt%mfreqm,1:coef_scatt%mtype,1:coef_scatt%mtemp,1:coef_scatt%mwc), &
           &KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')

     Call MPL_BROADCAST(coef_scatt % ssa(1:coef_scatt%mfreqm,1:coef_scatt%mtype,1:coef_scatt%mtemp,1:coef_scatt%mwc), &
           &KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')

     Call MPL_BROADCAST(coef_scatt % asp(1:coef_scatt%mfreqm,1:coef_scatt%mtype,1:coef_scatt%mtemp,1:coef_scatt%mwc), &
           &KROOT=iioproc,KTAG=ITAG,CDSTRING='rttov_readscattcoeffs:')
  Endif
#endif

  coef_scatt % nhydro = coef_scatt%mtype

  coef_scatt%conv_rain(:) = 1._JPRB/coef_scatt%conv_rain(:)
  coef_scatt%conv_sp  (:) = 1._JPRB/coef_scatt%conv_sp  (:)
  coef_scatt%scale_water = 1._JPRB/coef_scatt%scale_water
  coef_scatt%offset_water = - coef_scatt%offset_water
  coef_scatt%from_scale_water = 10**( 1._JPRB / coef_scatt%scale_water )
        

  If (lhook) Call dr_hook('RTTOV_READSCATTCOEFFS',1_jpim,zhook_handle)
  End Subroutine rttov_readscattcoeffs
