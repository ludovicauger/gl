!+ routine to read Mie coeficient file
!
Subroutine rttov_readscattcoeffs  (&
      & errorstatus,   &! out
      & coef_rttov,    &! in
      & coef_scatt,    &! inout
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

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef, &
       & rttov_scatt_coef 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_const, Only :   &
       & inst_name           ,&
       & platform_name       ,&
       & errorstatus_info    ,&
       & errorstatus_success ,&
       & errorstatus_fatal     

  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_errorreport.h"

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in)  :: file_id               ! file logical unit number

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus                    ! return code

  ! array arguments with intent(in):
  Type( rttov_coef ), Intent (in) :: coef_rttov                 ! clear-sky coefficients

  ! array arguments with intent(inout):
  Type( rttov_scatt_coef ), Intent (inout) :: coef_scatt        ! coefficients

! local variables
  Integer(Kind=jpim)               :: io_status, inst, platform, i, j, k
  Logical               :: existence
  Character (len=32)    :: NameOfRoutine = 'rttov_readscattcoeffs' ! name for error message
  Character (len=132)   :: ErrMessage    ! error message string
  Character (len=256)   :: coeffname     ! file name for coefficient file
  Character (len=21)    :: section
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_READSCATTCOEFFS',0,ZHOOK_HANDLE)
  errorstatus     = errorstatus_success
  platform = coef_rttov % id_platform
  inst     = coef_rttov % id_inst
  coeffname = 'mietable_'//Trim(platform_name(platform))//'_'//Trim(inst_name(inst))//'.dat'

  Inquire( FILE = coeffname, EXIST = existence )
  If ( .Not. existence ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "Coefficient file, ", a, " not found." )' ) &
             & Trim( coeffname ) 
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
IF (LHOOK) CALL DR_HOOK('RTTOV_READSCATTCOEFFS',1,ZHOOK_HANDLE)
        Return
  End If

  Open (unit=file_id, file = Trim(coeffname), &
       & form = 'formatted', status='old', action='read', iostat=io_status) 
     
  If (io_status /= 0) Then
    errMessage = 'opening file '//coeffname
    Call Rttov_ErrorReport (io_status, errMessage, NameOfRoutine)
    errorstatus = errorstatus_fatal
IF (LHOOK) CALL DR_HOOK('RTTOV_READSCATTCOEFFS',1,ZHOOK_HANDLE)
    Return
  Endif

  readfile: Do
     Call rttov_findnextsection( file_id, io_status, section )
     If ( io_status < 0 ) Exit !end-of-file

     ! error message if any problem when reading
     errMessage = 'io status while reading section '//section
     Call rttov_skipcommentline ( file_id, io_status )
     If(io_status /= 0) Then
           Call Rttov_ErrorReport (io_status, errMessage, NameOfRoutine)
           errorstatus = errorstatus_fatal
IF (LHOOK) CALL DR_HOOK('RTTOV_READSCATTCOEFFS',1,ZHOOK_HANDLE)
           Return
     Endif

     Select Case( Trim(section) )


     Case( 'IDENTIFICATION' )
        Read(file_id,*)  ! platform instrument in id
        Read(file_id,*)  ! platform instrument in letters
        Read(file_id,*)  ! sensor type [ir,mw,hi]
        Read(file_id,*)  ! RTTOV compatibility version
        Read(file_id,*)  ! version
        Read(file_id,*)  ! creation date

     Case( 'DIMENSIONS')
        Read(file_id,*)  coef_scatt%mfreqm,  coef_scatt%mtype,  coef_scatt%mtemp,  coef_scatt%mwc 
        If (coef_scatt%mtype /= 4) Then
          Write(*,*) 'Wrond number of hydrometeors in parameter file (should ne 4)'
              ! liquid prec., solid prec., ice water, liquid water, water vapour
          Stop
        Endif
        coef_scatt % nhydro = coef_scatt%mtype + 1

     Case( 'FREQUENCIES')
        Allocate (coef_scatt % mie_freq(coef_scatt%mfreqm))
        Read(file_id,*)  coef_scatt%mie_freq (:)

     Case( 'HYDROMETEOR')
        Read(file_id,*)  

     Case( 'CONVERSIONS')
        Read(file_id,*) coef_scatt%conv_rain(:)
        Read(file_id,*) coef_scatt%conv_sp  (:)
        coef_scatt%conv_rain(:) = 1._JPRB/coef_scatt%conv_rain(:)
        coef_scatt%conv_sp  (:) = 1._JPRB/coef_scatt%conv_sp  (:)
        Read(file_id,*) coef_scatt%conv_liq(:)
        Read(file_id,*) coef_scatt%conv_ice(:)
        Read(file_id,*) 
        Read(file_id,*) coef_scatt%offset_temp_rain
        Read(file_id,*) coef_scatt%offset_temp_sp
        Read(file_id,*) coef_scatt%offset_temp_liq
        Read(file_id,*) coef_scatt%offset_temp_ice
        Read(file_id,*)
        Read(file_id,*) coef_scatt%scale_water, coef_scatt%offset_water
        coef_scatt%scale_water = 1._JPRB/coef_scatt%scale_water
        coef_scatt%offset_water = - coef_scatt%offset_water
        coef_scatt%from_scale_water = 10**( 1._JPRB / coef_scatt%scale_water )
        
     Case( 'EXTINCTION')
        Allocate (coef_scatt % ext(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
        ! The loops should be inverted for better efficiency, but generation program currently not appropriate
        Do i = 1, coef_scatt%mfreqm
          Do j = 1, coef_scatt%mtype
            Do k = 1, coef_scatt%mtemp
              Read(file_id,'(5(1x,e23.16))') coef_scatt % ext(i,j,k,:)
            Enddo
          Enddo
        Enddo

     Case( 'ALBEDO')
        Allocate (coef_scatt % ssa(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
        Do i = 1, coef_scatt%mfreqm
          Do j = 1, coef_scatt%mtype
            Do k = 1, coef_scatt%mtemp
              Read(file_id,'(5(1x,e23.16))') coef_scatt % ssa(i,j,k,:)
            Enddo
          Enddo
        Enddo

     Case( 'ASYMMETRY')
        Allocate (coef_scatt % asp(coef_scatt%mfreqm, coef_scatt%mtype, coef_scatt%mtemp, coef_scatt%mwc))
        Do i = 1, coef_scatt%mfreqm
          Do j = 1, coef_scatt%mtype
            Do k = 1, coef_scatt%mtemp
              Read(file_id,'(5(1x,e23.16))') coef_scatt % asp(i,j,k,:)
            Enddo
          Enddo
        Enddo

     Case default
        Cycle readfile

     End Select

  End Do readfile

    
  Close(file_id)

IF (LHOOK) CALL DR_HOOK('RTTOV_READSCATTCOEFFS',1,ZHOOK_HANDLE)
  End Subroutine rttov_readscattcoeffs
