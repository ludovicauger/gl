!
Program rttov_ascii2bin_coef
  ! Description:
  ! converts an ascii RTTOV coefficient file to binary format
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
  !  1.0       01/12/2002  New F90 code with structures (P Brunel A  Smith)
  !  1.1       17/03/2006  Updated for RTTOV-9 ( R Saunders)
  !  1.2       14/05/2007  Add Aerosols and clouds (P Brunel)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:

  Use rttov_types, Only :  &
        & rttov_coef      ,&
        & rttov_optpar_ir ,&
        & rttov_coef_scatt_ir 

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

#include "rttov_coeffname.h"
#include "rttov_opencoeff.h"
#include "rttov_readcoeffs.h"
#include "rttov_initcoeffs.h"
#include "rttov_writecoef.h"

  ! Local variables
  !-------------------
  ! coeffiecnt structure
  Type( rttov_coef )        :: coef        ! coefficients
  Type(rttov_optpar_ir)     :: optp
  Type(rttov_coef_scatt_ir) :: coef_scatt_ir

  ! Instrument triplet for "classical" creation of coefficient filename
  Integer(Kind=jpim) :: instrument(3)
  ! Logical units for input/output
  Integer(Kind=jpim) :: file_id
  ! error return code for subroutines
  Integer(Kind=jpim) :: errorstatus
  ! character string for file name
  Character(len=128) :: coeffname
  Character(len=128) :: basecoeffname
  ! number of channels to prosess
  Integer(Kind=jpim) :: nchannels
  Integer(Kind=jpim), Pointer :: channels(:)
  Integer(Kind=jpim) :: iopt
  Logical  ::aerosl
  Logical  ::clouds
  Logical  ::verification

REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  ! let the subroutine choose a logical unit for the file
IF (LHOOK) CALL DR_HOOK('RTTOV_ASCII2BIN_COEF',0_jpim,ZHOOK_HANDLE)
  file_id = 10

  Write(*,*) 'enter platform, satid, instrument'
  Read(*,*) instrument
  Write(*,*) 'enter 0 for basic rttov coefficient file'
  Write(*,*) 'enter 1 to add clouds/aerosols rttov coefficient file (V9)'
  Read(*,*) iopt
  Write(*,*) 'enter the number of channels (0 for all) '
  Read(*,*) nchannels
  If( nchannels /= 0 ) Then
     Write(*,*) 'enter a list of channels '
     Allocate ( channels( nchannels ) )
     Read(*,*) channels(:)
  Endif

  select case (iopt)
    case (0)
      aerosl = .false.
      clouds = .false.
    case (1)
      aerosl = .true.
      clouds = .true.
  end select

  ! read the coefficients for all channels
  If ( nchannels /= 0 ) Then
     Call rttov_readcoeffs  (errorstatus, aerosl, clouds, & 
        & coef, coef_scatt_ir, optp, &
        & instrument=instrument, file_id = file_id, channels = channels)
     Call rttov_initcoeffs  (errorstatus, aerosl, clouds,coef, &
        & coef_scatt_ir, optp)
  Else
     Call rttov_readcoeffs  (errorstatus, aerosl, clouds, &
        & coef, coef_scatt_ir, optp, &
        & instrument=instrument, file_id = file_id)
     Call rttov_initcoeffs  (errorstatus, aerosl, clouds,coef, &
        & coef_scatt_ir, optp)
  Endif
  Close ( unit = file_id )


  Call rttov_coeffname ( errorstatus, instrument, coeffname, lbinary=.True.)
  Write(*,*) 'Binary coefficient file ',coeffname
  Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True., lbinary=.True.)
  Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id, aerosl=.False., clouds=.False., lbinary=.True.)
  Close ( unit = file_id )

  If ( aerosl ) Then
    Call rttov_coeffname ( errorstatus, instrument, coeffname, aerosl=aerosl, lbinary=.True.)
    Write(*,*) 'Binary coefficient file ',coeffname
    Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True., lbinary=.True.)
    Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id, aerosl=.True., clouds=.False., lbinary=.True.)
    Close ( unit = file_id )
  End If

  If ( clouds ) Then
    Call rttov_coeffname ( errorstatus, instrument, coeffname, clouds=clouds, lbinary=.True.)
    Write(*,*) 'Binary coefficient file ',coeffname
    Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True., lbinary=.True.)
    Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id, aerosl=.False., clouds=.True., lbinary=.True.)
    Close ( unit = file_id )
  End If


  verification = .False.
  if ( verification ) then
  coeffname='verif.dat'
  Write(*,*) 'Ascii coefficient file ',coeffname
  Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True.)
  Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id)
  Close ( unit = file_id )

  If ( aerosl ) Then
    coeffname='aero.dat'
    Write(*,*) 'Ascii coefficient file ',coeffname
    Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True.)
    Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id, aerosl=aerosl)
    Close ( unit = file_id )
  End If
  If ( clouds ) Then
    coeffname='clouds.dat'
    Write(*,*) 'Ascii coefficient file ',coeffname
    Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True.)
    Call Rttov_writecoef (errorstatus, coef, coef_scatt_ir, optp, file_id, clouds=clouds)
    Close ( unit = file_id )
  End If
  End If

IF (LHOOK) CALL DR_HOOK('RTTOV_ASCII2BIN_COEF',1_jpim,ZHOOK_HANDLE)

  Call rttov_dealloc_coef (errorstatus, coef, coef_scatt_ir,optp)

End Program rttov_ascii2bin_coef
