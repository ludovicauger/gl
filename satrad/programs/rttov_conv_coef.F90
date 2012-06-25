!
Program rttov_conv_coef
  ! Description:
  ! converts an ascii RTTOV coefficient file to binary format
  ! for a selected set of channels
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
  ! 14/08/2008  Add the -fchannels parameter P.Marguinaud
  ! 02/12/2009  Introduced principal component capability. Marco Matricardi. ECMWF
  !
  ! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
#include "throw.h"
   
        
  
  Use parkind1, Only : jpim
  use rttov_types, Only : rttov_coefs, rttov_options
  Use rttov_getoptions
  use rttov_unix_env, Only : rttov_iargc, rttov_exit

#ifdef NECSX
use rttov_options_default_mod
#endif

  Implicit None

  
  

#include "rttov_read_coefs.intfb.h"
#include "rttov_init_coefs.intfb.h"
#include "rttov_write_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"


  ! Local variables
  !-------------------
  ! coeffiecnt structure
  Type(rttov_coefs)          :: coefs        ! coefficients
  Type(rttov_options)        :: opts
  Integer(Kind=jpim) :: ERR
  Integer(Kind=jpim), Pointer :: channels(:) => NULL()
  Integer(Kind=jpim), Pointer :: channels_rec(:) => NULL()

  Character*256 :: f_coef_in = "",  f_scaer_in = "", f_sccld_in = "", f_pccoef_in = ""
  Character*256 :: f_coef_out = "", f_scaer_out = "", f_sccld_out = "", f_pccoef_out = ""
  Character*256 :: coef_format_in = "", coef_format_out = ""



  !- End of header --------------------------------------------------------
TRY


! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  If( rttov_iargc() .eq. 0 ) Then
    Print *, "Usage: --format-in  FORMATTED|UNFORMATTED                   "
    Print *, "       --format-out FORMATTED|UNFORMATTED                   "
    Print *, "       --channels 1 2 3 4 5 ... "
    Print *, "       --coef-in  ... --scaer-in  ... --sccld-in  ... --pccoef-in  ... "
    Print *, "       --coef-out ... --scaer-out ... --sccld-out ... --pccoef-out ... "
    Stop
  EndIf
  
  Call getoption( "--format-in",  coef_format_in  )
  Call getoption( "--format-out", coef_format_out )

  Call getoption( "--channels",  channels )
  Call getoption( "--channels-rec", channels_rec )

  Call getoption( "--coef-in",  f_coef_in  )
  Call getoption( "--scaer-in",  f_scaer_in  )
  Call getoption( "--sccld-in",  f_sccld_in  )
  Call getoption( "--pccoef-in",  f_pccoef_in  )
  
  Call getoption( "--coef-out",  f_coef_out  )
  Call getoption( "--scaer-out",  f_scaer_out  )
  Call getoption( "--sccld-out",  f_sccld_out  )
  Call getoption( "--pccoef-out",  f_pccoef_out  )
  
  If( f_coef_out .eq. "" .and. f_coef_in .ne. "" ) f_coef_out = Trim(f_coef_in)//'.bin'
  If( f_scaer_out .eq. "" .and. f_scaer_in .ne. "" ) f_scaer_out = Trim(f_scaer_in)//'.bin'
  If( f_sccld_out .eq. "" .and. f_sccld_in .ne. "" ) f_sccld_out = Trim(f_sccld_in)//'.bin'
  If( f_pccoef_out .eq. "" .and. f_pccoef_in .ne. "" ) f_pccoef_out = Trim(f_pccoef_in)//'.bin'

  opts%addaerosl = f_scaer_out .ne. ""
  opts%addclouds = f_sccld_out .ne. ""
  opts%addpc     = f_pccoef_in .ne. ""
  opts%addradrec = opts%addpc .and. associated(channels_rec)

!
! Do not use channels_rec argument. Reducing the rtcoef file only,
! not the pcscore coef file, allows to process any reconstructed radiances.
!
  If( Associated( channels ) ) Then
    Call rttov_read_coefs( err, coefs, opts,                       &
                             channels    = channels,               &
!                             channels_rec = channels_rec,            &
                             form_coef   = Trim( coef_format_in ), &
                             form_scaer  = Trim( coef_format_in ), &
                             form_sccld  = Trim( coef_format_in ), &
                             form_pccoef = Trim( coef_format_in ), &
                             file_coef   = f_coef_in,              &
                             file_scaer  = f_scaer_in,             &
                             file_sccld  = f_sccld_in,             &
                             file_pccoef = f_pccoef_in)
    THROW(err.ne.0)

  Else
    Call rttov_read_coefs( err, coefs, opts,                       &
                             form_coef   = Trim( coef_format_in ), &
                             form_scaer  = Trim( coef_format_in ), &
                             form_sccld  = Trim( coef_format_in ), &
                             form_pccoef = Trim( coef_format_in ), &
                             file_coef   = f_coef_in,              &
                             file_scaer  = f_scaer_in,             &
                             file_sccld  = f_sccld_in,             &
                             file_pccoef = f_pccoef_in)
    THROW(err.ne.0)

  EndIf

  Call rttov_init_coefs(  ERR, opts, coefs )
  THROW(err.ne.0)

  Call rttov_write_coefs( err, coefs, opts,                         &
                             form_coef   = Trim( coef_format_out ), &
                             form_scaer  = Trim( coef_format_out ), &
                             form_sccld  = Trim( coef_format_out ), &
                             form_pccoef = Trim( coef_format_out ), &
                             file_coef   = f_coef_out,              &
                             file_scaer  = f_scaer_out,             &
                             file_sccld  = f_sccld_out,             &
                             file_pccoef = f_pccoef_out)
  THROW(err.ne.0)

  If( Associated( channels ) ) Deallocate( channels )
  If( Associated( channels_rec ) ) Deallocate( channels_rec )

  Call rttov_dealloc_coefs( ERR, coefs )
  THROWM( ERR .ne. 0,"deallocation of coefs ")

PCATCH

End Program rttov_conv_coef
