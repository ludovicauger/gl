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
   
        
  
  Use parkind1, Only : jpim, jplm
  use rttov_types, Only : rttov_coefs, rttov_options
  Use rttov_getoptions
  use rttov_unix_env, Only : rttov_exit

#ifdef NECSX
use rttov_options_default_mod
#endif

  Implicit None

  
  

#include "rttov_read_coefs.intfb.h"
#include "rttov_write_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"
#include "rttov_errorreport.intfb.h"


  ! Local variables
  !-------------------
  ! coeffiecnt structure
  Type(rttov_coefs)          :: coefs        ! coefficients
  Type(rttov_options)        :: opts
  Integer(Kind=jpim) :: ERR
  Integer(Kind=jpim), Pointer :: channels(:) => NULL()
  Integer(Kind=jpim), Pointer :: channels_rec(:) => NULL()

  Character(len=256) :: f_coef_in = "",  f_scaer_in = "", f_sccld_in = "", f_pccoef_in = ""
  Character(len=256) :: f_coef_out = "", f_scaer_out = "", f_sccld_out = "", f_pccoef_out = ""
  Character(len=256) :: coef_format_in = "", coef_format_out = ""
  Logical(KIND=JPLM)  :: compress = .False.


  !- End of header --------------------------------------------------------
TRY

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  CALL INITOPTIONS( "This program converts RTTOV coefficient files")
  
  Call getoption( "--format-in",  coef_format_in  ,use="FORMATTED|UNFORMATTED")
  Call getoption( "--format-out", coef_format_out ,use="FORMATTED|UNFORMATTED" )

  Call getoption( "--channels",  channels ,  USE="list of channels to extract (not valid for HDF5 input)")
  !Call getoption( "--channels-rec", channels_rec, USE="list of channels_rec for PC" )

  Call getoption( "--coef-in",  f_coef_in    , MND=.true., USE="input coefficient file name")
  Call getoption( "--scaer-in",  f_scaer_in  , USE="input aerosol coefficient file name")
  Call getoption( "--sccld-in",  f_sccld_in  , USE="input cloud coefficient file name")
  Call getoption( "--pccoef-in",  f_pccoef_in, USE="input PC coefficient file name")
  
  Call getoption( "--coef-out",  f_coef_out    , USE="output coefficient file name")
  Call getoption( "--scaer-out",  f_scaer_out  , USE="output aerosol coefficient file name")
  Call getoption( "--sccld-out",  f_sccld_out  , USE="output cloud coefficient file name")
  Call getoption( "--pccoef-out",  f_pccoef_out, USE="output PC coefficient file name")
  CALL CHECKOPTIONS()
  
  If( f_coef_out .eq. "" .and. f_coef_in .ne. "" ) f_coef_out = Trim(f_coef_in)//'.bin'
  If( f_scaer_out .eq. "" .and. f_scaer_in .ne. "" ) f_scaer_out = Trim(f_scaer_in)//'.bin'
  If( f_sccld_out .eq. "" .and. f_sccld_in .ne. "" ) f_sccld_out = Trim(f_sccld_in)//'.bin'
  If( f_pccoef_out .eq. "" .and. f_pccoef_in .ne. "" ) f_pccoef_out = Trim(f_pccoef_in)//'.bin'

  opts%rt_ir%addaerosl    = f_scaer_out .ne. ""
  opts%rt_ir%addclouds    = f_sccld_out .ne. ""
  opts%rt_ir%pc%addpc     = f_pccoef_in .ne. ""
  opts%rt_ir%pc%addradrec = opts%rt_ir%pc%addpc .and. associated(channels_rec)


!
! Do not use channels_rec argument. Reducing the rtcoef file only,
! not the pcscore coef file, allows to process any reconstructed radiances.
!
  If( Associated( channels ) ) Then
    Call rttov_read_coefs( err, coefs, opts,                       &
                          &   channels    = channels,               &
                          &   form_coef   = Trim( coef_format_in ), &
                          &   form_scaer  = Trim( coef_format_in ), &
                          &   form_sccld  = Trim( coef_format_in ), &
                          &   form_pccoef = Trim( coef_format_in ), &
                          &   file_coef   = f_coef_in,              &
                          &   file_scaer  = f_scaer_in,             &
                          &   file_sccld  = f_sccld_in,             &
                          &   file_pccoef = f_pccoef_in)
    THROW(err.ne.0)

  Else
    Call rttov_read_coefs( err, coefs, opts,                       &
                          &   form_coef   = Trim( coef_format_in ), &
                          &   form_scaer  = Trim( coef_format_in ), &
                          &   form_sccld  = Trim( coef_format_in ), &
                          &   form_pccoef = Trim( coef_format_in ), &
                          &   file_coef   = f_coef_in,              &
                          &   file_scaer  = f_scaer_in,             &
                          &   file_sccld  = f_sccld_in,             &
                          &   file_pccoef = f_pccoef_in)
    THROW(err.ne.0)

  EndIf


  Call rttov_write_coefs( err, coefs, opts,                         &
                          &   form_coef   = Trim( coef_format_out ), &
                          &   form_scaer  = Trim( coef_format_out ), &
                          &   form_sccld  = Trim( coef_format_out ), &
                          &   form_pccoef = Trim( coef_format_out ), &
                          &   file_coef   = f_coef_out,              &
                          &   file_scaer  = f_scaer_out,             &
                          &   file_sccld  = f_sccld_out,             &
                          &   file_pccoef = f_pccoef_out,            &
                          &   compress    = compress)
  THROW(err.ne.0)

  If( Associated( channels ) ) Deallocate( channels )
  If( Associated( channels_rec ) ) Deallocate( channels_rec )

  Call rttov_dealloc_coefs( ERR, coefs )
  THROWM( ERR .ne. 0,"deallocation of coefs ")


PCATCH

End Program rttov_conv_coef
