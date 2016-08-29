!
Program rttov_test_get_pc_predictindex
  ! Description:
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
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  !
  ! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
#include "throw.h"
   
  Use parkind1, Only : jpim
  use rttov_types, Only : rttov_options
  Use rttov_getoptions
  use rttov_unix_env, Only : rttov_iargc, rttov_exit

#ifdef NECSX
use rttov_options_default_mod
#endif

  Implicit None

#include "rttov_errorreport.intfb.h"
#include "rttov_get_pc_predictindex.intfb.h"

  ! Local variables
  !-------------------
  Type(rttov_options)  :: opts
  Integer(Kind=jpim)   :: ERR
  Integer(Kind=jpim)   :: ipcbnd, ipcreg

  Character(Len=256)   :: f_pccoef_in = ""

  Integer (Kind=jpim), pointer ::predictindex(:)

  !- End of header --------------------------------------------------------
TRY

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  If( rttov_iargc() .eq. 0 ) Then
    Print *, "Usage:  --pccoef-in  ...  --ipcbnd ... --ipcreg ... "
    Stop
  EndIf
  
  Call getoption( "--pccoef-in",  f_pccoef_in  )
  Call getoption( "--ipcbnd",  ipcbnd )
  Call getoption( "--ipcreg",  ipcreg )

  opts%rt_ir%pc%addpc  = f_pccoef_in .ne. ""
  opts%rt_ir%pc%ipcbnd = ipcbnd
  opts%rt_ir%pc%ipcreg = ipcreg

  Call rttov_get_pc_predictindex( &
            & err,           &
            & opts,          &
            & predictindex,  &
            & file_pccoef   = f_pccoef_in)
!
  THROW( ERR .ne. 0)

  Write( *,*) "number of channels ", size(predictindex)
  Write( *,*) predictindex
  Deallocate( predictindex )

PCATCH

End Program
