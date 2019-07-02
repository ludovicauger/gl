#
# Template for build part of tdf files
#
   family Build
      complete [ $ENV{BUILD} eq 'no' ]
      trigger ( InitRun == complete )
      task Makeup_sync
      task Makeup_configure
         trigger ( Makeup_sync == complete ) 
      task Makeup
         trigger ( Makeup_configure == complete )
      family Utilities
         task Make_obsmon
            trigger ( ../Makeup == complete )
       if ( $ENV{SURFEX_OFFLINE_BINARIES} eq 'yes' )
         task Make_offline
            trigger ( ../Makeup == complete )
       endif
  if ( $ENV{HOST1} )
         task Make_gl_grib_api_simple
  endif
  if ( $ENV{COMPILE_DABYFA} eq 'yes' )
         task Make_FldAlgn
            trigger ( ../Makeup == complete )
  endif
      endfamily # Utilities
   endfamily # Build

   task CollectLogs
      trigger ( ( Build == aborted or Build == complete ) and InitRun == complete )
      edit ENVT 'FROM=Build'
