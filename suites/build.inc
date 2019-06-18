#
# Template for build part of tdf files
#
   family Build
      complete [ $ENV{BUILD} eq 'no' ]
      trigger ( InitRun == complete )
if ( $ENV{MAKEUP} eq 'yes' )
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
else
      family Rootpack_family
         complete [ $ENV{BUILD_ROOTPACK} eq 'no' ]
         task Build_gmkpack
         task Build_rootpack
            trigger ( Build_gmkpack == complete )
  if( $ENV{PLAYFILE} eq 'Install_rootpack' )
            edit FORCE_BUILD yes
  else
            edit FORCE_BUILD no
  endif
      endfamily # Rootpack_family
      task Build_master
         trigger ( Rootpack_family == complete )
      task Build_others
         trigger ( Build_master == complete )

      family Utilities
         task Make_obsmon
           trigger ( ../Build_master == complete )
         task Make_offline
           trigger ( ../Build_master == complete )
         task Make_monitor
           trigger ( ../Build_master == complete )
         task Make_oulan
  if( $ENV{HOST1} )
         task Make_gl_grib_api_simple
  endif
      endfamily # Utilities
endif
   endfamily # Build

   task CollectLogs
      trigger ( ( Build == aborted or Build == complete ) and InitRun == complete )
      edit ENVT 'FROM=Build'
