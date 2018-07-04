#
# Template for build part of tdf files
#
   family Build
      complete [ $ENV{BUILD} eq 'no' ]
      trigger ( InitRun == complete )
if ( $ENV{MAKEUP} eq 'yes' )
      task Makeup_sync
      task Makeup_configure
         trigger ( Makeup_sync == complete and Utilities/Make_sqlite3 == complete ) 
      task Makeup
         trigger ( Makeup_configure == complete and Utilities/Make_sqlite3 == complete )
      family Utilities
         task Make_sqlite3
           complete [ $ENV{OBSMONITOR} !~ /obstat/ ]
  if ( $ENV{HOST1} )
         task Make_monitor_no_obsmon
         task Make_gl_grib_api_simple
  endif
         task Make_gl_grib_api
            trigger ( ../Makeup == complete )
         task Make_FldAlgn
            complete [ $ENV{COMPILE_DABYFA} eq 'no' ]
            trigger ( ../Makeup == complete and Make_gl_grib_api == complete )
         task Make_conrad
            complete [ $ENV{RADAR_OBS} eq '0' ]
            trigger ( ../Makeup == complete )
         task Make_cloudinfo
            complete [ $ENV{USE_MSG} eq 'no' ]
            trigger ( ../Makeup == complete )
         task Make_forcing
            complete [ $ENV{ANASURF} ne 'CANARI_EKF_SURFEX' and $ENV{PLAYFILE} ne 'testbed' ]
            trigger ( ../Makeup == complete )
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
         task Make_gl
            trigger ( ../Build_master == complete )
         task Make_gl_grib_api
            trigger ( ../Build_master == complete )
         task Make_conrad
           complete [ $ENV{RADAR_OBS} eq '0' ]
        task Make_sqlite3
           complete [ $ENV{OBSMONITOR} !~ /obstat/ ]
         task Make_monitor
           trigger ( ../Build_master == complete and Make_sqlite3 == complete )
         task Make_oulan
         task Make_forcing
           complete [ $ENV{ANASURF} ne 'CANARI_EKF_SURFEX' and $ENV{PLAYFILE} ne 'testbed' ]
           trigger ( ../Build_master == complete and Make_gl == complete )
  if( $ENV{HOST1} )
         task Make_monitor_no_obsmon
         task Make_gl_grib_api_simple
  endif
      endfamily # Utilities
endif
   endfamily # Build

   task CollectLogs
      trigger ( ( Build == aborted or Build == complete ) and InitRun == complete )
      edit ENVT 'FROM=Build'
