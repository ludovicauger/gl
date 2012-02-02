#
# Template for build part of tdf files
#
   family Build
ifeq($ENV{BUILD},no)
      complete 1
endif
      trigger ( InitRun == complete )
if ( $ENV{MAKEUP} eq 'yes' )
      task Makeup_sync
      task Makeup_configure
         trigger ( Makeup_sync == complete ) 
      task Makeup
         trigger ( Makeup_configure == complete )
      family Utilities
         if ( $ENV{COMPCENTRE} eq 'ECMWF' )
         task Make_monitor
         endif
         task Make_gl_grib_api
            trigger ( ../Makeup == complete )
      endfamily # Utilities
else
      family Rootpack_family
 ifeq($ENV{BUILD_ROOTPACK},no)
         complete 1
 endif
         task Build_gmkpack
         task Build_rootpack
            trigger ( Build_gmkpack == complete )
 ifeq($ENV{PLAYFILE},Install_rootpack)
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
         task Make_monitor
         task Make_oulan
 iflike($ENV{HOST0},ecga)
         task Make_gl_ecgate
 endif
      endfamily # Utilities
endif
      task CollectLogs 
         edit SMSTRIES 2
if ( $ENV{MAKEUP} eq 'yes' )
         trigger ( Utilities == complete )
else
         trigger (Build_others == complete and Utilities == complete )
endif
         edit ENVT 'FROM=Build noABTonABT=1'
   endfamily # Build
