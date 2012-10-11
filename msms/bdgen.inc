                   task ExtractBD
                   task gl_bd
                     complete [ $ENV{HOST_MODEL} ne 'hir' and $ENV{HOST_MODEL} ne 'ifs' ]
                     trigger ( ExtractBD == complete )
      if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'aladin' or &Env('PHYSICS','@EEE@') eq 'arome' ) )
                   task Addsurf
                     trigger ( gl_bd == complete and ExtractBD == complete )
      endif
                   task e927_bd
                     complete [ ( $ENV{HOST_MODEL} eq 'hir' or $ENV{HOST_MODEL} eq 'ifs' ) and $ENV{BD_METHOD} eq 'gl_only' ]
      if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'aladin' or &Env('PHYSICS','@EEE@') eq 'arome' ) )
                     trigger ( Addsurf == complete )
      else
                     trigger ( gl_bd == complete and ExtractBD == complete )
      endif
