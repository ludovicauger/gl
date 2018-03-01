                   task ExtractBD
                   task CalcNorm
                     complete [ &Env('ENSCTL','@EEE@') eq '@EEE@' or '@N@' ne '0' or '@EEE@' eq '-1' ]
                     trigger ( ExtractBD == complete )
                   task gl_bd
                     complete [ $ENV{HOST_MODEL} ne 'hir' and $ENV{HOST_MODEL} ne 'ifs' ]
                     trigger ( CalcNorm == complete and ExtractBD == complete )
      if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'arome' ) )
                   task Addsurf
                     trigger ( gl_bd == complete and ExtractBD == complete )
      endif
                   task e927_bd
                     complete [  $ENV{HOST_MODEL} eq 'hir' or $ENV{HOST_MODEL} eq 'ifs' and $ENV{LSPBDC} eq 'no' ]
      if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'arome' ) )
                     trigger ( Addsurf == complete )
      else
                     trigger ( gl_bd == complete and ExtractBD == complete )
      endif
