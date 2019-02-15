                   task ExtractBD
                  if ( &Env('ENSCTL','@EEE@') ne '@EEE@' and '@N@' eq '0' and '@EEE@' ne '-1' )
                   task CalcNorm
                     trigger ( ExtractBD == complete )
                  endif
                   task gl_bd
                     complete [ &Env('HOST_MODEL','@EEE@') =~ /a/ ]
                     trigger ( ExtractBD == complete and \
                              if ( &Env('ENSCTL','@EEE@') ne '@EEE@' and '@N@' eq '0' and '@EEE@' ne '-1' )
                               CalcNorm == complete and \
                              endif
                               1 )
                  if( &Env('HOST_MODEL','@EEE@') eq 'ala' and &Env('PHYSICS','@EEE@') eq 'arome' )
                   task Addsurf
                     trigger ( gl_bd == complete and ExtractBD == complete )
                  endif
                  if ( &Env('HOST_MODEL','@EEE@') =~ 'a' or ( $ENV{HOST_MODEL} eq 'ifs' and $ENV{LSPBDC} eq 'yes' ) )
                   task e927_bd
                    if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'arome' ) )
                     trigger ( Addsurf == complete )
                    else
                     trigger ( gl_bd == complete and ExtractBD == complete )
                    endif
                  endif
