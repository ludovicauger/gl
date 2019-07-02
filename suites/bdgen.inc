                   task ExtractBD
                  if ( &Env('ENSCTL','@EEE@') ne '@EEE@' and '@N@' eq '0' and '@EEE@' ne '-1' )
                   task CalcNorm
                     trigger ( ExtractBD == complete )
                  endif
                  if ( &Env('HOST_MODEL','@EEE@') !~ /a/ )
                   task gl_bd
                     trigger ( ExtractBD == complete and \
                              if ( &Env('ENSCTL','@EEE@') ne '@EEE@' and '@N@' eq '0' and '@EEE@' ne '-1' )
                               CalcNorm == complete and \
                              endif
                               1 )
                  endif
                  if( &Env('HOST_MODEL','@EEE@') eq 'ala' and &Env('PHYSICS','@EEE@') eq 'arome' )
                   task Addsurf
                     trigger ( ExtractBD == complete )
                  endif
                  if ( &Env('HOST_MODEL','@EEE@') =~ 'a' or ( $ENV{HOST_MODEL} eq 'ifs' and $ENV{LSPBDC} eq 'yes' ) )
                   task e927_bd
                    if( $ENV{HOST_MODEL} eq 'ala' and ( &Env('PHYSICS','@EEE@') eq 'arome' ) )
                     trigger ( Addsurf == complete )
                    else
                     trigger ( ExtractBD == complete )
                    endif
                  endif
