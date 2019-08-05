         family Climate
            trigger ( Prepare_cycle == complete )
loop(EEE,$ENV{ENSMFIRST},$ENV{ENSMLAST})
  if( $ENV{ENSMSELX} =~ /@EEE@\b/ )
    if( '@EEE@' ne '-1' )
            family Mbr@EEE@
    endif
               edit ENSMBR @EEE@
               family PGD
                  task Prepare_pgd
    ifeq($ENV{ANAATMO},4DVAR)
                  task Prepare_pgd_Lowres
    endif
    ifeq($ENV{ANAATMO},LETKF)
      if( '@EEE@' eq &Env('ENSCTL','@EEE@') )
                  task Prepare_pgd_lfi_ext
                  task Prepare_pgd_fa_ext
      endif
    endif
               endfamily # PGD
               task Climate
                  trigger ( PGD == complete )
    ifeq($ENV{ANAATMO},LETKF)
      if( '@EEE@' eq &Env('ENSCTL','@EEE@') )
               task Climate_ext
                  trigger ( PGD == complete )
      endif
    endif
    if ( $ENV{COMPCENTRE} eq 'ECMWF' and $ENV{HOST_MODEL} =~ /a/ )
               task ExtractBDclim
    endif
    if( &Env('ANAATMO','@EEE@') eq '4DVAR' )
               task ClimateLowres
                  trigger ( PGD == complete )
    endif
    if( $ENV{SPPT} eq 'yes' or $ENV{SPP} eq 'yes' )
               task Prepare_spg
                  trigger ( PGD == complete )
    endif
    if( '@EEE@' ne '-1' )
            endfamily
    endif
  endif
endloop
         endfamily # Climate
