#!/usr/bin/perl  -I/cnrm/gp/mrpm/mrpm602/public/bin/gmkpack.6.2.3/aux
#

sub mk_comp {

  # modules paths (only if GMKFILE is SUN4)

  if ( $GMKFILE eq 'SUN4' ) {
    @MOD_PATH = grep { $_ =~ /module/ } ( split /\s+/, $INC_PATH );
    map { $_ = "-M$MKTOP/$_" } @MOD_PATH;
  }


}

