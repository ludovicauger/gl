#!/usr/bin/perl  -I/home/khatib/bin/gmkpack.6.3.1beta4/aux
#

sub mk_comp {

  # modules paths (only if GMKFILE is SUN4)

  if ( $GMKFILE eq 'SUN4' ) {
    @MOD_PATH = grep { $_ =~ /module/ } ( split /\s+/, $INC_PATH );
    map { $_ = "-M$MKTOP/$_" } @MOD_PATH;
  }


}

