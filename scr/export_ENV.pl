#!/usr/bin/perl

# Dump environment (in shell syntax), but exclude some variables
# Ole Vignes, 19.12.2011

@exclude = ( 'LOGNAME','USER','TMPDIR','SCRATCHDIR','TRUESCRATCHDIR',
	     'HISTFILE','TRUE_TMPDIR','DISPLAY','X11COOKIE','PS1','PWD',
	     'SHELL','SHLVL','HOST','HOSTNAME','HOSTPROMPT' );

$out = shift or die "Usage: $0 outputfile\n";
$env = "_mSMS_env" ;
open(OUT,">$out") or die "Could not write: '$out'\n";
open(ENV,">$env") or die "Could not write: '$env'\n";

for $var ( sort keys %ENV ) {
   next if ( grep /^$var$/, @exclude );
   next if ( $var =~ /\(\)$/ );   # exclude functions
   print OUT "export $var=\"".$ENV{$var}."\"\n";
   print ENV "\$ENV{$var}='$ENV{$var}';\n";
}

close(OUT);
close(ENV);
