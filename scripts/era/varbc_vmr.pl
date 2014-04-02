#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $EXPVER  = $ENV{EXPVER};
my $PERIOD  = $ENV{MONPERIOD};
my $PWD     = $ENV{PWD};

$parent= $ARGV[0] or die "$0:  Specify product parent \n";
$folder= $ARGV[1] or die "$0:  Specify product folder \n";

($sattype=$PWD) =~ s/.*\/// ;


opendir MYDIR, $PWD;
@ofiles = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;
@ofiles = grep /_Global_varbc_sat.ps/, @ofiles ;

for ( @ofiles ) {
  chomp;
  ($sat=$_)=~s/_Global_varbc_sat.ps//;
  @at=(@at,$sat) ;
}
@at = sort bystring @at;

$at="";
$ap="";
for (@at) {
  $at=$at.$_.",";
  s/-/_/g ;
  $ap=$ap.$_.",";
}
$at=~s/,$//;
$ap=~s/,$//;


open FOLDER, ">> $folder" ;

print FOLDER <<EOF;

product:
parent      =    $parent
name        =    varbc_${sattype}_$PERIOD
long_title  =    Expver $EXPVER: VarBC $sattype data timeseries. 
title       =    Expver $EXPVER: VarBC $sattype data timeseries. 
content = varbc($ap)
varbc_text = $at
description = Time series of varbc $sattype data statistics
help        = <p>To be completed.</p>
access = public

EOF

for (@ofiles) {

  $this_file=$_;
  s/_Global_varbc_sat.ps// ;
  s/-/_/g ;


  print FOLDER <<EOF;

input:
path        =        $PWD/$this_file
content     =        varbc($_)
scale       =        85
rotate      =        90

EOF

} ;

close FOLDER;

sub bystring { $a cmp $b ;}
