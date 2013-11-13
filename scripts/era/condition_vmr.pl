#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $EXPVER   = $ENV{EXPVER};
my $PERIOD   = $ENV{MONPERIOD};
my $PWD      = $ENV{PWD};
my $STREAM   = $ENV{STREAM};


$parent= $ARGV[0] or die "$0:  Specify product parent \n";
$folder= $ARGV[1] or die "$0:  Specify product folder \n";

open FOLDER , ">> $folder";

print FOLDER <<EOF;

product:
parent      =    $parent
name        =    condition_${STREAM}_${PERIOD}
long_title  =    Condition numbers and Jb. Expver: $EXPVER  Stream: $STREAM
title       =    Condition numbers and Jb. Expver: $EXPVER  Stream: $STREAM
content = condition(Condition_number_${STREAM})
description = Condition numbers and Jb for $EXPVER ($STREAM)
access = public

input:
path        =        $PWD/condition_number_${EXPVER}_${STREAM}.ps
content     =        condition(Condition_number_${STREAM})
scale       =        85
rotate 	    =        90
  
EOF

close FOLDER;

