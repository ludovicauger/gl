#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $WEBPACKAGE = $ENV{WEBPACKAGE};
my $PERIOD     = $ENV{MONPERIOD};

$scriptdir= $ARGV[0]
  || die "Please specify script directory \n " ;

$folder= $ARGV[1]
  || die "Please specify folder for this web-product \n " ;

$product= $ARGV[2]
  || die "Please specify product for this web-product \n " ;

$vmrdir= $ARGV[3]
  || die "Please specify vmr directory for this web-product \n " ;

if ($ARGV[4]) {
  $title= $ARGV[4];
} else {
  $title=$product ;
}


print "Product: $product \n";
print "Title:   $title \n";
print "Folder:  $folder \n";

$parent = "$WEBPACKAGE/$PERIOD/$product" ;

open FOLDER, "> $folder" ;

print FOLDER <<EOF;

folder:
path = $WEBPACKAGE

folder:
path = $WEBPACKAGE/$PERIOD

folder:
path = $parent
title = $title

EOF

close FOLDER;
 

@args = ($scriptdir.'/'.$product.'_vmr.pl', $parent, $folder);
system (@args) == 0   or die "@args failed \n" ;


-d $vmrdir or mkdir $vmrdir;
@args = ("cp", $folder, "$vmrdir/$folder");
system (@args) == 0   or die "@args failed \n" ;

print " Created vmr file for $product \n" ;

