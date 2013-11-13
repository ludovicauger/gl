#!/usr/bin/env perl
#!/usr/bin/perl -w

use warnings;
#
# Create vmr input for display of corrected and uncorrected radiosondes.
# Ulf Andrae, 2003
#

use strict ;

#
my $MYHOUR      = $ENV{MYHOUR};
my $EXPVER      = $ENV{EXPVER};
my $YYYY        = $ENV{YYYY};
my $ERAPRODUCTS = $ENV{ERAPRODUCTS};
my $PLOT_DIR    = "$ERAPRODUCTS/$EXPVER/rsbias/latest_".$MYHOUR ;
my $i ;


my $FILE1="$ERAPRODUCTS/$EXPVER/web/rsbias_".$MYHOUR."_".$YYYY.".vmr";
open FILE1, "> $FILE1" ;

my @groups ;
my @corrected_id;
my @uncorrected_id;
my @corrected;
my @uncorrected;
my @cflag;

# List directory

opendir MYDIR, "$PLOT_DIR"  ;
my @files = grep !/^\.\.?/, readdir MYDIR ;
@files = grep /\.ps/, @files ;
closedir MYDIR ;

foreach my $file ( @files ) {

my @tmp = split /\./, $file ;
my $group = shift @tmp;
@groups = ( @groups , $group );

print FILE1 <<EOF;
input:
path        =       $PLOT_DIR/$file
content     =       group($group)
scale       =       90
rotate      =       90

EOF

} ;

@groups = sort @groups ;

my $FILE="$PLOT_DIR/outstat_".$MYHOUR."_12" ;

open FILE, "< $FILE", or die " Could not open $FILE \n" ;

$i = 1;
$a = 0;
my $c = 0;
my @names ;
my $line; 

while ( $i <=4  ) { $line = <FILE> ; $i++ ; };
my $imax = 0;
$i = 1;
while ( $line = <FILE> ) {
   if ( $i == 1) { 
      #print "TEST:$i,$line \n";
      my @line = split /    /, $line ;
      $c = pop @line;
      $a = pop @line;
      $imax = 18 + $a ;
      pop @line;
      if ( $a > 1 ) {
         $imax++ ;
         #print "1NAME:$i,$a @line \n";
         my $name = join(' ',@line); $name =~ s/  //g ; $name =~ s/,/ /g ; @names = ( @names, $name ) ;
         @cflag = ( @cflag, $c ) ;
      } else {
         $line = <FILE> ;
         @line = split /    /, $line ;
         pop @line;
         pop @line;
         pop @line;
         #print "2NAME:$i, @line \n";
         my $name = join(' ',@line); $name =~ s/  //g ; $name =~ s/,/ /g ; @names = ( @names, $name ) ;
         @cflag = ( @cflag, $c ) ;
      } ;

      #print "IMAX:$imax \n";
   };
          
   $i++ ; 
   if ( $i == $imax) { $i=1 };
};

close FILE ;

$i = 0;
foreach my $group ( @groups ) {

   $i = $group - 1 ;

   if ( $cflag[$i] == 0 ) { 
      @uncorrected    = (  @uncorrected    , $names[$i] ) ;
      @uncorrected_id = (  @uncorrected_id , $group ) ;
   } else {
      @corrected      = (  @corrected      , $names[$i] ) ;
      @corrected_id   = (  @corrected_id   , $group ) ;
   };

$i++ ;

};

my $corrected      = join ",", @corrected ; 
my $corrected_id   = join ",", @corrected_id ; 
my $uncorrected_id = join ",", @uncorrected_id ; 
my $uncorrected    = join ",", @uncorrected ; 

if ( grep /[0123456789]/, @uncorrected_id ) {

print FILE1 <<EOF;
folder:
path = $EXPVER

folder:
path = $EXPVER/$YYYY

folder:
path = $EXPVER/$YYYY/rsbias
title = Radiosonde bias

product:
parent      = $EXPVER/$YYYY/rsbias
name        =    rs_u_$MYHOUR
title       =    Expver $EXPVER: Radiosonde bias uncorrected categories at $MYHOUR
long_title  =    Expver $EXPVER: Radiosonde bias uncorrected categories at $MYHOUR
content     =    group($uncorrected_id)
group_text  = $uncorrected
group_kind  = popup_axis
help        = <p>To be completed.</p>
EOF

};


if ( grep /[0123456789]/, @corrected_id ) {

print FILE1 <<EOF;
product:
parent      = $EXPVER/$YYYY/rsbias
name        =    rs_c_$MYHOUR
title       =    Expver $EXPVER: Radiosonde bias corrected categories at $MYHOUR
long_title  =    Expver $EXPVER: Radiosonde bias corrected categories at $MYHOUR
content     =    group($corrected_id)
group_text  = $corrected
group_kind  = popup_axis
help        = <p>To be completed.</p>
EOF
};

close FILE1 ;

