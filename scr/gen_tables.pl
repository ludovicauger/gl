#!/usr/bin/env perl

push @INC, ".";

use warnings;
use File::Path ;;

%centres = (
 # Set number if it should be used in paramId 
# eswi => '82' ,
 eidb => '233' ,
 mcoop => '251' ,
 ekmi => '94' ,
 knmi => '99' ,
 met => '88',
) ;


%levtype_map_grib1 = (
 'heightAboveGround' => '105',
 'hybrid' => '109',
 'meanSea' => '102',
 'nominalTop' => '8',
) ;

%levtype_map_grib2 = (
 'heightAboveGround' => '103',
 'nominalTop' => '8',
 'entireAtmosphere' => '1',
 'adiabaticCondensation' => '5',
 'levelFreeConvection' => '14',
 'maxWind' => '6',
 'levelNeutralBuoyancy' => '16',
 'cloudTop' => '3',
) ;

my %ECMWF_ovveride = (
 editionNumber => 2,
 centre => 251 ,
 subCentre => 255,
 interpretationOfNumberOfPoints => 0 ,
);

my %ECMWF_ovveride_grib1 = (
 #editionNumber => 1,
 #centre => 251 ,
 #subCentre => 255,
);

die "Usage: ./gen_tables.pl harmonie_grib1_2_grib2 [ hirlam_grib_2_grib2 other_translations... ]\n" if ( scalar(@ARGV) == 0 ) ;

for my $conf (@ARGV) {

 $houtdir = "../definitions";

 %grib1_table = () ;
 $conf =~ s/\.pm// ;
 eval "use $conf; 1" or die "$conf is not available in @INC";

 @test =('indicatorOfParameter') ;
 # Consistency checks
 $duplicates = 0 ;
 %checked = () ;
 LOOP1 : for $key ( sort keys %harmonie ) {

   $skip = 0 ;
   foreach $test (@test) {
    if  ( exists($harmonie{$key}{$test}) ) {
     $id = $harmonie{$key}{$test} * 1 ;
     if ( $id eq 0 ) {
       print " Non numeric $test for $key $harmonie{$key}{$test} \n" ;
       $skip = 1;
     } 
    } else {
     print " Missing $test for $key \n" ;
     $skip = 1;
    }
   }

   next LOOP1 if ( $skip ) ;
   LOOP2 : for $key2 ( sort keys %harmonie ) {
     next LOOP2 if ( exists($checked{$key}) ) ;
     unless ( $key eq $key2 ) {
       $checked{$key2} = 1 ;
       #die "Missing paramId for $key\n"  unless exists($harmonie{$key}{paramId}) ;
       #die "Missing paramId for $key2\n" unless exists($harmonie{$key2}{paramId}) ;
       if ( &is_equal('paramId') ) {
         print "Duplicated paramId for $key and $key2 $harmonie{$key}{paramId} <-> $harmonie{$key2}{paramId}\n";
         $duplicates = 1;
         die ;
       }

       if ( &is_equal('discipline','parameterCategory','parameterNumber',
                      'typeOfStatisticalProcessing','typeOfLevel',
                      'typeoOfFirstFixedSurface') ) {

           print "Duplicated GRIB2 parameters for $key and $key2\n";
           print "key:$key\n";
           for $var ( sort keys %{ $harmonie{$key} } ) {
                 print "  $var:$harmonie{$key}{$var}\n";
           }
           print "key:$key2\n";
           for $var ( sort keys %{ $harmonie{$key2} } ) {
                 print "  $var:$harmonie{$key2}{$var}\n";
           }
           $duplicates = 1;
           $checked{$key} = 1 ;
       }
 
   }
   }

 }

 die if ( $duplicates ) ;

 # Write the full stuff
 for $centre (keys %centres) { 

  $ECMWF_ovveride{centre} = $centres{$centre};
  #$ECMWF_ovveride_grib1{centre} = $centres{$centre};

  $pgrib1 = "$houtdir/grib1/localConcepts/$centre";
  $pgrib2 = "$houtdir/grib2/localConcepts/$centre";
  #mkpath $pgrib1 or print "Could not create $pgrib1 \n";
  #mkpath $pgrib2 or print "Could not create $pgrib2 \n";

  # Create the specific GRIB1/GRIB2 part
  %grib1=() ;
  %grib2=() ;
  for $key ( sort keys %harmonie ) {
   #die "Could not find shortName for $key\n" unless ( exists($harmonie{$key}{shortName}) ) ;
   die "Could not find name for $key\n" unless ( exists($harmonie{$key}{comment}) ) ;

   if ( exists($harmonie{$key}{indicatorOfParameter}) ) {
    die "Could not find table2Version for $key\n" unless ( exists($harmonie{$key}{table2Version}) ) ;
    $grib1{$key} = {
     indicatorOfParameter => $harmonie{$key}{indicatorOfParameter},
     shortName => $key,
     table2Version => $harmonie{$key}{table2Version},
     name => $harmonie{$key}{comment},
     paramId => $centres{$centre}.$harmonie{$key}{paramId},
    } ;
    if ( exists($harmonie{$key}{unitsg1}) ) {
     $grib1{$key}{units} = $harmonie{$key}{unitsg1} ;
    } elsif ( exists($harmonie{$key}{units}) ) {
     $grib1{$key}{units} = $harmonie{$key}{units} ;
    } else { die "GRIB1 units not set for $key\n"; } 

    @test =('level','typeOfLevel','indicatorOfTypeOfLevel','timeRangeIndicator');
    foreach $test (@test) {
     if ( exists($harmonie{$key}{$test}) ) {
      $grib1{$key}{$test} = $harmonie{$key}{$test};
     }
    }

    $grib1_table{$harmonie{$key}{indicatorOfParameter}} = {
      table2Version => $harmonie{$key}{table2Version},
      shortName => $key,
      name => $harmonie{$key}{comment},
    };
    if ( exists($harmonie{$key}{unitsg1}) ) {
     $grib1_table{$harmonie{$key}{indicatorOfParameter}}{units} = $harmonie{$key}{unitsg1} ;
    } elsif ( exists($harmonie{$key}{units}) ) {
     $grib1_table{$harmonie{$key}{indicatorOfParameter}}{units} = $harmonie{$key}{units} ;
    } else { die "GRIB1 units not set for $key\n"; } 
   } ;

   if ( exists($harmonie{$key}{discipline}) ) {
     die "Could not find name for $key\n" unless ( exists($harmonie{$key}{comment}) ) ;
    $grib2{$key} = {
     name => $harmonie{$key}{comment},
     shortName => $key,
    } ;
    if ( exists($harmonie{$key}{paramId}) ) {
     $grib2{$key}{paramId} = $centres{$centre}.$harmonie{$key}{paramId};
    }
    @test =('discipline','parameterCategory','parameterNumber','shortName','typeOfLevel',
            'level','stepType','typeOfFirstFixedSurface','typeOfSecondFixedSurface',
            'scaleFactorOfFirstFixedSurface',
            'scaledValueOfFirstFixedSurface',
	    'is_aerosol','aerosolType',
            'typeOfStatisticalProcessing') ;
    foreach $test (@test) {
     if ( exists($harmonie{$key}{$test}) ) {
       $grib2{$key}{$test} = $harmonie{$key}{$test};
     }
    }
    if ( exists($harmonie{$key}{unitsg2}) ) {
      $grib2{$key}{units} = $harmonie{$key}{unitsg2};
    } elsif ( exists($harmonie{$key}{units}) ) {
      $grib2{$key}{units} = $harmonie{$key}{units};
    } else { die "GRIB2 units not set for $key\n"; } 

   };
  };
 
  # Write the main tables
  for $type (('name','shortName','units','paramId')) {
    print "\nCreate:$type\n";
    &write_grib1($type) ;
    &write_grib2($type) ;
  } 

  # Write the e.g. 2.82.253.table file
  &write_table ;
  

 };

} ;
 
sub write_grib1() {

 $target = shift ;

 $file = "$pgrib1/$target.def" ;

 print "FILE $file \n";

 open FILE, ">$file" or die "could not open $file \n";
 print FILE "### $model tables ###\n";

 for $key ( sort keys %grib1 ) {
     print FILE "#$grib1{$key}{name}\n";
     print FILE "\'$grib1{$key}{$target}\' = {\n";
     print FILE "         table2Version = $grib1{$key}{table2Version} ;\n";
     print FILE "         indicatorOfParameter = $grib1{$key}{indicatorOfParameter} ;\n";
     @test =('level','indicatorOfTypeOfLevel','timeRangeIndicator') ;
     foreach $test (@test) {
      if ( exists($grib1{$key}{$test}) ) {
        print FILE "         $test = $grib1{$key}{$test} ;\n";
      }
     }
     if ( exists($grib1{$key}{'typeOfLevel'}) and not
          exists($grib1{$key}{'indicatorOfTypeOfLevel'}) ) {
        if ( exists($levtype_map_grib1{$grib1{$key}{'typeOfLevel'}}) ) {
          print FILE "         indicatorOfTypeOfLevel = $levtype_map_grib1{$grib1{$key}{'typeOfLevel'}} ;\n";
        }
     }
     # Write some extra keys to make sure we win over ECMWF
     foreach $key ( sort keys %ECMWF_ovveride_grib1) {
      print FILE "         $key = $ECMWF_ovveride_grib1{$key} ;\n";
   }
     print FILE "        }\n";
 } ;

 close FILE ;

} ;

 
 
 
sub write_grib2() {

 $target = shift ;

 $file = "$pgrib2/$target.def" ;
 print "FILE $file \n";

 open FILE, ">$file" or die "could not open $file \n";
 print FILE "### $model tables ###\n";

 GRIB2 : for $key ( sort keys %grib2 ) {

   unless ( exists($grib2{$key}{discipline}) ) {
    print "Could not find dicipline for $key\n"  ;
    next GRIB2 ;
   }
   unless ( exists($grib2{$key}{$target}) ) {
    print "Could not find $target for $key\n"  ;
    next GRIB2 ;
   }

   print FILE "#$grib2{$key}{name}\n";
   print FILE "\'$grib2{$key}{$target}\' = {\n";
   print FILE "         discipline = $grib2{$key}{discipline} ;\n";
   print FILE "         parameterCategory = $grib2{$key}{parameterCategory} ;\n";
   print FILE "         parameterNumber = $grib2{$key}{parameterNumber} ;\n";
   @test =('level','stepType','typeOfSecondFixedSurface',
           'scaleFactorOfFirstFixedSurface',
           'scaledValueOfFirstFixedSurface',
	   'is_aerosol','aerosolType',
           'typeOfStatisticalProcessing','typeOfFirstFixedSurface') ;
   foreach $test (@test) {
    if ( exists($grib2{$key}{$test}) ) {
      print FILE "         $test = $grib2{$key}{$test} ;\n";
     }
   }
   if ( exists($grib2{$key}{'typeOfLevel'}) and not
        exists($grib2{$key}{'typeOfFirstFixedSurface'}) ) {
      if ( exists($levtype_map_grib2{$grib2{$key}{'typeOfLevel'}}) ) {
        print FILE "         typeOfFirstFixedSurface = $levtype_map_grib2{$grib2{$key}{'typeOfLevel'}} ;\n";
      }
   }
   # Write some extra keys to make sure we win over ECMWF
   foreach $key ( sort keys %ECMWF_ovveride) {
    print FILE "         $key = $ECMWF_ovveride{$key} ;\n";
   }
     print FILE "        }\n";
 } ;

 close FILE ;

} ;

 
 
 
sub write_table() {
 
 my %seen_t2v;
 for my $key ( sort keys %grib1_table ) {
  push @{$seen_t2v{$grib1_table{$key}{table2Version}}}, $key
 }
 
 for my $t2v (keys %seen_t2v) {
  $centreid = $centres{$centre};
  $centreid = $centre unless $centreid;
  $file = "$houtdir/grib1/2.$centreid.$t2v.table";

  print "FILE $file \n";

  open FILE, ">$file" or die "could not open $file \n";

  $done_print = 0;
  for my $key ( sort keys %grib1_table ) {

     if ( $grib1_table{$key}{table2Version} == $t2v ) {
       $ucsn = uc $grib1_table{$key}{shortName} ;
       die "Missing shortName for $key\n" unless exists($grib1_table{$key}{shortName}) ;
       die "Missing name for $key\n" unless exists($grib1_table{$key}{name}) ;
       die "Missing units for $key\n" unless exists($grib1_table{$key}{units}) ;
       print FILE "$key $grib1_table{$key}{shortName} $ucsn $grib1_table{$key}{name} $grib1_table{$key}{units}\n";
       $done_print = 1 ;
     };
  } ;
  print FILE "255 - - Missing\n" if ( $done_print ) ;

  close FILE ;

 } ;
} ;

##########

sub is_equal () {

 @pars = @_;

 $n = 0 ;
 $o = 0 ;
 $i = 0 ;
 $j = 0 ;

 foreach $par (@pars) {
  $i+= 1 if ( exists($harmonie{$key}{$par}) ) ;
  $j+= 1 if ( exists($harmonie{$key2}{$par}) ) ;
  if ( exists($harmonie{$key}{$par}) and exists($harmonie{$key2}{$par}) ) {
   $o += 1 ;
   $n += 1 if ($harmonie{$key}{$par} eq $harmonie{$key2}{$par});
  }
 }

 $self = ( $o > 0 and $n==$o and $i==$j ) ;

 return $self

}

