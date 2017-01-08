#!/usr/bin/perl -w

use File::Path ;;
 #use harmonie_grib1_2_grib2 ;
 #use hirlam_grib1_2_grib2 ;

%centres = (
 # Set number if it should be used in paramId 
 eswi => '82' ,
 eidb => '233' ,
 mcoop => '251' ,
) ;

die "Usage: ./gen_table.pl harmonie_grib1_2_grib2 [ hirlam_grib_2_grib2 other_translations... ]\n" if ( scalar(@ARGV) == 0 ) ;

for $conf (@ARGV) {

 %grib1_table = () ;
 print "$conf \n";
 eval("use $conf" );

 # Consistency checks
 LOOP1 : for $key ( sort keys %harmonie ) {

   $skip = 0 ;
   $id = $harmonie{$key}{paramId} * 1 ;

   if ( $id eq 0 ) {
     print " Missing paramId for $key $harmonie{$key}{paramId} \n" ;
     $skip = 1;
   } 

   $id = $harmonie{$key}{indicatorOfParameter} * 1 ;

   if ( $id eq 0 ) {
     print " Missing indicatorOfParameter for $key $harmonie{$key}{indicatorOfParameter} \n" ;
   } 

   next LOOP1 if ( $skip ) ;
   for $key2 ( sort keys %harmonie ) {
     unless ( $key eq $key2 ) {
       if ( $harmonie{$key}{paramId} eq $harmonie{$key2}{paramId} ) {
         print "Duplicated paramId for $key and $key2 $harmonie{$key}{paramId} <-> $harmonie{$key2}{paramId}\n";
       }
     }
   }

 }

 # Write the full stuff
 for $centre (keys %centres) { 

  $pgrib1 = "grib1/localConcepts/$centre";
  $pgrib2 = "grib2/localConcepts/$centre";
  mkpath $pgrib1 or print "Could not create $pgrib1 \n";
  mkpath $pgrib2 or print "Could not create $pgrib2 \n";

  # Create the specific GRIB1/GRIB2 part
  %grib1=() ;
  %grib2=() ;
  for $key ( sort keys %harmonie ) {

   $grib1{$key} = {
    indicatorOfParameter => $harmonie{$key}{indicatorOfParameter},
    shortName => $harmonie{$key}{shortname},
    table2Version => $harmonie{$key}{table2Version},
    name => $harmonie{$key}{comment},
    units => $harmonie{$key}{units},
    paramId => $centres{$centre}.$harmonie{$key}{paramId},
   } ;

   $grib1_table{$harmonie{$key}{indicatorOfParameter}} = {
     table2Version => $harmonie{$key}{table2Version},
     shortName => $harmonie{$key}{shortname},
     name => $harmonie{$key}{comment},
     units => $harmonie{$key}{units},
   };

   $grib2{$key} = {
    shortName => $harmonie{$key}{shortname},
    name => $harmonie{$key}{comment},
    units => $harmonie{$key}{units},
    paramId => $centres{$centre}.$harmonie{$key}{paramId},
    discipline => $harmonie{$key}{discipline},
    parameterCategory => $harmonie{$key}{parameterCategory},
    parameterNumber => $harmonie{$key}{parameterNumber},
   } ;

  };
 
  # Write the main tables
  for $type (('name','shortName','units','paramId')) {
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

 open FILE, ">>$file" or die "could not open $file \n";
 print FILE "### $model tables ###\n";

 for $key ( sort keys %grib1 ) {
     print FILE "#$grib1{$key}{name}\n";
     print FILE "\'$grib1{$key}{$target}\' = {\n";
     print FILE "         table2Version = $grib1{$key}{table2Version} ;\n";
     print FILE "         indicatorOfParameter = $grib1{$key}{indicatorOfParameter} ;\n";
     print FILE "        }\n";
 } ;

 close FILE ;

} ;

 
 
 
sub write_grib2() {

 $target = shift ;

 $file = "$pgrib2/$target.def" ;
 print "FILE $file \n";

 open FILE, ">>$file" or die "could not open $file \n";
 print FILE "### $model tables ###\n";

 for $key ( sort keys %grib2 ) {
     print FILE "#$grib2{$key}{name}\n";
     print FILE "\'$grib2{$key}{$target}\' = {\n";
     print FILE "         discipline = $grib2{$key}{discipline} ;\n";
     print FILE "         parameterCategory = $grib2{$key}{parameterCategory} ;\n";
     print FILE "         parameterNumber = $grib2{$key}{parameterNumber} ;\n";
     print FILE "        }\n";
 } ;

 close FILE ;

} ;

 
 
 
sub write_table() {

 $target = shift ;

 $file = "grib1/2.$centres{$centre}.253.table";

 print "FILE $file \n";

 open FILE, ">>$file" or die "could not open $file \n";

 $done_print = 0;
 for my $key ( sort { $a <=> $b } keys %grib1_table ) {

     if ( $grib1_table{$key}{table2Version} == 253 ) {
       $ucsn = uc $grib1_table{$key}{shortName} ;
       print FILE "$key $grib1_table{$key}{shortName} $ucsn $grib1_table{$key}{name} $grib1_table{$key}{units}\n";
       $done_print = 1 ;
     };
 } ;
 print FILE "255 - - Missing\n" if ( $done_print ) ;

 close FILE ;

} ;

