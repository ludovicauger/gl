#!/usr/bin/perl -w

 use strict;
 #
 # Configurations for HARMONIE
 #
 # Arguments : [ -c CONFIGURATION_NAME ] [ -d DOMAIN ] [ -l VERTICAL_LEVELS ] [ -h HOST-MODEL ] [ -v VERBOSE ]
 # 
 # Each configuration defines the departure from the default sms/config_exp.h
 # A new experiment will be created and launched 
 #

 # Scan the arguments
 my $config  = "undefined";
 my $domain  = "undefined";
 my $vertlev = "undefined";
 my $confdef;
 my $mode    = 1 ;

 my $n = 0 ;
 while ( <@ARGV> ) {

   if ( /-c/) { $config  = $ARGV[($n + 1)] ;} ;
   if ( /-d/) { $domain  = $ARGV[($n + 1)] ;} ;
   if ( /-l/) { $vertlev = $ARGV[($n + 1)] ;} ;
   if ( /-f/) { $confdef = $ARGV[($n + 1)] ;} ;
   $n++ ;
 } ;

 # The configuration definition module is sent as an argument because we don't here 
 # if it is found in the reference or local check out.
 if (!defined($confdef)){
   print "ERROR: No configuration definition file found!";
   exit;
 }else{
   if ( -s $confdef ){ 
     require("$confdef");
   }else{
     print "ERROR: The file $confdef does not exist!";
     exit; 
   }
 }

 # Get the default HARMONIE configurations
 my %config_defs=&Harmonie_configurations($config,$domain,$vertlev,$mode);

 #
 # Get current revision
 #

 open HM, "< config-sh/hm_rev" or die "cannot open config-sh/hm_rev \n";
 my $hm_rev=<HM>;
 close HM;
 chomp $hm_rev;


 #
 # Copy the host experiment config_exp.h
 #

 my $config_input=$hm_rev."/sms/config_exp.h";
 my $config_output="sms/config_exp.h";
 
 open CI, "< $config_input" or die "cannot open $config_input \n";
 open CO, "> $config_output" or die "cannot open $config_output \n";

 print "\n";
 print " Input $config_input \n";
 print " Output $config_output \n\n";


 #
 # Read the input file and change requested variables
 #

 delete $config_defs{$config}{'description'} ;
 while ( <CI> ) {
   chomp ;
   for my $role ( sort keys %{ $config_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         my @tmp = split(' #',$_) ;
         my @subcheck = split('=',$tmp[0]);
         $subcheck[0] =~ s/^\s+//;
         if ( $role eq $subcheck[0] ) {
            print CO "#OLD: $_\n";
            print " Change $tmp[0] to $role=$config_defs{$config}{$role} \n";
            $tmp[0]="$role=$config_defs{$config}{$role}";
            $_=$tmp[0];
         } ;
      } ;
   };
   print CO "$_\n";
 };

 #
 # Read the input file again and find new settings
 #
 
 seek CI, 0, 0;   #   Move pointer back to start of file
 while ( <CI> ) {
   chomp ;
   for my $role ( sort keys %{ $config_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         my @tmp = split(' #',$_) ;
         my @subcheck = split('=',$tmp[0]);
         $subcheck[0] =~ s/^\s+//;
         if ( $role eq $subcheck[0] ) {
           delete $config_defs{$config}{$role} ;
         } else{
           print " Add new settings $role=$config_defs{$config}{$role} \n";
           print CO "export $role=$config_defs{$config}{$role}\n";
         };
      } ;
   };
 };
 
 close CI ;
 close CO ;

