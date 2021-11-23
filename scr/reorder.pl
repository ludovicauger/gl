#!/usr/bin/env perl

 use warnings;

 $FILE1=$ARGV[0] ;

 open FILE1, "< $FILE1" or die " Could not open file $FILE1 \n" ;

 while ( <FILE1> ) { 

    chomp ;
    s/ $// ;

    if ( $_ =~ /\&/ ) { 
       $FILE = $_ ;
       $FILE =~s/&// ;
       open FILE, "> $FILE" ;
    } ;

    print FILE "$_\n";

 } ;

 exit ;
