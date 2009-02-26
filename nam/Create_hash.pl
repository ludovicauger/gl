#!/usr/bin/perl -w

 $namdir=$ARGV[0] or die "Please give a directory\n";

 @DIRS = &get_files ;

 foreach $DIR ( @DIRS ) {

    $MYOPT = $DIR;
    $MYOPT =~s/\./_/ ;
 
    print "\n \n# MY OPTION $MYOPT \n";
    print "\%${MYOPT}=(\n";

    $FILE=$namdir."/".$DIR ;
 
    open FILE, "< $FILE" or die " Could not open file $FILE \n" ;

    while ( <FILE> ) { 

       chomp ;
       s/ $// ;

       if ( $_ =~ /&/ ) {

          $_ =~s/&// ;
          $_ =~s/ // ;

          if ( $_ =~ /\//) {
             $_ =~s/ // ;
             $_ =~s/\/// ;
             print "$_=>{\n";
             print "},\n";
          } else {
             print "$_=>{\n";
          };

       } elsif ( $_ =~ /\// ) { 

         print "},\n";

       } elsif ( length $_ == 0 ) { 
       } else {

          ($key,$value) = split('=',$_);
          $key =~s/ //g ;
          chomp $value ;
          $value =~s/ //g;
          $value =~s/\'/\\\'/g ;
          $value =~s/,$//g;
          print "'$key' => \'$value,\',\n";

       } ;

    } ;

 print ");\n \n \n";

 close FILE ;

 } ;

#######################
sub get_dir {

 opendir MYDIR, "nam";
 local @FILES = grep !/^\.\.?/, readdir MYDIR ;
 #@FILES = grep /dir_/, @FILES ;
 close MYDIR ;
 local @F ;
 foreach ( @FILES ) { if ( -d $_ ) { @F = (@F,"$_") ; }; };
 @F = sort @F ;
 return @F ;
};
#######################

#######################
sub get_files {

 opendir MYDIR, $namdir;
 local @FILES = grep !/^\.\.?/, readdir MYDIR ;
 close MYDIR ;
 @FILES = sort @FILES ;
 return @FILES ;
};
#######################
