#!/usr/bin/perl -w

 $namdir=$ARGV[0] or die "Please give a directory\n";

 @DIRS = &get_files ;

 foreach $DIR ( @DIRS ) {

    $MYOPT = $DIR;
 
    print "\n \n# MY OPTION $MYOPT \n";
    print "\%${MYOPT}=(\n";

    $FILE=$namdir."/".$DIR ;
 
    open FILE, "< $FILE" or die " Could not open file $FILE \n" ;

    while ( <FILE> ) { 

       chomp ;
       s/ $// ;

       if ( $_ =~ /&/ ) {

          $_ =~s/&// ;
          print "$_=>{\n";

       } elsif ( $_ =~ /\// ) { 

         print "},\n";

       } elsif ( length $_ == 0 ) { 
       } else {

          ($key,$value) = split('=',$_);
          $len = length $_  ;
          $key =~s/ //g or die " $FILE : $len STRANGE $_ \n";
          $value =~s/\'/\\\'/g ;
          print "'$key' => \'$value\',\n";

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
