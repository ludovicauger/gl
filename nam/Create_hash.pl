#!/usr/bin/perl -w

 #
 # Scan a directory with namelists and create hashes
 #
 # Ulf Andrae, SMHI
 #


 # Include old empty hash if available
 eval { require "empty.pm" };
   if ( $@ ) { %empty = () ; } ;

 $namdir=$ARGV[0] or die "Please give a namelist directory\n";
 $namdir =~s/\/$// ;

 print "Create namelist hash for $namdir \n";

 @DIRS = &get_files ;

 foreach $DIR ( @DIRS ) {

    @CONFIG=(@CONFIG,$DIR) ;

    $FILE=$namdir."/".$DIR ;
 
    open FILE, "< $FILE" or die " Could not open file $FILE \n" ;

     print "Scan $FILE \n";

    while ( <FILE> ) { 

       chomp ;
       s/ $// ;

       if ( $_ =~ /&/ ) {

          # New namelist entry

          $_ =~s/&// ;
          $namelist = $_ ;
          $namelist =~s/ //g ;
          ${$DIR}{$namelist}{'hash_is_active'} = 1 ;

       } elsif ( $_ =~ /\// ) { 
       } elsif ( length $_ == 0 ) { 
       } else {

          # Add a namelist value

          ($key,$value) = split('=',$_);
 
          $value =~ s/^ //;
          $value =~ s/ $//;
          
          $key =~s/ //g ;
          $value =~s/\'/\\\'/g ;
          ${$DIR}{$namelist}{$key} = $value ;

       } ;

    } ;

    close FILE ;

 } ;

print "Create namelist hash $namdir.pm \n";

open OUT, "> $namdir.pm" or die "Could not open $namdir.pm \n" ;

foreach $config (@CONFIG) { 

   print OUT "\n \n# MY OPTION $config \n";
   print OUT "\%${config}=(\n";

   for $key ( sort keys %${config} ) {

     # Remove active flag to be able to find the empty namelists
     delete ${$config}{$key}{'hash_is_active'} ;

     if ( keys %{ ${$config}{$key} } ge 1 ) {
  
       # Print full namelist
       print OUT " $key=>{\n";
       for $role ( sort keys %{ ${$config}{$key} } ) {
          print OUT "  '$role' => \'${$config}{$key}{$role}\',\n";
       } ;
       print OUT " },\n";
     } else {
       # Remember empty namelist
       ${empty}{$key} = 1;
     } ;
   } ;
   print OUT ");\n \n \n";
} ;

close OUT ;

print "Create updated empty namelist hash ${namdir}_empty.pm for $namdir \n";

open OUT, "> ${namdir}_empty.pm" or die "Could not open ${namdir}_empty.pm \n";

# Print empty namelists
print OUT " # MY OPTION empty \n";
print OUT "\%empty=(\n";

for $key ( sort keys %{empty} ) {
   print OUT "$key=>{\n";
   print OUT " },\n";
} ;
print OUT ");\n" ;
close OUT ;
  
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
