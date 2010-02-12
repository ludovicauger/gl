#!/usr/bin/perl -w

 require "empty.pm" or %empty = () ;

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

          $_ =~s/&// ;
          $namelist = $_ ;
          $namelist =~s/ //g ;

       } elsif ( $_ =~ /\// ) { 
       } elsif ( length $_ == 0 ) { 
       } else {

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
     if ( keys %{ ${$config}{$key} } ge 1 ) {
  
       print OUT " $key=>{\n";
       for $role ( sort keys %{ ${$config}{$key} } ) {
          print OUT "  '$role' => \'${$config}{$key}{$role}\',\n";
       } ;
       print OUT " },\n";
     } else {
       ${empty}{$key} = 1;
     } ;
   } ;
   print OUT ");\n \n \n";
} ;

close OUT ;

print "Create updated empty namelist hash empty_$namdir.pm for $namdir \n";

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
