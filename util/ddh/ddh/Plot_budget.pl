#!/usr/bin/perl -w

$DIR=$ARGV[0] or die "Please give an input directory \n";
chdir $DIR or die "Could not go to $DIR\n";

 # Find the files
 @FF = grep /\.dta/, &get_dir;
 @FF = grep /b1/, @FF;
 $I=1;
 $F="plot";
 foreach ( @FF ) {
	 @XX=split('\.',$_);
	 print " Add $_ \n";
	 $F=$F." "."\"$_\" using 2:1 title \"$XX[3]\" with lp lt $I lw 6,";
	 $BUDGET=$XX[1];
	 $FILE=$XX[2];
	 $I++ ;
 }
 $F=$F."xxx";
 $F=~ s/,xxx//g;

 @FF = grep /\.doc/, &get_dir;
 @FF = grep !/zb1/, @FF;
 $IFILE = "$FF[0]";
 open IFILE, "< $IFILE" ;
 while (<IFILE>) {
	 if ( $_=~/UNITE/ ) { 
		 chomp ;
		 s/#//;
		 s/UNITE=//;
		 $UNIT=$_ ;
	 };
 };
 # Create the gnuplot call
 $OFILE="pfil";
 $PFILE="${BUDGET}_budget";
 open OFILE, "> $OFILE" ;
 print OFILE "set key below \n"; 
 print OFILE "set grid\n";
 print OFILE "set terminal postscript portrait color 20\n";
 print OFILE "set output '$PFILE.ps'\n";
 print OFILE "set title \"$BUDGET budget for $FILE \" \n";
 print OFILE "set ylabel 'hPa'\n";
 print OFILE "set xlabel '$UNIT'\n";
 print OFILE "$F\n";
 print OFILE "exit\n";

 # Call gnuplot
 system("gnuplot < pfil");
 system("[[ -s $PFILE.ps ]] && convert $PFILE.ps $PFILE.png");

 ##############
 sub get_dir {

  opendir MYDIR, "." ;
  local @FILES = grep !/^\.\.?/, readdir MYDIR ;
  #@FILES = grep /\.dta/, @FILES ;
  close MYDIR ;
  return @FILES ;
  };
