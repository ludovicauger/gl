#!/usr/bin/perl -w
#
# quick&dirty tool to convert VARBC files from version 5 to version 6
#
# by antonin.bucanek@chmi.cz and alena.trojakova@chmi.cz
# Added GNSS massage, ulf.andrae@smhi.se
#

my @order= (
'pdate',
'class',
'key',
'label',
'ndata',
'npred',
'predcs',
'param0',
'params',
'hstgrm',
'predxcnt',
'predmean',
'predxcov') ;


# input arguments
if ( $#ARGV != 0 ) {
  die "\nUsage: $0 VARBC-file\n\n"
} else {
  die "Input file $$ARGV[0] does not exist!\n" if ( ! -f $ARGV[0] );
  $input=$ARGV[0];
}

my $oldfile="$input.v5" ;
my $newfile="$input" ;

# Check if GNSS should be included or not
$skip_sfc = ( $ENV{GNSS_OBS} eq 0 ) or $skip_sfc=0;

system("mv -v $input $oldfile");

my @idlist = () ;
my %data = () ;

$outfile="part1";
open(OUT,">$outfile") or die "Can't open output file $output\n";
open(IN,$oldfile) or die "Can't open input file $oldfile\n";

# Scan file and split into two parts
while ( defined($line=<IN>) ) {
  
  # change version number
  $line =~ s/VARBC_cycle\.version005/VARBC_cycle\.version006/gi; 
  if ( $line =~ /numpreds/ ) {
    close OUT;
    $outfile="part2";
    open(OUT,">$outfile") or die "Can't open output file $output\n";
  }
  else {
    print OUT $line;
  }
}
close IN;
close OUT;

open(PART1, 'part1') or die "Can't open file: part1 \n";
open(PART2, 'part2') or die "Can't open file: part2 \n";
open(VARBC, ">$newfile") or die "Can't open file: varbc.out \n";

# Special handling of the first 3 lines
@header = ();
for($i=0; $i<3; $i++){
  $radek = <PART1>;
  push(@header,$radek);
  #print VARBC $radek; 
  # MINI    20180606       60000
  $dat=$2 if ($radek =~ /(MIN1|MINI)\s+(\d+)/ );
}

# Load part1 data into hash
while ($radek = <PART1> ){
     chomp ($radek);
     ($key,$tmp) = split('=',$radek) ;
    #print "$radek\n";
     if ($radek=~ /ix/){
       $id=$radek;
       push(@idlist,$radek);
        $data{$id}{'pdate'} = "pdate=$dat" ;
     }elsif ($radek=~ /key=(.*)110128(.*)/){
       # Massage GNSS data
       $stn  = substr $radek, 4, 8;
       $type = substr $radek, 12, 3;
       $no   = substr $radek, 15, 3;
       $pp   = substr $radek, 18, 1;
       $radek="key=${stn}   ${type}${no}       ${pp}  NULL";
       $data{$id}{$key}=$radek;
     }else{
       #push(@{$data{$id}},$radek);
       $data{$id}{$key}=$radek;
     }
}  
close(PART1);

# Load part2 data into hash
while ($radek = <PART2> ){
     chomp ($radek);
     ($key,$tmp) = split('=',$radek) ;
     if ($radek=~ /ix/){
       $id=$radek;
     }else{
       $data{$id}{$key}=$radek;
     }
}  
close(PART2);

# Check and count data 
# This is since we exclude GNSS at the moment
$tpred=0;
$tidx=0;
for($i=0; $i<@idlist; $i++){
  $is_sfc = ( $data{$idlist[$i]}{'class'} =~ /sfcobs/) ;
  unless ( $is_sfc && $skip_sfc ) {
   $tidx++ ;
   ($key,$npred) = split('=',$data{$idlist[$i]}{'npred'});
   $tpred += $npred ;
  }
}

# Output
print VARBC $header[0];
print VARBC $header[1];
print VARBC "     $tidx      $tpred\n";

$j=0;
for($i=0; $i<@idlist; $i++){
  $is_sfc = ( $data{$idlist[$i]}{'class'} =~ /sfcobs/) ;
  unless ( $is_sfc && $skip_sfc ) {
   $j++ ;
   print VARBC "ix=$j\n";
   foreach (@order){
    print VARBC "$data{$idlist[$i]}{$_}\n";
   }
  }
}

close(VARBC);

system("rm -f part1 part2");

exit 0;
