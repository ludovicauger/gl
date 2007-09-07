#!/usr/bin/perl -w
#
#   reformat the dobstat ascii output files to get timeseries of the
#   obs data usage charts (statkind=3 only, first item only)
#   To customize the output, edit the end of the script.
#                              F.Bouttier ECMWF Apr 99
#
#   Method: argument1: a stat$EXPVER$YYYYMMDDHH file
#     Loop on all files with same expver in ls order:
#       Make list @lsdates of dates
#       For each statdef, extract keystat=comment\area\item1\instrum\flagfilt
#       Make assoc array %keydates of date1/date2/... for each keystat
#       Make assoc array %statindex of index for each keystat
#       Make assoc array %nblayer of number of layers for each keystat
#       Make assoc array %stats of data for each keystat/date :
#         ntot/npas/nblk/nfai/nuse/nvqc/
#         mintot/maxtot/avgtot/rmstot/minuse/maxuse/avguse/rmsuse
#      
#       Then write timeseries in .y files for domagdate to plot
#              
$dbug=0; # set this to 1 if you want debugging output
$monrad=1; # set this to 1 if you want to monitor radiances per channel
$real="[0-9.E+\-]*" ;   # pattern that matches any number
# Parse and check arguments
($#ARGV != 0) &&  die ("usage: ",$__FILE__," ObstatAsciiFile\n",
                        " will loop on all files with same expver",
                        " to create timeseries of statistics.\n") ;
$inifile=$ARGV[0];
chop($filedir=`dirname $inifile`); print "directory=",$filedir,"\n" ;
chop($filename=`basename $inifile`); print "filename=",$filename,"\n" ;
$curfile=$filedir . '/' . $filename ; ( -T $curfile ) || 
       die "Error - $curfile is not a text file.\n" ;
( $filename =~ /^stat(....)[0-9]{10}$/ ) || 
       die "Error - filename pattern be statxxxxYYYYMMDDHH.\n" ;
$expver=$1 ; print "expver=",$expver,"\n" ;
# Make list of files with same expver
$dbug && print "filedir=",$filedir," expver=",$expver,"\n";
chop(@lsfiles=`ls -1 $filedir/stat${expver}[0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9]`);
$dbug && print @lsfiles,"\n";
print "There are ",1+$#lsfiles," files to process\n";
( $#lsfiles < 1 ) && die "Error, cannot find a list of files ???\n";
$prefix=$filedir . "/stat" . $expver ;
# Convert list of files into list of dates
for ( $idx=0 ; $idx<1+$#lsfiles ; $idx++ ) {
  $dbug && print "idx=",$idx," lsfiles=",$lsfiles[$idx],"\n";
  $lsdates[$idx]=substr($lsfiles[$idx],-10);
}
print "  first date : ",$lsdates[0],"\n";
print "   last date : ",$lsdates[$#lsdates],"\n";
# Loop on files using the date list
print "\n";
foreach $curdate (@lsdates) { 
#foreach $curdate (@lsdates[0..4]) { 
  $curfile=$prefix . $curdate;
  print "Processing date=",$curdate,"\n";
  # Scan file contents
  open(IN,$curfile) || die "cannot open input file.\n";
  $where=-1;       # 0 when in statdef, 1 if in item 1, -1 otherwise
  $statidx=-999;   # index of softstat in file
  LOOPFILE: while (<IN>) {
    $dbug && print "processing line ",$.," where=",$where,"\n" ;
    ########################################################################
    # Extract stat definition to make statdef key string
    if (/^BEGIN STATDEF *([0-9]*)/) { 
      ($where == -1) || die "Error, misplaced statdef block opening.\n";
      if ($1 ne "") {$statidx=$1;} 
               else {$statidx=-999; warn "Warning: unindexed statdef.\n";}
      $where=0; $statkind=-999;
      $dbug && print "opened statdef block no.",$statidx,"\n";
      next LOOPFILE; 
    }
    if ($where == 0) {                # build statdef key when in STATDEF block
      if (/^comment= '(.+)'/ ) { $statdef=$1; 
                                 $statdef =~ tr/\\/ /; }  #protect against \
      if (/^statkind= +(.+)/)  { $statkind=$1; 
                                 $statdef .= '\\' . $1; }
      if (/^areaNSEW= +(.+)/)  { $area=$1;
                                 $area =~ s/\s*$// ;   # kill final spaces
                                 $area =~ s/\s+/_/g ;   # map remaining spaces
                                 $statdef .= '\\' . $area; }
      if (/^types= +([0-9]+)/) { $statdef .= '\\' . $1; } #pick 1st type only
      if (/^params= +([0-9]+)/) { $statdef .= '\\' . $1;  #pick 1st param only
                                  $param=$1; }
      if (/^items= +([0-9]+)/) { $statdef .= '\\' . $1; }  #pick 1st item only
      if (/^instrument= +([0-9]+)/)  { $statdef .= '\\' . $1; }
      if (/^flagfilter= +([0-9]+)/)  { $statdef .= '\\' . $1; }
    }
    if (/^END STATDEF$/) {
      ($where == 0) || die "Error, misplaced statdef block closing\n";
      $where=-1;
      $dbug && print "statdef no.",$statidx," key=",$statdef,"\n";
      if ( ($statkind == 4) || ($statkind == 5) )  # trash unsupported keys
        { $statdef="unsupported" ; next LOOPFILE; }
      if (defined($keydates{$statdef}))
        { $keydates{$statdef} .= ':' . $curdate ; } # add new date
      else 
        { $keydates{$statdef}=$curdate; }   #record first date for this statdef
      if ($statidx!=-999) {
        if ($statidx<1000) {$statidx= "0" . $statidx ;}
        if ($statidx<100) {$statidx= "0" . $statidx ;}
        if ($statidx<10)  {$statidx= "0" . $statidx ;}
        # record position of statdef if defined
        if ($statidx!=-999) {
          $statindex{$statidx}=$statdef; $nblayer{$statidx}=1; } #default nblay
      }
      next LOOPFILE;
    }
    # Extract stat values for the first item
    if (/^BEGIN STATITEM  1$/) {
      ($where == -1) || die "Error, misplaced statitem block opening.\n";
      ($statdef eq "unsupported" ) && next LOOPFILE ;  # skip unsupported stats
      ($statdef eq "") && die "Error, no statdef for opened statitem.\n";
      $where=1;
      ########################################################################
          # process stats of type 1 = vertical profile (average all levels)
      if ( $statkind == 1) { 
        #parse vertical profile: average all levels
        $buf=<IN>; $buf=<IN>; $buf=<IN>; # trash 2 comment lines
        $pop=0. ; $min=99999. ; $max=-99999. ; $sum=0. ; $sum2=0. ;
        while ($buf =~ 
   /^ *(${real}) *(${real}) *(${real}) *(${real}) *(${real}) *(${real}) *$/) {
          $coord=$1 ; $pop=$pop+$2 ; $sum=$sum+$5*$2 ; $sum2=$sum2+($6**2)*$2 ;
          if ( $3 < $min ) { $min=$3 ; }
          if ( $4 > $max ) { $max=$4 ; }
          $dbug && print "readline:",$1,"|",$2,"|",$3,"|",$4,"|",$5,"|",$6,"\n";
          $buf=<IN>;
          if ( $monrad && $param == 12062 ) {  # remember all channels
             $bufrad[$coord]=join('/',($2,$3,$4,$5,$6));}
        }
        $dbug && print "pop=",$pop," sum=",$sum," sum2=",$sum2,"\n";
        $dbug && print " min=",$min," max=",$max,"\n";
        if ( $pop>0. ) { $avg=$sum/$pop ; $rms=sqrt($sum2/$pop) ; }
        else { $avg=0. ; $rms=0. ; }
        $dbug && print "avg=",$avg," rms=",$rms,"\n";
        $dbug && print "exit on:",${buf};
        $numbers=join('/',($pop,$min,$max,$avg,$rms) );
        $dbug && print "statdef=",$statdef,"   date=",$curdate,"\n";
        $dbug && print "data=",$numbers,"\n";
        #
        # record the data
        $bigkey=$statdef . '@' . $curdate ;  #composite key of statdef and date
        if (defined($stats{$bigkey})) {
          warn "Warning - same stat 1 found twice, using only 1st occurence.\n";
        } else {
          $stats{$bigkey}=$numbers;
        }
        # record the per-channel radiance monitoring data
        if ( $monrad && ( $param == 12062 ) ) { 
          $maxcoord=$coord;
          for ($ichan=1 ; $ichan<=$maxcoord ; $ichan++) {
            #print "radiance channelno=",$ichan," vals=",$bufrad[$ichan],"\n";
            $bigkey=$statdef . '\\' . $ichan . '@' . $curdate ;
            #print "radiance key=",$bigkey,"\n";
            $stats{$bigkey}=$bufrad[$ichan];
          }
          $nblayer{$statidx}=int($maxcoord); # for radiances, 1 layer per chanl
        }
        # terminate block parsing
        if ( !( ${buf} =~ /^END STATITEM  1$/ ) ) { 
          print "offending line=",${buf},"\n";
          die "Error, statitem block closing not found.\n";
        }
        $where=-1; $statdef=""; $param=0;  # undefine statdef
      ########################################################################
         # process stats of type 2 = histogram
      } elsif ( $statkind == 2) {
        #parse histogram: only retain global stats
        $buf=<IN>; $buf=<IN>; $buf=<IN>; # trash 2 comment lines
        @statot=split(/ +/,$buf); shift(@statot);
        $numbers=join('/',(@statot) );
        $dbug && print "statdef=",$statdef,"   date=",$curdate,"\n";
        $dbug && print "data=",$numbers,"\n";
        $buf=<IN>; $buf=<IN>; # trash 1 comment line and histogram values
        while ($buf =~ /^ *(${real}) *(${real}) *(${real}) *(${real}) *$/) {
          $buf=<IN>;
        }
        #
        # record the data & terminate block  parsing
        $bigkey=$statdef . '@' . $curdate ;  #composite key of statdef and date
        if (defined($stats{$bigkey})) {
          warn "Warning - same stat 2 found twice, using only 1st occurence.\n";
        } else {
          $stats{$bigkey}=$numbers;
        }
        if ( !( ${buf} =~ /^END STATITEM  1$/ ) ) {
          print "offending line=",${buf},"\n";
          die "Error, statitem block closing not found.\n";
        }
        $where=-1; $statdef=""; $param=0;  # undefine statdef
      ########################################################################
         # process stats of type 3 = usage summary
      } elsif ( $statkind == 3 ) {    #parse usage report text (14 numbers)
        $buf=<IN>; $buf=<IN>; $buf=<IN>; chop($buf); # trash 2 comment lines
        @pops=split(/ +/,$buf); shift(@pops);
        $buf=<IN>; $buf=<IN>; chop($buf); # trash 1 comment line
        @statot=split(/ +/,$buf); shift(@statot);
        $buf=<IN>; $buf=<IN>; chop($buf); # trash 1 comment line
        @stause=split(/ +/,$buf); shift(@stause);
        $numbers=join('/',(@pops,@statot,@stause) );
        $dbug && print "data=",$numbers,"\n";
        #
        # record the data & terminate block  parsing
        $dbug && print "statdef=",$statdef,"   date=",$curdate,"\n";
        $bigkey=$statdef . '@' . $curdate ;  #composite key of statdef and date
        if (defined($stats{$bigkey})) {
          warn "Warning - same stat 3 found twice, using only 1st occurence.\n";
        } else {
          $stats{$bigkey}=$numbers;
        }
        $buf=<IN>;
        if ( !( ${buf} =~ /^END STATITEM  1$/ ) ) { 
          print "offending line=",${buf},"\n";
          die "Error, statitem block closing not found.\n";
        }
        $where=-1; $statdef=""; $param=0;  # undefine statdef
      ########################################################################
      } else {    # unsupported statkinds
        $where=-1; $statdef=""; $param=0;
      }
    }
    
  }
}
# complete dump of recorded stats
#$dbug=1 ;
$dbug && print "\n  list of stat keys found and processed:\n";
foreach $statkey (sort keys(%stats)) {
  $dbug && print "statkey=",$statkey,"\n"; #  data=",$stats{$statkey},"\n";
}
# dump of the statdefs only
$dbug && print "\n  list of statdefs found:\n";
foreach $idx (sort keys(%statindex)) {
  $dbug && print "idx=",$idx," statdef=",$statindex{$idx},
                             " nblay=",$nblayer{$idx},"\n";
}
#$dbug=0;
##################################################################
##################################################################
if (1 == 1) {      # output all time series to a file for plotting
  open(OUT,"> stat" . $expver . ".date") || die "cannot open output file.\n";
  print "writing timeseries file: stat",$expver,".date\n";
  print OUT "expver=",$expver,"\n";
  print OUT "#timeseries file generated from obstat files\n";
  print OUT "#supplied directory=",$filedir,"\n";
  print OUT "#supplied filename=",$filename,"\n";
  print OUT "#first date found: ",$lsdates[0],"\n";
  print OUT "# last date found: ",$lsdates[$#lsdates],"\n";
  # use this if you prefer lexicographic sorting:
  # foreach $statdef (sort keys(%keydates)) {  
  foreach $idx (sort keys(%statindex)) {
    $statdef=$statindex{$idx};
    $filename=$statdef ;
    #$filename =~ s/\s/_/ ;    # map spaces to underscore
    #$filename=$filename . ".time" ;
    #print "writing timeseries file: ",$filename,"\n";
    print "writing timeseries: ",$statdef,"\n";
    $layercount=$nblayer{$idx};
    ($layercount>1) && print "  for ",$nblayer{$idx}," layers\n";
    for ($lay=1;$lay<=$layercount;$lay++) {
      #
      #  make header for domagdate labels and legend
      #
      $statext=$statdef;
      $statext =~ s/\\/ /g;   # map backslashes to underscores
      if ($layercount==1) { print OUT "comment=",$statext,"\n"; }
                     else { print OUT "comment=",$statext," layer",$lay,"\n"; }
      $statkind=int( ( split(/\\/,$statdef) )[1] );
      if (($statkind==1) || ($statkind==2) ) {
        print OUT "date               pop      bias         rms      std.dev\n";
      } elsif ($statkind==3) { 
        print OUT "date               pop      ",
              " %used     %black     %failed     %varQC\n"; }
      #
      #  output list of dates and their appropriate stats
      #
      $dbug && print "listdates=",$keydates{$statdef},"\n";
      foreach $date ( split(/:/,$keydates{$statdef}) ) {
        $statkey=$statdef . '@' . $date ;
        if ($layercount>1) { $statkey=$statdef . '\\' . $lay . '@' . $date ;}
        $dbug && print "fetch date=",$date,"\n";
        $dbug && print "statkey=",$statkey,"\n";
        $dbug && print "stat{statkey}=",$stats{$statkey},"\n";
        if (defined($stats{$statkey})) {
          if ( ($statkind==1) || ($statkind==2) ) {
            ($pop,$min,$max,$avg,$rms)=split('\/',$stats{$statkey});
            $stdev=0. ; if ($rms>0) { $stdev=sqrt($rms**2-$avg**2) ;}
            printf OUT ("%10d %11d %11.3g %11.3g %11.3g\n",
                    $date,$pop,$avg,$rms,$stdev);
          } elsif ($statkind==3) {
            ($ntot,$npas,$nblk,$nfai,$nuse,$nvqc,
              $mintot,$maxtot,$avgtot,$rmstot,
              $minuse,$maxuse,$avguse,$rmsuse)=split('\/',$stats{$statkey});
            $pcuse=0.; $pcblk=0.; $pcfai=0.; $pcvqc=0.; # % used, blk, fail, vqc
            if ($ntot>0) { $pcuse=$nuse/$ntot*100. ; $pcblk=$nblk/$ntot*100. ; 
                           $pcfai=$nfai/$ntot*100. ; $pcvqc=$nvqc/$ntot*100. ; }
            printf OUT ("%10d %10d %10.2g %10.2g %10.2g %10.2g\n",
                   $date,$ntot,$pcuse,$pcblk,$pcfai,$pcvqc);
          }
        }
      } # end loop on dates
    } # end loop on layers
  } # end loop on stats
  close(OUT);
  print "written ok timeseries file: stat",$expver,".date\n";
}
##################################################################
##################################################################
if (1 == 0) {      # on-screen output report for the user
print "\n list of statdefs available for selection:\n";
foreach $statdef (sort keys(%keydates)) {
  print "statdef= \'",$statdef,"\',\n";
}
   # please specify here your list of wanted statdefs, quoted and
   # separated by commas, chosen from the above listing
print "\n selected statdef(s):\n";
@wantstats=('profs\2\Globe \11003\9\999\2');
foreach $statdef (@wantstats) {
  print "statdef=",$statdef,"  dates=",$keydates{$statdef},"\n%%%%%%%%\n";
  # print plot header suitable for domagdate to parse.
  #print "comment=Drop-T usage East Coast exp=atgm\n";              # plot title
  print "plot title:\n";
  $statkind=int( ( split(/\\/,$statdef) )[1] );
  if (($statkind==1) || ($statkind==2) ) {
    print "date           total       min       max       bias       rms   \n";
  } elsif ($statkind==3) { print "date      total    used    \n"; }
  # for this statdef, make a table of data usage as a function of time.
  $dbug && print "listdates=",$keydates{$statdef},"\n";
  foreach $date ( split(/:/,$keydates{$statdef}) ) {   # loop on dates
    $statkey=$statdef . '@' . $date ;
    $dbug && print "fetch date=",$date,"\n";
    $dbug && print "found=",$stats{$statkey},"\n";
    #printout of min,mean,bias,rms for statkinds 1 and 2
    
    if ( ($statkind==1) || ($statkind==2) ) {
      ($pop,$min,$max,$avg,$rms)=split('\/',$stats{$statkey});
      printf("%10d %10d %10.2g %10.2g %10.2g %10.2g\n",
             $date,$pop,$min,$max,$avg,$rms)
    # printout of usage for statkind 3
    } elsif ($statkind==3) {
      ($ntot,$npas,$nblk,$nfai,$nuse,$nvqc,
       $mintot,$maxtot,$avgtot,$rmstot,
       $minuse,$maxuse,$avguse,$rmsuse)=split('\/',$stats{$statkey});
      printf("%10d  %9d  %9d \n",$date,$ntot,$nuse);
      #    $fmt="%10d  %9d  %9d  %10.2g\n";
      #    ($ntot == 0) && printf($fmt,$date,$ntot,$nuse,0.);
      #    ($ntot == 0) || printf($fmt,$date,$ntot,$nuse,$nuse/$ntot);
    }
  
  }
  exit
}
}
