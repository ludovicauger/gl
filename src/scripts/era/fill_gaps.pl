#!/usr/bin/perl -wni

$TSTEP=$ENV{TSTEP};

die "TSTEP is not defined! fill_gaps.pl terminated!\n " unless $TSTEP;
die "TSTEP is zero! fill_gaps.pl terminated!\n " unless $TSTEP>0;

$missing='     0   ';

chomp;
@fields = split;
$cycle=$fields[0]; chomp($cycle);
$nummis=$#fields;

if ($previouscycle) {
  $expectedcycle=`newdate $previouscycle $TSTEP`; chomp($expectedcycle);

  while ($expectedcycle <  $cycle) {
    print $expectedcycle,$missing x $nummis," \n";
    $previouscycle=$expectedcycle;
    $expectedcycle=`newdate $previouscycle $TSTEP`; chomp($expectedcycle);
  }
  if ($expectedcycle >  $cycle) {next};
  print $_,"\n";
  $previouscycle=$expectedcycle;

} else {

  print $_,"\n";
  $previouscycle=$cycle;
}
