#!/usr/bin/perl -w 

%expand = (
  odb_stuff => 'odb:VARBC:sqlite:bdstrategy',
  verif => 'vobs:vfld',
  fg => 'fg:VARBC',
 );

$ARSTRATEGY=$ENV{ARSTRATEGY} ;
$ARSTRATEGY =~ s/( ){1,}//g ;

$ar = "" ;
@ar = () ;

foreach $tgt (split(':',$ARSTRATEGY)) {
  if ( $tgt =~ /\[|\]/ ) {
    ($filetype,$process) = split('_',$tgt) ;
      $filetype =~ s/[\[\]]//g ;
      $process =~ s/[\[\]]//g ;
      foreach $ft (split('\|',$filetype)) {
       foreach $pr (split('\|',$process)) {
        $tgt="${ft}_${pr}";
        $tgt = $expand{$tgt} if (exists($expand{$tgt})) ;
        push @ar,"${tgt}" ;
       }
      }
  } else {
    $tgt = $expand{$tgt} if (exists($expand{$tgt})) ;
    push @ar,$tgt;
  }
}
$ar = join (':',@ar);
print "$ar\n";
