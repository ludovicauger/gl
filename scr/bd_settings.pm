sub get_bdcycle {

  if ( $ENV{BDCYCLE} ) {
   # Take what is given by user
   $bdcycle = $ENV{BDCYCLE}
  } else {
   if ( $ENV{BDSTRATEGY} eq 'RCR_operational') {
    $bdcycle = 12;
   }elsif ( $ENV{BDSTRATEGY} eq 'enda') {
    if ( $ENV{DTG} ge 2010010100 ) {
      $bdcycle = 12 ;
    } else {
      $bdcycle = 24 ;
    } ;
   } else {
    # Default case
    $bdcycle  = 06 ;
   } ;
  } ;

  return $bdcycle ;

} ;

###################################################################
sub get_bdoffset {

  if ( $ENV{BDOFFSET} ) {
   # Take what is given by user
   $bdoffset = $ENV{BDOFFSET}
  }elsif ( $strategy eq 'enda' ) {

    # Data used for this is only available at 06/18Z
    if ( $dtg ge 2010010100 ) {
      $bdoffset = 6 ;
    } else {
      $bdoffset = 12 ;
    } ;
  } else {
    # Default case
    $bdoffset = 0 ;
  } ;

  return $bdoffset ;

} ;

1; 
