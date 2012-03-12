#!/usr/bin/perl 

# Find best fitted boundaries in BDPATH
#
# Ulf Andrae, SMHI 2008
#
# Strategies defined are:
#
# available    : Search for available files in BDDIR, try to keep forecast consistency
#                This is ment to be used operationally
# same_forecast: Use all boundaries from the same forecast, start from analysis
# jb_ensemble  : Same as same_forecast but used for JB-statistics generation
# enda         : Same as same_forecast but for ECMWF ENDA data 
#                06 and 18 UTC: same cycle
#                00 and 12 UTC: 6h earlier ENDA data 
# eps_ec       : Like jb_ensemble, but from ECMWF operational EPS runs
# analysis_only: Use only analysises as boundaries
# latest       : Use the latest possible boundary with the shortest forecast length
# RCR_operational : Mimic the behaviour of the RCR runs, ie
#                   12h old boundaries at 00 and 12 and
#                   06h old boundaries at 06 and 18
# simulate_operational :  Mimic the behaviour of the operational runs using ECMWF LBC, ie, 6 hour old boundary.
#
# The output bdstrategy file has the format of 
# NNN|YYYYMMDDHH INT_BDFILE BDFILE BDFILE_REQUEST_METHOD
#
# Where 
# NNN        is the input hour
# YYYYMMDDHH is the valid hour for this boundary
# INT_BDFILE is the final boundary file
# BDFILE     is the input boundary file
# BDFILE_REQUEST_METHOD is the method to the request BDFILE from e.g. MARS, ECFS or via scp
#
# Extended usage
# EXT_BDDIR and EXT_ACCESS can be defined by user
# If we in sms/config_exp.h define and export e.g.
# EXT_BDDIR=smhi:/data/ariv/E11/@YYYY@/@MM@/@DD@/@HH@/E11_@YYYY@@MM@@DD@@HH@00+0@LLL@H00M
# with optional EXT_BDFILE=SOME_FILENAME
# EXT_ACCESS=scp
# We would expect to make an scp of EXT_BDDIR/EXT_BDFILE to BDDIR
# 
# Rules for name convention and access is defined in %rules below.
#
# Alternatively nameing can be given in sms/config_exp.h via BDDIR
# ("+" must be included) e.g.
# BDDIR=/hirlam/RCRa/@YYYY@/@MM@/@DD@/@HH@/fc@YYYY@@MM@@DD@@HH@00+@LLL@md
# With filenames without the "+" you must define and export BDFILE in sms/config_exp.h
#
# Defined rules depending on HOST_MODEL

 %rules = (
   'hir' => {
      INT_SINI_FILE =>$ENV{WRK}.'/SURFXINI.lfi',
      INT_BDFILE =>$ENV{WRK}.'/ELSCF'.$ENV{CNMEXP}.'ALBC@NNN@',
      FC => 'fc@YYYY@@MM@@DD@_@HH@+@LLL@',
      AN => 'an@YYYY@@MM@@DD@_@HH@+@LLL@',
      EXT_ACCESS => 'Access_lpfs -from',
      EXT_BDDIR =>'ec:/hirlam/'.$ENV{BDLIB}.'/@YYYY@/@MM@/@DD@/@HH@',
   },
   'ifs' => {
      INT_SINI_FILE =>$ENV{WRK}.'/SURFXINI.lfi',
      INT_BDFILE =>$ENV{WRK}.'/ELSCF'.$ENV{CNMEXP}.'ALBC@NNN@',
      FC => 'fc@YYYY@@MM@@DD@_@HH@+@LLL@',
      AN => 'fc@YYYY@@MM@@DD@_@HH@+@LLL@',
      EXT_ACCESS => 'MARS_umbrella',
      EXT_BDDIR =>'',
   },
   'ald' => {
      INT_SINI_FILE =>$ENV{WRK}.'/SURFXINI.lfi',
      INT_BDFILE =>$ENV{WRK}.'/ELSCF'.$ENV{CNMEXP}.'ALBC@NNN@',
      FC => 'ICMSH'.$ENV{CNMEXP}.'+0@LLL@',
      AN => 'ANAB1999+0@LLL@',
      EXT_ACCESS => 'Access_lpfs -from',
      EXT_BDDIR => $ENV{ECFSLOC}.':/'.$ENV{USER}.'/harmonie/'.$ENV{BDLIB}.'/@YYYY@/@MM@/@DD@/@HH@',
   },
 ) ;

# Let the rules for alaro and arome be the same as for aladin
$rules{'ala'} = $rules{'ald'} ;
$rules{'aro'} = $rules{'ald'} ;



# Copy environment information

$dtg        = $ENV{DTG};
$starthour  = $ENV{StartHour};
$hh         = $dtg % 100 ;

if ( $ENV{LLMAIN} ) { 
   # Account for shorter forecasts at 06/18 if LLMAIN is set 
   $llshort = sprintf("%02d", $ENV{FCINT}); 
   if ( $hh % 12 ) { $ll = $llshort; } else { $ll = $ENV{LLMAIN}; } 
} else { 
  $ll=$ENV{LL} ; 
} ; 
 
$strategy = $ENV{BDSTRATEGY};
$bdint    = $ENV{BDINT};
$host_model = $ENV{HOST_MODEL};

if ( $strategy eq 'RCR_operational') { $bdcycle  = $ENV{BDCYCLE} or $bdcycle=12;
                              } else { $bdcycle  = $ENV{BDCYCLE} or $bdcycle=06; } ;

if ( ($strategy eq 'jb_ensemble' or $strategy eq 'eps_ec'  or $strategy eq 'enda' ) && $host_model ne 'ifs') { die "$strategy only meaningful for HOST_MODEL=ifs\n"; } ;

$do_search=0;

print " Boundary strategy\n" ;
print "\n";
print "       DTG: $dtg\n";
print "        LL: $ll\n";
print "     BDINT: $bdint\n";
print "   BDCYCLE: $bdcycle\n";
print "  STRATEGY: $strategy\n";
print "     BDDIR: $ENV{BDDIR}\n";
print "    ENSMBR: $ENV{ENSMBR}\n";
if ( $ENV{BDFILE}     ) { 
     $rules{$host_model}{BDFILE}     = $ENV{BDFILE}      ; 
     print "    BDFILE: $ENV{BDFILE}\n";
} ;
print "HOST_MODEL: $ENV{HOST_MODEL}\n";

$rules{$host_model}{BDDIR} = $ENV{BDDIR} ;

# Pick up environment driven rules
$ext_access_changed = 0 ;
if ( $ENV{INT_BDFILE} ) {
   $rules{$host_model}{INT_BDFILE} = $ENV{INT_BDFILE}  ; 
   print "INT_BDFILE: $rules{$host_model}{INT_BDFILE}\n";
} ;
if ( $ENV{EXT_BDDIR}  ) {
   $rules{$host_model}{EXT_BDDIR}  = $ENV{EXT_BDDIR}   ;
   print " EXT_BDDIR: $rules{$host_model}{EXT_BDDIR}\n";
} ;
if ( $ENV{EXT_BDFILE} ) {
   $rules{$host_model}{EXT_BDFILE} = $ENV{EXT_BDFILE}  ;
   print "EXT_BDFILE: $rules{$host_model}{EXT_BDFILE}\n";
} ;
if ( $ENV{EXT_ACCESS} ) {
    $rules{$host_model}{EXT_ACCESS} = $ENV{EXT_ACCESS} ; $ext_access_changed = 1 ;
    print "EXT_ACCESS: $rules{$host_model}{EXT_ACCESS}\n";
 } ;


print "\n# The output bdstrategy file has the format of \n";
print "# NNN|YYYYMMDDHH INT_BDFILE BDFILE BDFILE_REQUEST_METHOD \n";
print "# where \n";
print "# NNN        is the input hour\n";
print "# YYYYMMDDHH is the valid hour for this boundary\n";
print "# INT_BDFILE is the final boundary file\n";
print "# BDFILE                is the input boundary file\n";
print "# BDFILE_REQUEST_METHOD is the method to the request BDFILE from e.g. MARS, ECFS or via scp\n\n";
#

# Create a list of expected boundaries

$write_surf_ini = 1 ;
$first_dtg = 0;
$hh_offset = substr($dtg,8,2) % $bdcycle ;
if ( $strategy eq 'jb_ensemble' && $dtg >= 2010010100 ) { 
   if ( $starthour == 0 || $starthour == 12 ) { 
     $hh_offset = 6;
   } else { 
     $hh_offset = 0;
   } ;
}
if ( $strategy eq 'enda' && $dtg >= 2010010100 ) { 
   $hh_offset = 6;
   if ( $hh == 0 || $hh == 12 ) { 
     $hh_offset = 6;
   } else { 
     $hh_offset = 0;
   } ;
}
if ( $strategy eq 'eps_ec' ) { 
   if ( $starthour == 0 || $starthour == 12 ) { 
      $hh_offset = 0;
   } else { 
      $hh_offset = 6;
   } ;
}
print "# hh_offset is $hh_offset ; DTG is $dtg, hh is $hh \n";

$i         = 0;

for ($i; $i <= $ll + $bdint - 1; $i = $i + $bdint) {

     $nsearch = 0;
  $found_file = 0;

  SEARCH : while ( $found_file eq 0 ) { 

    $int_bdfile = $rules{$host_model}{INT_BDFILE} ;
    $bdpath     = $rules{$host_model}{BDDIR} ;
    $ext_bdpath = $rules{$host_model}{EXT_BDDIR} ;

    SWITCH: {

    if ( $strategy eq 'available' ) { 
       if ( $i == 0 && $nsearch == 0 ) {
          $ii   = $hh_offset ;
          $mdtg =`mandtg $dtg + -$hh_offset`; chop $mdtg;
       } else {
          if ( $nsearch == 0 ) {
             $ii = $ii + $bdint ;
          } else {
             $vdtg =`mandtg $dtg + $i`; chop $vdtg;
             $mdtg =`mandtg $mdtg + -$bdcycle`; chop $mdtg;
             $ii   =`mandtg $vdtg - $mdtg`; chop $ii;
          } ;
       } ;
       $do_search=1;
       last SWITCH;
    }

    if ( $strategy eq 'latest') { 
       $vdtg =`mandtg $dtg + $i`; chop $vdtg;
       $ii   = substr($vdtg,8,2) % $bdcycle ;
       $mdtg =`mandtg $vdtg + -$ii`; chop $mdtg; 
       last SWITCH;
    }

    if ( $strategy eq 'same_forecast' || $strategy eq 'jb_ensemble' ||
	 $strategy eq 'enda' || $strategy eq 'eps_ec' ) { 
       $ii=$i + $hh_offset;
       if ( $first_dtg == 0 ) { $mdtg=`mandtg $dtg + -$hh_offset`; chop $mdtg; $first_dtg=$mdtg} ;
       $mdtg=$first_dtg;
       last SWITCH;
    }

    if ( $strategy eq 'analysis_only') { 
       $ii   = 0;
       $n    = int ($i/$bdcycle) * $bdcycle - $hh_offset ;
       $mdtg = $dtg;
       $mdtg=`mandtg $mdtg + $n`; chop $mdtg; 
       last SWITCH;
    }

    if ( $strategy eq 'simulate_operational') { 
       if ( $first_dtg == 0 ) { 
          $hh_offset = $bdcycle + $hh_offset ;
          $mdtg=`mandtg $dtg + -$hh_offset`; chop $mdtg; $first_dtg=$mdtg ;
       } ;
       $mdtg=$first_dtg;
       $ii=$i + $hh_offset ;
       last SWITCH;
    }

    if ( $strategy eq 'RCR_operational') { 
       if ( $first_dtg == 0 ) { 
          if ( $hh_offset == 0 ) { $hh_offset = $bdcycle ;} else { $hh_offset = 06 } ;
          $mdtg=`mandtg $dtg + -$hh_offset`; chop $mdtg; $first_dtg=$mdtg ;
       } ;
       $mdtg=$first_dtg;
       $ii=$i + $hh_offset ;
       last SWITCH;
    }

    die "No such strategy implemented : $strategy \n";

    }

    if ( $strategy =~ /analysis_only/ && $bdint < $bdcycle ) { die "ERROR: BDCYCLE must be less than BDINT \n\n"; } ;

    
    # Sanity check
    $vdtg=`mandtg $dtg + $i`; chop $vdtg;
    $vvdtg=`mandtg $mdtg + $ii`; chop $vvdtg;
    unless ( $vvdtg == $vdtg ) { die "Stupid programmer $vvdtg != $vdtg \n"; } ;

    %keywords=(
      '@YYYY@' => substr($mdtg,0,4),
      '@MM@'   => substr($mdtg,4,2),
      '@DD@'   => substr($mdtg,6,2),
      '@HH@'   => substr($mdtg,8,2),
      '@LLL@'  => $ii,
      '@NNN@'  => $i / $bdint,
    );

    %org_keywords=(
      '@YYYY@' => substr($dtg,0,4),
      '@MM@'   => substr($dtg,4,2),
      '@DD@'   => substr($dtg,6,2),
      '@HH@'   => substr($dtg,8,2),
      '@LLL@'  => $ii,
      '@NNN@'  => $i / $bdint,
    );

    # Parse the surfex path in the first round
    if ( $i == 0 && $ENV{SURFACE} eq surfex && $write_surf_ini == 1) {
      if ( $ENV{INT_SINI_FILE}  ) { $rules{$host_model}{INT_SINI_FILE}  = $ENV{INT_SINI_FILE}  ; } ;
      $int_sini_file = $rules{$host_model}{INT_SINI_FILE} ;
      for $key ( keys %keywords ) { $int_sini_file = change_key($key,$org_keywords{$key},$int_sini_file); } ;
      print "SURFEX_INI| $int_sini_file \n";
      $write_surf_ini = 0 ;
    }

    # Add file name to bdpath 
    if ( exists ( $rules{$host_model}{BDFILE} ) ) {
         $bdpath    = $bdpath.'/'.$rules{$host_model}{BDFILE}; 
         $bdpath_an = $bdpath.'/'.$rules{$host_model}{BDFILE}; 
    } else {
     unless ( $bdpath =~ /\+/ ) {
      if ( $ii == 0 ) { 
         $bdpath    = $bdpath.'/'.$rules{$host_model}{FC}; 
         $bdpath_an = $bdpath.'/'.$rules{$host_model}{AN}; 
      } else {
         $bdpath    = $bdpath.'/'.$rules{$host_model}{FC}; 
      } ;
     } ;
    };

    # Add file name to ext_bdpath
    if ( $ext_bdpath ) {
      if ( exists ( $rules{$host_model}{EXT_BDFILE} ) ) {

         if ( $ii == 0 ) { 
           $ext_bdpath = $ext_bdpath.'/'.$rules{$host_model}{EXT_BDFILE}; 
         } else {
           $ext_bdpath = $ext_bdpath.'/'.$rules{$host_model}{EXT_BDFILE};
         } ;

      } else {

         unless ( $ext_bdpath =~ /\+/ ) {
           if ( $ii == 0 ) {
             $ext_bdpath = $ext_bdpath.'/'.$rules{$host_model}{AN}; 
           } else {
             $ext_bdpath = $ext_bdpath.'/'.$rules{$host_model}{FC}; 
           } ;
         } ;

     } ;
    } ;

    # Build file path
    for $key ( keys %keywords ) { $bdpath     = change_key($key,$keywords{$key},$bdpath   ); } ;
    for $key ( keys %keywords ) { $bdpath_an  = change_key($key,$keywords{$key},$bdpath_an); } ;
    for $key ( keys %keywords ) { $int_bdfile = change_key($key,$org_keywords{$key},$int_bdfile); } ;

    if ( $ext_bdpath ) {
      for $key ( keys %keywords ) { $ext_bdpath = change_key($key,$keywords{$key},$ext_bdpath); } ;
    } ; 

    if ( $nsearch > 10 ) { die "Could not find boundary data for $dtg+$i \nLast search:$bdpath\n" ; } ;

    $nsearch++ ;

  
    # For BDSTRATEGY=available we have to try both AN and FC case
    if ( $strategy eq 'available' &&  $ii == 0 ) { 
      $bdpath_an = $bdpath if ( -s $bdpath_an ) ;
    }
 
    if ( -s $bdpath || $do_search eq 0 ) {
       $vdtg=`mandtg $dtg + $i`; chop $vdtg;
       $pi=sprintf("%3.3i",$i);

       if ( $rules{$host_model}{EXT_ACCESS} || $rules{$host_model}{EXT_BDDIR} ) {

          if ( ( $host_model eq 'ifs' ) && ( ! $ext_access_changed ) &&
               ( $ENV{COMPCENTRE} eq 'ECMWF' || $ENV{COMPCENTRE} eq 'SMHI' )
             ) {

             # Build boundary strategy rule for ECMWF data
             $mdate= substr($mdtg,0,8) ;
             $mhour= substr($mdtg,8,2) ;
             print "$pi|$vdtg $int_bdfile $bdpath $rules{$host_model}{EXT_ACCESS} -d $mdate -h $mhour -l $ii -t\n"; 
          } else {
             # Build boundary strategy rule for other data
             print "$pi|$vdtg $int_bdfile $bdpath $rules{$host_model}{EXT_ACCESS} $ext_bdpath \n"; 
          } ;
       } else { print "$pi|$vdtg $bdpath\n"; } ;
       $found_file = 1;
    } ;

   } ;

} ;

sub change_key(){

 my ($old,$new,$tmp) = @_ ;

 $lo = length($old)-2;
 $ln = length($new);

 while ( $ln lt $lo ) { 
    $new = "0".$new;
    $ln = length($new);
 } ;

 $tmp =~ s/$old/$new/g ;

 return $tmp ;

}
