#!/usr/bin/perl  -I/cnrm/gp/mrpm/mrpm602/public/bin/gmkpack.6.2.3/aux

use strict;
use warnings;
#use lib "/home/rd/nar/perl";
use Fortran90_stuff;
use Data::Dumper;

$Data::Dumper::Indent = 1;
{
  my (@files);
  (@files) = @ARGV;
  &setup_parse();
  my $null='';
#  my $locintfbldir=$ENV{LOC_INTFBDIR} or die "LOC_INTFBDIR not defined ";
#  my $intfbldir=$ENV{INTFBDIR} or die "INTFBDIR not defined ";
  our $w_check_off;
  $w_check_off=$ENV{WCHECK_OFF} or $w_check_off=0;
  our $i_check_off;
  $i_check_off=$ENV{ICHECK_OFF} or $i_check_off=0;
  my $supress;
  $supress=$ENV{SUPRESS_MESSAGE} or $supress='';
  our @supress=();
  @supress=split(':',$supress) if $supress;
  for (@files) {
    my (@inc_statements,@interface_block);
    my (%prog_info,@line_hash);
 # Read in lines from file
    my $fname = $_;
    next unless ($fname=~/\.F90$/);
    next unless ( -f $fname);
    print "Norms checker diagnostic messages: file $fname \n";
    my @lines = &readfile($fname);
    my @statements=(); 
    &expcont(\@lines,\@statements);
    our $study_called=0;
    &study(\@statements,\%prog_info);
    &process_include_files(\@statements,\%prog_info,\@inc_statements);
    &simple_checks(\@statements,\%prog_info);
    my %vars=();
    my %use_vars=();
    &getvars(\@statements,\%prog_info,\%vars,\%use_vars);
    my @unused_vars=();
    my @unused_use_vars=();
    &find_unused_vars(\@statements,\%vars,\@unused_vars,
              \%use_vars,\@unused_use_vars);
    for (@unused_vars) {
      &outviol(\'','W',"CCPT(04) : Local variable $_ declared but not used");
    }
    for (@unused_use_vars) {
      &outviol(\'','W',"CCPT(04) : Variable $_ found in USE $use_vars{$_}{module}".
	", ONLY: ...  but variable not used");
    }
    my %doctor_viols=();
    &doctor_viol(\%vars,\%doctor_viols);
    foreach my $docviol (keys (%doctor_viols)){
      $doctor_viols{$docviol}=~/^(\w+)_/;
      my $prefix=$1;
      &outviol(\$null,'W',"NORM(10) : Naming convention violation: $docviol , ".
	'variable should have prefix letter(s) "'."$prefix".'"');
    }
    my $i=0;
    my $prev=0;
    for (@lines) {
      $i++;
      if ( length($_) > 132) {
        &outviol(\$_,'W',"PRES(32) : Line $i longer than 132 characters");
      }
      elsif( length($_) > 80) {
	&outviol(\$_,'I',"PRES(32) : Line $i longer than  80 characters");
      }
      if(! /^ *!.*$/ and $prev) {
	unless(/^( *)&/) {
	  &outviol(\$_,'W','NORM(21) : Continuation lines should start with &');
	}
      }
      s/^( *)&(.*)$/$1$2/ if(/^ *&/);
      if( !/^ *!.*$/ && /^.+&(?: *!.*)* *$/) {
	$prev=1;
      }
      elsif(! /^ *!.*$/) {
	$prev=0;
      }
    }
    my (%calls,%intfb);
    &get_calls_inc(\@statements,\%calls,\%intfb); 
#    print Dumper(\%calls);
#    print Dumper(\%intfb);
    foreach my $intf (keys (%intfb)){
      next if ($intfb{$intf} == 2);
      unless ($calls{$intf}) {
	outviol(\$null,'W',"Uneccecary interface block for $intf, no call ");
      }
    }
	
    unless($prog_info{is_module}) {
    }

  }
}
sub eq_array {
    my ($ra, $rb) = @_;
    return 0 unless $#$ra == $#$rb;
    for my $i (0..$#$ra) {
	return 0 unless $ra->[$i] eq $rb->[$i];
    }
    return 1;
}
sub simple_checks{
  my($statements,$prog_info) = @_;
  our($name,$nest_par);
  my(@pu_args,%pu_args,$unit_name,$uc_un);
  my %relops = ('EQ' => '==' , 'NE' => '/=' , 'LT' => '<' , 'LE' => '<=' ,
	        'GT' => '>'  , 'GE' => '>=' );
  my $null='';
  my $implicit_none=0;
  my $save=0;
  my $save_hlp=0;
  my $hook_module=0;
  my $prev_exec='';
  foreach my $href (@$statements) {
    $_=$href->{statement};
    my $content=$href->{content};
    my $decl=$href->{decl};
    my $exec=$href->{exec};
    s/\!.*\n/\n/g unless ($content eq 'comment');
    if($content eq 'FUNCTION' or $content eq 'SUBROUTINE' or 
       $content eq 'PROGRAM'){ # Need name of routine and args
      @pu_args=();
      %pu_args=();
      my $dum=&parse_prog_unit(\$unit_name,\@pu_args);
      $uc_un=$unit_name;
      $uc_un=$$prog_info{module_name}.':'.$unit_name
        if($$prog_info{is_module}); 
      $uc_un=$$prog_info{unit_name}[0].':'.$unit_name
        if($$prog_info{has_contain} and $unit_name ne $$prog_info{unit_name}[0]);
     
      $uc_un=uc($uc_un);
      for(@pu_args) {
	$_=uc($_);
	$pu_args{$_}++;
      }
      my $no_args=scalar @pu_args;
      if($no_args > 9) {
	my $emph='';
	$emph='!!!' if $no_args > 50;
	&outviol(\$null,'I',"CTRL(10) : Routine $unit_name has $no_args $emph arguments ".
	  "compared to the recommended maximum of 9");
      }
    }
    if($decl or $exec) {
      if(/\t/) {
	&outviol(\$href,'S','NORM(02) : TAB characters not allowed');
      }
    }
    if($content eq 'comment') {
      if(/^s*!\s*\n$/) {
	&outviol(\$href,'I','PRES(07) : Empty lines should be left empty, remove !');
      }
    }
    if($exec) {
      if($content eq 'ENDDO') {
	if(/\bEND DO\b/i){
	  &outviol(\$href,'W','ENDDO preferred to END DO');
	}
      }
      elsif($content eq 'ENDIF') {
	if(/\bEND IF\b/i){
	  &outviol(\$href,'W','ENDIF preferred to END IF');
	}
      }
      elsif($content eq 'ENDWHERE') {
	if(/\bEND WHERE\b/i){
	  &outviol(\$href,'W','ENDWHERE preferred to ENDWHERE');
	}
      }
      elsif($content eq 'ELSEIF') {
	if(/\bELSE IF\b/i){
	  &outviol(\$href,'W','ELSEIF preferred to ELSE IF');
	}
      }

    }
    if($content=~/^END (SUBROUTINE|MODULE|FUNCTION)/ ) {
      unless(/^\s*END +(SUBROUTINE|MODULE|FUNCTION) +$name/i){
	&outviol(\$href,'W','PRES(04) : The ending statement of a program unit'.
		 ' should repeat its name');
      }
    }
    if($content eq 'RETURN') {
      if($exec == 3) {   # $exec == 3 means last executable statem
	&outviol(\$href,'S','CTRL(03) : RETURN at end of procedure'.
		 ' meaningless, please remove');
      }
      else {
	&outviol(\$href,'I','CTRL(03) : Alternate returns to be avoided');
      }
    }
    if($content eq 'IF') {
      if($href->{content2} eq 'RETURN') {
	&outviol(\$href,'I','CTRL(03) : Alternate returns to be avoided');
      }
    }

    $implicit_none=1 if($content eq 'IMPLICIT NONE');
    $save=1 if($content eq 'SAVE');
    if($$prog_info{is_module}) {
      if(! $href->{in_contain}) {
	$save_hlp++ if($decl == 2);
      }
    }

    if($content eq 'DIMENSION') {
      &outviol(\$href,'S','NORM(05) : The dimension should be specified '.
	       'as an attribute');
    }
    if($decl == 2) {
      unless(/::/) {
	&outviol(\$href,'S','NORM(06) : The "::" notation should always '.
	       'be used in declarations');
      }
      if($content eq 'INTEGER' or $content eq 'REAL') {
	if( ! /KIND\s*=/i) {
	  &outviol(\$href,'S','NORM(07) : Integers and reals should '.
		   'be declared with explicit kind');
	}
	elsif($content eq 'INTEGER') {
	  if( ! /\bEXTERNAL\b/i ) {
	    unless(/KIND\s*=\s*JPIM/i) {
	      &outviol(\$href,'I','Unusual kind value used');
	    }
	  }
	}
	elsif($content eq 'REAL') {
	  if( ! /\bEXTERNAL\b/i ) {
	    unless(/KIND\s*=\s*JPRB/i) {
	      &outviol(\$href,'I','Unusual kind value used');
	    }
	  }
	}
      }
	  
    }
    if ($decl == 4) {
      unless(/^\s*USE\s*$name\s*,\s*ONLY\s*:/i){
	&outviol(\$href,'W','NORM(09) : USE without ONLY');
      }
    }
    if ($content eq 'SUBROUTINE') {
      if(/^\s*&*\s*,/m) {
	&outviol(\$href,'W','PRES(21) : Break lines with comma at end of line');
      }	
    }
    if ($content eq 'CALL' ) {
      if(/^\s*&*\s*,/m) {
	&outviol(\$href,'W','PRES(22) : Break lines with comma at end of line');
      }	
    }
    if($content eq 'GOTO' or ($content eq 'IF' and $href->{content2} eq 'GOTO')) {
      &outviol(\$href,'W','NORM(13) : GOTO should not be used, use other construct');
    }
    if ($content eq 'COMMON') {
      &outviol(\$href,'S','NORM(15) : COMMON should not be used, use modules');
    }
    if ($content eq 'EQUIVALENCE') {
      &outviol(\$href,'W','NORM(16) : EQUIVALENCE should not be used, use POINTER');
    }
    if ($content eq 'COMPLEX') {
      &outviol(\$href,'S','NORM(17) : COMPLEX type should not be used');
    }
    if ($content eq 'CHARACTER') {
      if(/^\s*CHARACTER *\*/i) {
	&outviol(\$href,'W','NORM(18) : Use CHARACTER(LEN=..) for declaring'.
		 ' character variables');
      }
    }
    if ($content eq 'DO') {
      if(/^\s*DO +\d+/i) {
	&outviol(\$href,'S','NORM(20) : Use the DO ... ENDDO construct');
      } 
    }
    if ($exec) {
      for my $relop (keys(%relops)) {
	if(/\.$relop\./i) {
	  &outviol(\$href,'W',"NORM(24) : Relational operator $relops{$relop}".
		   ' preferred to .'."$relop".'.');
	}
      }
    }
# Checks related to DR_HOOK
    if ($exec == 2) {
      &doctor_call($_,'0',$uc_un,\$href);
    }
    elsif($exec == 3 ) {
      &doctor_call($_,'1',$uc_un,\$href);
    }
    if($content eq 'RETURN') {
      unless($prev_exec=~/CALL\s+DR_HOOK/i){
	&outviol(\$href,'S','CTRL(20) : RETURN without calling DR_HOOK '.
		 ' just before');
      }
      &doctor_call($prev_exec,'1',$uc_un,\$href);
    }
    if($content eq 'IF') {
      if($href->{content2} eq 'RETURN') {
	unless($prev_exec=~/CALL\s+DR_HOOK/i){
	  &outviol(\$href,'S','CTRL(20) : RETURN without calling DR_HOOK '.
		   ' under same conditions just before');
	}
	my $temp_exec=$prev_exec;
	$temp_exec=~s/IF\s*$nest_par/IF(LHOOK)/i;
	&doctor_call($temp_exec,'1',$uc_un,\$href);
      }
    }
    if($exec) {
      if(/\bZHOOK_HANDLE\b/i) {
	unless(/CALL\s+DR_HOOK/i){
	  &outviol(\$href,'S','CTRL(20) : Variable ZHOOK_HANDLE should only'.
		   ' be used as argument to DR_HOOK');
	}
      }	
    }  
    $prev_exec=$_ if($exec);

#Check related to MPL.... calls
    if($content eq 'CALL' ) {
      if(/^\s*CALL\s+MPL_/i) {
	if(/CALL\s+(MPL_ABORT|MPL_WRITE|MPL_READ|MPL_OPEN|MPL_CLOSE|MPL_INIT|MPL_GROUPS_CREATE|MPL_BUFFER_METHOD|MPL_IOINIT|MPL_CART_COORD)/i) {
# Don't worry
	}
	else{
	  unless (/CDSTRING\s*=\s*['"]$unit_name.*["']/) {
	    &outviol(\$href,'S','CTRL(27) : Calls to MPL_ routines should have the argument'.
		     ' CDSTRING=\'caller...\' where caller is the name of the calling routine');
	  }
	}	
      }  
    }
	    

    if($decl == 2) {
      $_=uc($_);
      s/\s//g;
      if(/^(.+)::(.+)$/){
	my $left=$1;
	my $right=$2;
	$_=$right;
	s/$nest_par//g;
	s/($name)\*\w+/$1/g;
	foreach my $arg (@pu_args) {
	  if(/\b$arg\b/) {
	    unless($href->{statement}=~/\bINTENT\b/i) {
	      next if ($href->{statement}=~/Argument NOT used/);
	      &outviol(\$href,'S','NORM(27) : Always specify INTENT attribute for'.
		       ' subroutine arguments');
	    }
	  }
	}
      }
      $_=$href->{statement};
      s/\!.*\n/\n/g unless ($content eq 'comment');
    }
##REK
  &macro_doc($_,\$href);
##REK
  }
  unless($implicit_none) {
    &outviol(\$null,'S','NORM(03) : IMPLICIT NONE missing');
  }
  if($$prog_info{is_module}) {
    unless($save) {
      if($save_hlp) {
	&outviol(\$null,'S','CTRL(05) : Use SAVE statement in module');
      }
    }
  }
}
sub outviol {
  my($href,$severity,$message)=@_;
  our $i_check_off;
  our $w_check_off;
  our @supress;
  return if( $i_check_off and $severity eq 'I');
  return if( $w_check_off and $severity eq 'W');
  for my $skip (@supress) {
#    print "SKIP $skip \n";
    my ($cat,$numb);
    ($cat,$numb)=split('-',$skip); 
    return if($message=~/\b$cat\($numb\)/);
  }
  if(ref($$href) eq "HASH") {
    print "-> $$href->{statement}";
  }
  elsif($$href){
    print "-> $$href";
  }
  print "($severity) $message \n";
}
sub doctor_call{      
  my($statement,$onoff,$uc_un,$href)=@_;
  my $text='first';
  $text='last' if ($onoff);
  if($statement=~/^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK/i) {
    if($statement=~
       /^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(\'$uc_un\',$onoff,ZHOOK_HANDLE\b/){
      #All is well
    }
    elsif($statement=~
	  /^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(\'$uc_un\',$onoff\b/){
      &outviol($href,'S','CTRL(20) : Third argument of call to DR_HOOK'.
	       ' should be ZHOOK_HANDLE');
    }
    elsif($statement=~/^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(\'$uc_un\'/){
      &outviol($href,'S','CTRL(20) : Second argument of call to DR_HOOK'.
	       " should be $onoff");
    }
    elsif($statement=~/^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(/){
      &outviol($href,'S','CTRL(20) : First argument of call to DR_HOOK'.
	       ' should be unit name in uppercase (no blanks)');
    }
  }
  else{
    &outviol($href,'S',"CTRL(20) : The $text executable statement is".
	     ' NOT a proper call to DR_HOOK');
  }
}
sub macro_doc{
 my ($statement,$href)=@_;
 if($statement=~/^\s*#ifdef\s+DOC/) {
   &outviol($href,'I','CTRL(35) : Macro DOC is old-fashionned');
 }
 if($statement=~/^\s*#ifdef\s+doc/) {
   &outviol($href,'I','CTRL(35) : Macro doc is old-fashionned');
 }
}
