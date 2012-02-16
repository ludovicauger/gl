#!/usr/bin/perl

# Updated 01/2012 : Based on Coding standards 24/11/11
# Paul Burton

use strict;
use warnings;
#use lib "/home/rd/rdx/bin/prepifs/perl";
#use lib "/home/rd/rdx/perl";
use Fortran90_stuff;
use CodingNorms qw(%FORMAT_RULES %NORMS_BY_ID %NORMS_BY_NAME Id2Seq);

use Data::Dumper;
use Digest::SHA qw(sha1_base64);
use File::Basename;
use Getopt::Long;
                                                  
$Data::Dumper::Indent = 1;
my ($full_fname,$reportFile,%stats);
{
 my $usage="check_norm --intfbdir=<dir> [--wcheck_off] [--icheck_off] [--supress=<supress_list>] [--whitelist=<file>]\n".
           "  --intfbdir=<dir>           : Directory containing interface blocks\n".
           "  --wcheck_off               : Don\'t print status \"W\" warnings\n".
           "  --icheck_off               : Don\'t print status \"I\" warnings\n".
           "  --supress_message=<list>   : List of \":\" separated \"section.item\" pairs to ignore\n".
           "  --whitelist=<file>         : File containing list of warnings to ignore\n".
           "  --gen_whitelist            : Generate strings suitable for whitelist file\n".
           "  --stats                    : Generate stats on the frequency of each violation\n".
           "  --quiet                    : Don\'t report files that have no violations\n".
           "\n".
           "Note, all options can be supplied as enviroment variables of the same name in upper case, eg.\n".
           "INTFBDIR=<dir> or WCHECK_OFF=1 but that arguments will take precedence.\n\n".
           "whitelist file should contain lines in the format:\n".
           "FILE : <norm> : <hash>|* : <filename>|*\n".
           "or\n".
           "STRING : <norm> : <string>\n".
           "where \"*\" is a wildcard which will match anything - so be careful!\n".
           "\n";

 my ($item);
 our (%config,%whitelist,@supress);
 $config{wcheck_off}=$config{icheck_off}=$config{gen_whitelist}=$config{quiet}=0;
 $config{supress_message}=$config{whitelist}=$config{intfbdir}="";
 for $item qw/intfbdir wcheck_off icheck_off supress_message whitelist gen_whitelist stats quiet/ {
   $config{$item}=$ENV{uc($item)} if exists($ENV{uc($item)});
 }
 GetOptions( "intfbdir:s"        => \$config{intfbdir},
             "wcheck_off"        => \$config{wcheck_off},
             "icheck_off"        => \$config{icheck_off},
             "supress_message:s" => \$config{supress_message},
             "whitelist:s"       => \$config{whitelist},
             "gen_whitelist"     => \$config{gen_whitelist},
             "quiet"             => \$config{quiet},
             "stats"             => \$config{stats},
             "help"              => \$config{help},
           );
  if ($config{help}) { warn "$usage";exit; }
  
  die "INTFBDIR not defined.\n\n$usage" unless ($config{intfbdir} ne "");
  @supress=split(/:/,$config{supress_message}) if $config{supress_message};
  GetWhitelistFile(-file=>$config{whitelist},whitelist=>\%whitelist) if ($config{whitelist});
    
  my (@files);
  (@files) = @ARGV;
  
  &setup_parse();
  my $null='';
  $reportFile="";
  
  for (@files) {
    my (@inc_statements,@interface_block);
    my (%prog_info,@line_hash);
 # Read in lines from file
    my $fname = $_;
    next unless ($fname=~/\.F90$/);
    next unless ( -f $fname);
    $full_fname=$fname;
    if (! $config{quiet}) {
      $reportFile=$full_fname;
      print "\n\n========== Working on file $reportFile ==========\n";
    }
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
      ReportViolation(-name=>"PRELIMINARY_DESIGN:DECLARATIONS_UNUSED_VARIABLES",
                      -message=>"Local variable \"$_\" declared but not used",
                      -file=>$full_fname,
                      -line=>$vars{$_}->{statement}->{first_line},
                      -hash=>$vars{$_}->{statement}->{sha1},
                      -statement=>$vars{$_}->{statement}->{statement},
                     );
    }
    for ( @unused_use_vars ) {
      next if (/ASSIGNMENT\(=\)/i); # Not able to handle properly
      ReportViolation(-name=>"PRELIMINARY_DESIGN:DECLARATIONS_UNUSED_VARIABLES",
                      -message=>"Variable \"$_\" found in USE $use_vars{$_}{module}, ONLY: ... but not used",
                      -file=>$full_fname,
                      -line=>$use_vars{$_}->{statement}->{first_line},
                      -hash=>$use_vars{$_}->{statement}->{sha1},
                      -statement=>$use_vars{$_}->{statement}->{statement},
                     );
    }
    my %doctor_viols=();
    &doctor_viol_v2(\%vars,\%doctor_viols);
    my ($item);
    foreach $item (keys (%doctor_viols)){
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:VARIABLE_PREFIX",
                      -message=>"Variable \"$doctor_viols{$item}->{var}\" should have prefix \"$doctor_viols{$item}->{prefix}\"",
                      -file=>$full_fname,
                      -line=>$doctor_viols{$item}->{statement}->{first_line},
                      -hash=>$doctor_viols{$item}->{statement}->{sha1},
                      -statement=>$doctor_viols{$item}->{statement}->{statement},
                     );
    }
    my $i=0;
    my $prev=0;
    my $icont=0;
    for (@lines) {
      $i++;
      if ( length($_) > $FORMAT_RULES{MAX_LINE_LENGTH}) {
        ReportViolation(-name=>"PRESENTATION:CODE_BODY:LINE_LENGTH",
                        -message=>"Line length ".length($_)." is longer than permitted",
                        -file=>$full_fname,
                        -line=>$i,
                        -hash=>sha1_base64($_),
                        -statement=>$_,
                       );
      }
      if(! /^ *!.*$/ and $prev) {
        $icont++;
	unless(/^( *)&/) {
          ReportViolation(-name=>"PRESENTATION:CONTINUATION_LINES",
                          -file=>$full_fname,
                          -line=>$i,
                          -hash=>sha1_base64($_),
                          -statement=>$_,
                         );
	}
      }
      s/^( *)&(.*)$/$1$2/ if(/^ *&/);
      if( !/^ *!.*$/ && /^.+&(?: *!.*)* *$/) {
	$prev=1;
      }
      elsif(! /^ *!.*$/) {
	$prev=0;
        $icont=0;
      }
    }
    my (%calls,%intfb);
    &get_calls_inc_v2(\@statements,\%calls,\%intfb); 
#    print Dumper(\%calls);
#    print Dumper(\%intfb);
    foreach my $call (keys (%calls)) {
      my $fname=$call.'.intfb.h';
      unless(exists($intfb{$call})) {
	next unless( -f $config{intfbdir}.'/'.$fname );
        ReportViolation(-name=>"DETAILED_DESIGN:INTERFACE_BLOCK:NO_INTERFACE_BLOCK",
                        -file=>$full_fname,
                        -message=>"Missing interface block for call to \"$call\"",
                        -line=>$calls{$call}->{statement}->{first_line},
                        -hash=>$calls{$call}->{statement}->{sha1},
                        -statement=>$calls{$call}->{statement}->{statement},
                       );
      }
    }
    foreach my $intf (keys (%intfb)){
      next if ($intfb{$intf}->{type} == 2);
      unless (exists($calls{$intf})) {
        ReportViolation(-name=>"DETAILED_DESIGN:INTERFACE_BLOCK:UNNECESSARY_INTERFACE_BLOCK",
                        -file=>$full_fname,
                        -message=>"Unnecessary interface block for \"$intf\", no call",
                        -line=>$intfb{$intf}->{statement}->{first_line},
                        -hash=>$intfb{$intf}->{statement}->{sha1},
                        -statement=>$intfb{$intf}->{statement}->{statement},
                       );
      }
    }
	
    unless($prog_info{is_module}) {
    }

  }
  PrintStats() if ($config{stats});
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
    my $in_contain=$href->{in_contain};
    my $first_line=$href->{first_line};
    my $sha1=$href->{sha1};
    my $statement=$href->{statement};
    s/\!.*\n/\n/g unless ($content eq 'comment');
    if($content eq 'FUNCTION' or $content eq 'SUBROUTINE' or 
       $content eq 'PROGRAM'){ # Need name of routine and args
      @pu_args=();
      %pu_args=();
      my $dum=&parse_prog_unit(\$unit_name,\@pu_args);
      $uc_un=$unit_name;
      $uc_un=$href->{contain_host}.':'.$unit_name if($in_contain);
      $uc_un=$$prog_info{module_name}.':'.$unit_name if($$prog_info{is_module}); 
      $uc_un=uc($uc_un);
      
      for(@pu_args) {
	$_=uc($_);
	$pu_args{$_}++;
      }

      if (@pu_args > $FORMAT_RULES{MAX_DUMMY_ARGS}) {
        ReportViolation(-name=>"DETAILED_DESIGN:MAX_DUMMY_ARGS",
                        -message=>"Routine $unit_name has ".scalar(@pu_args),
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
    }
    if($decl or $exec) {
      if(/\t/) {
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:NO_TAB",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
    }

    if($exec) {
      if (($content eq "ENDDO" && /\bEND DO\b/i) ||
          ($content eq "ENDIF" && /\bEND IF\b/i) ||
          ($content eq "ENDWHERE" && /\bEND WHERE\b/i)) {
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BLOCK_SPACE:END_SPACE",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );

      } elsif ($content eq "ELSEIF" && /\bELSE IF\b/i) {
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BLOCK_SPACE:ELSE_SPACE",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }       

    }
    if($content=~/^END (SUBROUTINE|MODULE|FUNCTION)/ ) {
      unless(/^\s*END +(SUBROUTINE|MODULE|FUNCTION) +$name/i){
        ReportViolation(-name=>"PRESENTATION:END_STATEMENT",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
    }
    if($content eq 'RETURN') {
      if($exec == 3) {   # $exec == 3 means last executable statem
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:RETURN",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
    }
    if (($content eq "RETURN" && $exec != 3) || ($content eq "IF" && $href->{content2} eq "RETURN")) {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:ALTERNATE_RETURNS",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }      

    $implicit_none=1 if($content eq 'IMPLICIT NONE');
    $save=1 if($content eq 'SAVE');
    if($$prog_info{is_module}) {
      if(! $href->{in_contain}) {
	$save_hlp++ if($decl == 2);
      }
    }

    if($content eq 'DIMENSION') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:DIMENSION",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    if($decl == 2) {
      unless(/::/) {
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:DECLARATION_DOUBLE_COLON",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
      if($content eq 'INTEGER' or $content eq 'REAL') {
	if( ! /KIND\s*=/i) {
          ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:EXPLICIT_KIND",
                          -file=>$full_fname,
                          -line=>$first_line,
                          -hash=>$sha1,
                          -statement=>$statement,
                         );
	}
        elsif( (($content eq "INTEGER") && (! /\bEXTERNAL\b/i) && (! /KIND\s*=\s*JPIM/i)) ||
               (($content eq "REAL") && (! /\bEXTERNAL\b/i) && (! /KIND\s*=\s*JPRB/i))) {
          ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:EXPLICIT_KIND",
                          -message=>"Unusual KIND value used",
                          -file=>$full_fname,
                          -line=>$first_line,
                          -hash=>$sha1,
                          -statement=>$statement,
                         );
        }
      }	  
    }
    
    if ($decl == 4) {
      unless(/^\s*USE\s*$name\s*,\s*ONLY\s*:/i){
        ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:USE_ONLY",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
    }

    if($content eq 'GOTO' or ($content eq 'IF' and $href->{content2} eq 'GOTO')) {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:GOTO",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    if ($content eq 'COMMON') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:COMMON",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    if ($content eq 'EQUIVALENCE') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:EQUIVALENCE",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    if ($content eq 'COMPLEX') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:COMPLEX",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'DOUBLE PRECISION') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:DOUBLE_PRECISION",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'STOP') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:STOP",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'PRINT') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:PRINT",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'ENTRY') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:ENTRY",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'CONTINUE') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:CONTINUE",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($content eq 'FORMAT') {
      ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:BANNED_STATEMENTS:FORMAT",
                      -file=>$full_fname,
                      -line=>$first_line,
                      -hash=>$sha1,
                      -statement=>$statement,
                     );
    }
    
    if ($exec) {
      for my $relop (keys(%relops)) {
	if(/\.$relop\./i) {
          ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:F90_OPERATORS",
                          -message=>"Relational operator \"$relops{$relop}\" preferred to \".$relop.\"",
                          -file=>$full_fname,
                          -line=>$first_line,
                          -hash=>$sha1,
                          -statement=>$statement,
                         );
	}
      }
    }

# Checks related to DR_HOOK
    if ($exec == 2) {
      &doctor_call($_,'0',$uc_un,$href);
    }
    elsif($exec == 3 ) {
      &doctor_call($_,'1',$uc_un,$href);
    }
    if($content eq 'RETURN') {
      unless($prev_exec=~/CALL\s+DR_HOOK/i){
        ReportViolation(-name=>"PRESENTATION:DR_HOOK:FIRST_LAST_STATEMENTS",
                        -message=>"RETURN without calling DR_HOOK just before",
                        -file=>$full_fname,
                        -line=>$first_line,
                        -hash=>$sha1,
                        -statement=>$statement,
                       );
      }
      &doctor_call($prev_exec,'1',$uc_un,$href);
    }
    if($content eq 'IF') {
      if($href->{content2} eq 'RETURN') {
	unless($prev_exec=~/CALL\s+DR_HOOK/i){
          ReportViolation(-name=>"PRESENTATION:DR_HOOK:FIRST_LAST_STATEMENTS",
                          -message=>"RETURN without calling DR_HOOK under same conditions just before just before",
                          -file=>$full_fname,
                          -line=>$first_line,
                          -hash=>$sha1,
                          -statement=>$statement,
                         );

	}
	my $temp_exec=$prev_exec;
	$temp_exec=~s/IF\s*$nest_par/IF(LHOOK)/i;
	&doctor_call($temp_exec,'1',$uc_un,$href);
      }
    }
    if($exec) {
      if(/\bZHOOK_HANDLE\b/i) {
	unless(/CALL\s+DR_HOOK/i){
          ReportViolation(-name=>"PRESENTATION:DR_HOOK:ZHOOK_HANDLE",
                          -file=>$full_fname,
                          -line=>$first_line,
                          -hash=>$sha1,
                          -statement=>$statement,
                         );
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
	  unless (/(CDSTRING|cdstring)\s*=\s*['"]$uc_un.*["']/) {
            ReportViolation(-name=>"DETAILED_DESIGN:MPL_CDSTRING",
                            -message=>"CDSTRING should be a\"$uc_un\"",
                            -file=>$full_fname,
                            -line=>$first_line,
                            -hash=>$sha1,
                            -statement=>$statement,
                           );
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
              ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:DUMMY_INTENT",
                              -file=>$full_fname,
                              -line=>$first_line,
                              -hash=>$sha1,
                              -statement=>$statement,
                             );
	    }
	  }
	}
      }
      $_=$href->{statement};
      s/\!.*\n/\n/g unless ($content eq 'comment');
    }
  }
  unless($implicit_none) {
    ReportViolation(-name=>"FORTRAN_CODING_STANDARDS:IMPLICIT_NONE",
                    -file=>$full_fname,
                    -line=>"---",
                    -hash=>"---",
                    -statement=>"<NO STATEMENT>\n",
                   );
  }
  if($$prog_info{is_module}) {
    unless($save) {
      if($save_hlp) {
        ReportViolation(-name=>"DETAILED_DESIGN:SAVE_VARS_IN_DATA_MODULES",
                        -file=>$full_fname,
                        -line=>"---",
                        -hash=>"---",
                        -statement=>"<NO STATEMENT>\n",
                       );
      }
    }
  }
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
      ReportViolation(-name=>"PRESENTATION:DR_HOOK:ZHOOK_HANDLE",
                      -file=>$full_fname,
                      -line=>$href->{first_line},
                      -hash=>$href->{sha1},
                      -statement=>$href->{statement},
                     );
    }
    elsif($statement=~/^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(\'$uc_un\'/){
      ReportViolation(-name=>"PRESENTATION:DR_HOOK:ONOFF_ARG",
                      -message=>"Second argument should be $onoff",
                      -file=>$full_fname,
                      -line=>$href->{first_line},
                      -hash=>$href->{sha1},
                      -statement=>$href->{statement},
                     );
    }
    elsif($statement=~/^\s*IF\s*\(\s*LHOOK\s*\)\s*CALL\s+DR_HOOK\s*\(/){
      ReportViolation(-name=>"PRESENTATION:DR_HOOK:STRING_ARG_NAME",
                      -message=>"First argument to DR_HOOK should be \"$uc_un\"",
                      -file=>$full_fname,
                      -line=>$href->{first_line},
                      -hash=>$href->{sha1},
                      -statement=>$href->{statement},
                     );
    }
  }
  else{
    ReportViolation(-name=>"PRESENTATION:DR_HOOK",
                    -message=>"The \"$text\" executable statement is not a proper call to DR_HOOK",
                    -file=>$full_fname,
                    -line=>$href->{first_line},
                    -hash=>$href->{sha1},
                    -statement=>$href->{statement},
                   );
  }
}

sub GetWhitelistFile {
  my %args=@_;
  my ($line,$file,$hash,$norm,$string);
  die "No whitelist file specified.\n" if ($args{-file} eq "");
  die "Whitelist file \"$args{-file}\" does not exist.\n" unless (-f $args{-file});
  open(WL,"<$args{-file}") or die "Could not open whitelist file \"$args{-file}\".\n";
  while (defined ($line=<WL>)) {
    chomp($line);
    next if ($line=~/^\s*(#.*)?\s*$/);
    if ($line=~/^\s*(?:WHITELISTID\s+:\s+)?\s*?(STRING)\s+:/) {
      ($norm,$string)=($line=~/^\s*(?:WHITELISTID\s+:\s+)?\s*?STRING\s+:\s+(.*?)\s+:\s+(.*?)\s*$/);
      $args{whitelist}->{STRING}->{$string}->{$norm}=1;
#      warn "STRING :: $string :: $norm\n";
    } else {
#      ($file,$hash,$norm)=($line=~/^\s*(?:WHITELISTID\s+:\s+)?\s*?(?:FILE\s+:)?\s*+(.*?)\s+:\s+(.*?)\s+:\s+(\S+)/);
#       warn "line: \"$line\"\n";
      ($norm,$hash,$file)=($line=~/^\s*(?:WHITELISTID\s+:\s+)?\s*?(?:FILE\s+:)?\s*(\S+)\s+:\s+(.*?)\s+:\s+(.*?)\s*$/);
      $args{whitelist}->{FILE}->{$file}->{$hash}->{$norm}=1;
#      warn "FILE :: $file :: $hash :: $norm\n";
    }
  }
  close(WL);
}

sub ReportViolation {
  my %args=@_;
  
  my ($norm,$supress,$base_fname,$statement,$wlnorm,$wlfile,$wlhash,$wlstring);
  our (%config,@supress,%whitelist);
  
  
  if (! exists($NORMS_BY_NAME{$args{-name}})) {
    warn "Could not locate NORM \"$args{-name}\"\n";
    return;
  } else {
    $norm=$NORMS_BY_NAME{$args{-name}};
  }
  $stats{reported}{$norm->{sectionId}}+=0;
  $stats{unreported}{$norm->{sectionId}}++;
  
  $base_fname=basename($args{-file});
  if ($args{-statement}) {
    ($statement)=($args{-statement}=~/^(.*?)\n/);
  } else {
    $statement="";
  }  

  return if ($norm->{type} eq "I" && $config{icheck_off});
  return if ($norm->{type} eq "W" && $config{wcheck_off});
  for $supress (@supress) {
    next if ($supress eq "");
    return if ($norm->{sectionId}=~/^$supress/);
  }
  
  for $wlfile (keys(%{$whitelist{FILE}})) { # Check for whitelist FILE type match
    if ($wlfile eq "*" || $base_fname=~/^$wlfile$/) {
      for $wlhash ($args{-hash},"*") {
        if (exists($whitelist{FILE}{$wlfile}{$wlhash})) {
          for $wlnorm (keys(%{$whitelist{FILE}{$wlfile}{$wlhash}})) {
            return if ($wlnorm eq $norm->{sectionId});
          }
        }
      }
    }
  }
  if ($args{-statement}) { # Check for whitelist STRING type match
    for $wlstring (keys(%{$whitelist{STRING}})) {
      if ($args{-statement}=~/$wlstring/) {
        for $wlnorm (keys(%{$whitelist{STRING}{$wlstring}})) {
          return if ($wlnorm eq $norm->{sectionId});
        }
      }
    }
  }
  
  return  if ((exists($whitelist{$base_fname}->{$args{-hash}}) && ($whitelist{$base_fname}->{$args{-hash}} eq $norm->{sectionId})) ||
              (exists($whitelist{$base_fname}->{"*"}) && ($whitelist{$base_fname}->{"*"} eq $norm->{sectionId})));
  
  print "\n\n========== Working on file $args{-file} ==========\n" unless ($reportFile eq $args{-file});
  $reportFile=$args{-file};
  $stats{reported}{$norm->{sectionId}}++;
  $stats{unreported}{$norm->{sectionId}}--;
  
  print "$base_fname";
  print "\[$args{-line}\]" if ($args{-line}=~/^\d+$/);
  print " : $statement" if ($args{-statement});
  print "\n";
  print "  WHITELISTID : FILE : $norm->{sectionId} : $args{-hash} : $base_fname\n" if ($config{gen_whitelist});
  print "  -- ($norm->{type}) $norm->{sectionId} : $norm->{description}\n";
  print "  -- $args{-message}\n" if (exists($args{-message}));
  print "\n";
  
}

sub PrintStats {
  my ($sectionId,%sections);
  
  return unless(keys(%stats));
  print "\n\n";
  print "==================================\n";  
  print "|                                |\n";
  print "|  --Norm Violation Statistics-- |\n";
  print "|                                |\n";
  print "==================================\n";
  print "| Norm     | Reported | Hidden   |\n";
  print "|----------|----------|----------|\n";
  
  for $sectionId (keys(%{$stats{reported}}),keys(%{$stats{unreported}})) {
    $sections{$sectionId}=1;
  }
  
  for $sectionId (sort({Id2Seq($a)<=>Id2Seq($b)} (keys(%sections)))) {
    print "| ".sprintf("%-8s",$sectionId)." | ".sprintf("%8i",$stats{reported}{$sectionId})." | ".
                                               sprintf("%8i",$stats{unreported}{$sectionId})." |\n";
  }
  print "==================================\n";
}

