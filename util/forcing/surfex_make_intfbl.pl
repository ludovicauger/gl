#!/usr/bin/perl

use strict;
use warnings;
use surfex_Fortran90_stuff;
use Data::Dumper;

$Data::Dumper::Indent = 1;
{
  my (@files);
  (@files) = @ARGV;
  &setup_parse();
  my $locintfbldir=$ENV{LOC_INTFBDIR} or die "LOC_INTFBDIR not defined ";
  my $intfbldir=$ENV{INTFBDIR} or die "INTFBDIR not defined ";
  our $study_called;
  for (@files) {
    my (@interface_block);
    my (@line_hash);
    chomp;
    # Read in lines from file
    my $fname = $_;
    print STDERR "\nWorking on file $fname\n";
    my $intf = 0;
    my @statements=();
    my %prog_info=();
    my @lines = &readfile($fname);
    if (grep(/^\s*!INTF_END/,@lines)) {
	  my @intf = ();
	  &extract_essentials_for_interface_block(\@lines,\@intf,\%prog_info);
	  @lines=@intf;
	  $intf = 1;
    }
    else {
	  &expcont(\@lines,\@statements);
	  $study_called=0;
	  &study(\@statements,\%prog_info);
    }
    print STDERR Dumper(\%prog_info);
    unless($prog_info{is_module}) {
      if (!$intf) {
        $fname=~s#.*/(.+)$#$1#;
	    &create_interface_block(\@statements,\@interface_block,$fname);
	    &cont_lines(\@interface_block,\@lines,\@line_hash);
      }

      #-- get rid off PARAMETER stmts which have KIND-expression, as they should be out of context
      {
	    my $cmt = "";
	    my $incont = 0;
	    for (@lines) {
	      if (m/,\s*parameter\b/i) { # contains , PARAMETER 
		    if (m/::\s*\w+\s*=\s*(\w+)/ && !m/=.*kind\s*\(/i) {
		      $cmt = ""; # An empty string by default
		    }
		    else {
              #$cmt = "\!\!make_intfbl.pl\!\! "; # make this as a comment
		      $cmt = ""; # An empty string also this case for time being
		    }
	      }
	      elsif (!m/^\s*&/) { # if not a continuation line ...
		    $cmt = ""; # Set back to empty string
	      }
	      s/^/$cmt/; # insert (prepend) a comment or an empty string
        }
      }
      #my $int_block_fname=lc($prog_info{unit_name}[0]).".F90";
      my $int_block_fname=$fname;
      $int_block_fname=~s/^/modi_/;

      my $ofname=$intfbldir.'/'.$int_block_fname;
      my $remake=1;
      if ( -f $ofname ) {
    	my @oldlines=&readfile($ofname);
    	$remake=0 if(&eq_array(\@oldlines, \@lines));
    	print STDERR "INTERFACE BLOCK $int_block_fname UNCHANGED \n" unless ($remake);
      }
      if($remake) {
    	print STDERR "WRITE INTERFACE BLOCK $int_block_fname \n";
    	$int_block_fname=$locintfbldir.'/'.$int_block_fname;
    	print STDERR "$int_block_fname \n";
    	&writefile($int_block_fname,\@lines);
      }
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
