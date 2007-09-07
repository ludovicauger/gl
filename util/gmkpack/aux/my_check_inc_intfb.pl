#!/usr/bin/perl  -I/cnrm/gp/mrpm/mrpm602/public/bin/gmkpack.6.2.3/aux

use strict;
use warnings;
#use lib "/home/rd/rdx/bin/ccscripts/perl";
use Fortran90_stuff;

{
  my (@files);
  (@files) = @ARGV;
  &setup_parse();
  for (@files) {
    my (@interface_block);
    my (%prog_info);
    my (%calls,%intfbs);
    my $fail=0;
    chomp;
 # Read in lines from file
    my $fname = $_;
    my @lines = &readfile($fname);
    my @statements=(); 
    &expcont(\@lines,\@statements);
    &study(\@statements,\%prog_info);
    &getcalls(\@statements,\%calls,\%intfbs);
    foreach my $intfb (keys (%intfbs)) {
      print "INCLUDE $intfb\n";
    }
    foreach my $call (keys (%calls)) {
      print "CALL $call\n";
    }
  }
}

sub getcalls {
  my($statements,$calls,$intfbs) = @_;
  foreach my $href (@$statements) {
    if($href->{content} eq 'CALL') {
      $_=$href->{statement};
      /^\s*CALL\s+([A-Z]\w*)/i;
      $$calls{lc($1)}++;
    }
    elsif($href->{content} eq 'IF') {
      if($href->{content2} eq 'CALL') {
	$_=$href->{statement};
	/\bCALL\s+([A-Z]\w*)/i;
	$$calls{lc($1)}++;
      }
    }
    elsif($href->{content} eq 'include') {
      $_=$href->{statement};
      /["](\S+)\.intfb\.h["]/;
      $$intfbs{lc($1)}++;
    }
  }
}
	
    
