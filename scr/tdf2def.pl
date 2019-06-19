# tdf to def converter, extracted from mSMS.pl
# Ole Vignes, June 2019

use FileHandle;
STDOUT->autoflush(1);
STDERR->autoflush(1);

# 1.  Command Line Arguments
#     ----------------------
# 1.1 defaults
&DefaultCLA;

# 1.2 analyse ARGV
$help = 1 if ($#ARGV < 0 );

while ( $#ARGV >=0 )  {
   $_ = $ARGV[0];
   if ( s/^--// ) {
      if ( /^de?b/   ) { $DEBUG = 2;
			 ( $DEBUG = $ARGV[1], shift ) if
			     ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ ); }
      elsif ( /^he/     ) { $help  = 1; }
   } else {
      $msms = $_;
   }
   shift;
}

# 1.3 check format
$DEBUG =~ /^\d+$/ || (&DefaultCLA, $help = 1);
$msms  =~ /^\w+$/  || (&DefaultCLA, $help = 1);

# 2.  help!
#     -----

print <<EOH if $help;
usage: $0 [--help] [--debug debuglevel] [suite_definition]
        --help          print this message

suite_definition is the file name without the extension (.def. or .tdf),
default is `msms'.
EOH
#` (to make emacs perl-mode happy)

# 3.  actions as per command line arguments
#     -------------------------------------
# 3.0 preliminaries

$SIG{CHLD} = 'IGNORE'; # ignore signals from child processes

push ( @INC, split(/:/,$ENV{PATH}) ); #  unless grep m(^./scripts$/), @INC; # search for libs in PATH

# look for suite specific configuration file
eval { require "$msms.pm" };
if ( $@ ) {
   print STDERR "$@\n";
   print STDERR "No suite specific definitions ($msms.pm) loaded.\n";
} else {
   print STDERR "Loaded suite configuration $msms.pm.\n";
}

# 3.1 parse template file
PrepDef($msms);

# exit with MSMS return code
exit 0;

# ------------------------------------------------------------------------------
sub DefaultCLA{
# DefaultCLA: set command line arguments to their defaults
# synopsis: &DefaultCLA
# author: Gerard Cats, 15 June 2000
   $DEBUG = 0;
   $help  = 0;
   $msms  = "msms";
}
# ------------------------------------------------------------------------------
sub PrepDef{
# PrepDef: create .def file from template .tdf
# by inserting environment variables and evaluating function calls
# synopsis: PrepDef($DefinitionFile)
# author: Gerard Cats, 14 June 2000
# replace ! by #, if the first non-white character on a line
#               (this for future pre-processing by cpp)
# interpret conditional blocks (ifeq, ifgt, iflike etc.)
# interpret loops with arbitrary nesting
# replace $ENV{V} by the value of the environment variable V
# replace function calls &f() by the function result
# evaluate [ ] tests in completes

#     -----------------

   my $suite = shift (@_);
   local ($inp, $out, $line);
   local $pre = 0;
   local $ns = 0;                 # nesting depth of suite
   local $nf = 0;                 # nesting depth of families
   local $nt = 0;                 # nesting depth of task
   local $indent = "";            # initial indent in the html file
   local $iflevel = 0;            # conditional block level indicator
   local @activeblock = ();       # activity indicator for conditional blocks
   local $activeblock;            # shorthand indicator for active conditional block
   local $LNr = 0;                # input line counter
   local $LNc = 1;                # line counter for start of comment paragraphs
   local $LNu = 0;                # if non-zero line number update is to be done before next line scan
   local $loop = 0;               # if n, now reading interior of loop n
   local $inloop = 0;             # if n, now processing lines within loop n
   local $activeloop;             # indicator for active loop block
   local $count = 0;              # counter for nested loops (working variable)
   local @count = ();             # counter for nested loops at the same nesting level
   local @LoopBody = ();          # buffers for loop interiors
   local @LineBuf = ();           # temporary line buffers for loop interiors
   local (@istart,@istop,@istep); # loop properties
   local (@index,@frmt,@llnr);    # loop properties
   local (@ii,@ff);               # loop index properties
   local $pbuf = "";              # a print out buffer
   local $contline = '';          # continuation line buffer for if/elsif-statements
   local %MY = ();                # for local "my" variables

# find template in path
   $inp = findpath($ENV{PATH}, "$suite.tdf", 'r' ) ||
          die "FATAL ERROR, couldn't locate file $suite.tdf in $ENV{PATH}; stopped";
   &ResolveInc($suite) ;
   $inp = findpath($ENV{PATH}, "$inp", 'r' ) ||
          die "FATAL ERROR, couldn't locate file $inp in $ENV{PATH}; stopped";
   open(IN,"<$inp") || die "FATAL ERROR, couldn't open input file $inp: $!; stopped";
   $out = "$suite.def";
   open(OUT,">$out") || die "FATAL ERROR, couldn't open output file $out: $!; stopped";
   $out = "$suite.html";
   open(HTML,">$out") || die "FATAL ERROR, couldn't open output file $out: $!; stopped";



# parse the template file line by line
   LINE: while ( $_ = shift(@{$LineBuf[$inloop]}) || <IN> ) {
      $LNr = $LNu if $LNu;
      $LNr++;
      $LNu = 0;

# treat continuation lines, but only in if/elsif
      if ( $pre and /\\$/ ) {
	 if ( /^\s*(if|elsif)/ or $contline ) {
	    chomp; chop;  # remove terminating \
	    s/^\s{2,}/ /;  # squash multiple leading spaces
	    $contline .= $_;
	    next LINE;
	 }
      }
      if ($contline) {
	 s/^\s{2,}/ /;  # squash multiple leading spaces
	 $_ = $contline . $_;
	 $contline = '';
      }

# flush print buffer from former scan
      if ($pbuf) {
        if ( $ENV{SCHEDULER} eq 'ECFLOW' ) {
          $pbuf =~ s/SMSTRIES/ECF_TRIES/g  ;
          $pbuf =~ s/complete( {1,})1/defstatus complete/g  ;
        } 
        print OUT $pbuf;
        $pbuf = "";
      }

# process html (in $line) between <PRE> and </PRE>
      if ( /^<\/PRE>$/ ) {
         $pre=0;
         $LNc = $LNr;
       }

# the html file is a copy, but with some html added
      $line = $_;
      if ( $pre ) {
         $line =~ s(<)(&lt;)g;
         $line =~ s(>)(&gt;)g;
      }
      $line =~ s(<PRE>)(<BLOCKQUOTE><FONT COLOR="#CC0000"><PRE>)ig;
      $line =~ s(</PRE>)(</PRE></FONT></BLOCKQUOTE>)ig;

# the following block causes the indent marks
      if ( $pre ) {
         if ( /^\s*endsuite/ )  { $ns=0; $nf=0; $nt=0; }
         if ( /^\s*endfamily/ ) { $nf--; $nt=0; }
         if ( /^\s*endtask/ )   { $nt=0; }
         if ( /^\s*task/ )      { $nt=0; }
         if ( /^\s*family/ )    { $nt=0; }
         if ( /^\s*suite/ )     { $nf=0; $nt=0; }
         $indent = '<FONT COLOR="#00E0FF">' . '|  ' x ($ns+$nf+$nt) . '</FONT>' . $indent;
         $indent = "" if ( /^\s*if(eq|ne|lt|gt|le|ge|like|notlike|\b)/ ||
                           /^\s*elsif(eq|ne|lt|gt|le|ge|like|notlike|\b)/ ||
                           /^\s*else/ ||
                           /^\s*endif/ ||
                           /^\s*[!#]/ || ! $ns );
         $indent = "" if ( /^\s*loop/ || /^\s*endloop/ );
         $line =~ s(^\s*\([^\s]\))($indent$1) if ($ns);
         if ( /^\s*task/ )   { $nt=1; }
         if ( /^\s*family/ ) { $nf++; $nt=0; }
         if ( /^\s*suite/ )  { $ns=1; $nf=0; $nt=0; }
         if ( /\\$/ )        { $indent = "    "; }     else { $indent = ""; }
      }

# print to HTML
      print HTML $line unless ($inloop);

# print a line number line to OUT if not between <PRE>'s
      if ( /^<PRE>$/ ) {
         $pre=1;
         print OUT "#line $LNc - $LNr: comment\n" unless ( $loop || $DEBUG == 0 ) ;
         push @{$LoopBody[$loop][$count]}, $_ if $loop; # add to loop body for correct line count
         next LINE;
      }
      if ( ! $pre ) {
         push @{$LoopBody[$loop][$count]}, $_ if $loop; # add to loop body for correct line count
         next LINE;
      }

      $activeblock = ( $iflevel == 0 ||
                       ($iflevel && ( ( $activeblock[$iflevel] > 0 && ! /^\s*elsif/ ) ||
                       ( $activeblock[$iflevel] == 0 && /^\s*elsif/ ) ) )
                     );

# replace ! by #
      s/^(\s*)\!/$1#/;

# replace environment variables unless in comment, read-loop mode (except loop head), or inactive conditional block
# also drop it in pure if-statements and [] tests as these will be eval'ed by perl anyway
      my $do_replace = ( ( ! /^\s*#/ && ! $loop ) || /^\s*loop/ ) && $activeblock
			   && ! /^\s*(els)?if\b/ && ! /^\s*complete\s*\[/ ;
      if ( $do_replace ) {
         while (s/\$ENV\{(\w+)\}/$ENV{$1}/) {
            die "FATAL ERROR, $inp line $LNr: $1 not in the environment; stopped" unless exists $ENV{$1};
         }
      }

# loop processing
# there are two layers of operation:
#  1. reading the loop content ($loop >0)
#  2. processing the loops ($inloop >0)
      if ( /^\s*loop\s*\((\w+),([^,]+),([^,]+)(.*)\)/ ) {
         $loop++;
         $count[$loop] = 0 unless (defined $count[$loop]);
         $count[$loop]++;
         $count = $count[$loop];
         $index[$loop][$count] = $1;
         $istart[$loop][$count] = $2;
         $istop[$loop][$count] = $3;
         $istep[$loop][$count] = 1;
         my $tmp = $4;
         if ( $tmp =~ /^,.+$/ ) { $istep[$loop][$count] = substr($tmp,1); }
         if ( $loop > 1 ) { # nested loops
            # register nested loop in the parent loop body
            push @{$LoopBody[$loop-1][$count[$loop-1]]}, "nestloop $count $istart[$loop][$count] $istop[$loop][$count] $istep[$loop][$count]\n";
         }
         my $chars = length($istart[$loop][$count]);
         if ( $chars == length($istop[$loop][$count]) ) {
            $frmt[$loop][$count] = "%0${chars}d";
         } else {
            $frmt[$loop][$count] = '';
         }
         $llnr[$loop][$count] = $LNr - 1; # the -1 is to account for the following info line
         push @{$LoopBody[$loop][$count]}, "#line $LNr loop ${loop}.${count} -- $index[$loop][$count] = \@$index[$loop][$count]\@\n" if $DEBUG > 0;
         next LINE;
      }
      if ( /^nestloop (\d+) (\S+) (\S+) (\S+)$/ ) {
         die "FATAL ERROR, nestloop detected without being in loop processing mode; stopped at $inp line $LNr\n" unless $inloop;
         $LNr--;               # adapt line counter
         $inloop++;            # dive into nested loop
         $count[$inloop] = $1; # identifiy the nested loop
         $count = $count[$inloop];
         # reestablish nested loop command line
         $istart[$inloop][$count] = eval $2; die "Bad nested loop start: $@\n" if($@);
         $istop[$inloop][$count] = eval $3; die "Bad nested loop stop: $@\n" if($@);
         $istep[$inloop][$count] = eval $4; die "Bad nested loop step: $@\n" if($@);
         # variable substitution in nested loop command
         for my $loop (1 .. $inloop - 1) {
            $istart[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            $istop[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            $istep[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            # substitute any pointer to a former index
            /()/; # empty $1
            $istart[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
            /()/; # empty $1
            $istop[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
            /()/; # empty $1
            $istep[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
         }
         # set the nested loop index
         $ii[$inloop] = $istart[$inloop][$count];
         if ($ii[$inloop] <= $istop[$inloop][$count]) {
            @{$ff[$inloop]} = ();
            $ff[$inloop][0] = ( $frmt[$inloop][$count] ? sprintf($frmt[$inloop][$count], $ii[$inloop]) : $ii[$inloop] );
         }
         @{$LineBuf[$inloop]} = @{$LoopBody[$inloop][$count]};
         $LNr = $llnr[$inloop][$count];
         next LINE;
      }
      if ( /^\s*endloop/ ) {
         die "FATAL ERROR, endloop without matching loop, $inp line $LNr; stopped\n" unless $loop;
         $ii[$loop] = $istart[$loop][$count];
         if ($ii[$loop] <= $istop[$loop][$count]) {
            @{$ff[$loop]} = ();
            $ff[$loop][0] = ( $frmt[$loop][$count] ? sprintf($frmt[$loop][$count], $ii[$loop]) : $ii[$loop] );
            if ($loop == 1 ) { # end of outermost loop encountered, start processing loop bodies
               $inloop = 1;
               @{$LineBuf[$loop]} = @{$LoopBody[$loop][$count]};
            }
         }
         $LNr = $llnr[$loop][$count] if ($loop == 1);
         $loop--;
         $count = $count[$loop] if ($loop);
         next LINE;
      }
      if ( $loop ) {
         # read in line of the current loop body
         push @{$LoopBody[$loop][$count]}, $_;
         next LINE;
      }
      if ( $inloop ) {
         # do variable substitution down to current nesting level
         for my $loop (1 .. $inloop) {
            s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            # substitute any pointer to a former index of the loop
	    while ( /\@$index[$loop][$count[$loop]]-(\d+)\@/ ) {
	       my $i = $1;
	       $_ = $` . $ff[$loop][$i] . $';   #'
	       if ( $activeblock && $i && $ii[$loop] - $i < 0 ) {
		  die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
	       } 
	    }
         }
         # check whether current loop body is processed
         while ($inloop > 0 and $#{$LineBuf[$inloop]} < 0) {
            # increment the loop index, and repeat the loop body, if appropriate
            $activeloop = ( $istart[$inloop][$count] =~ /^\-?\d+$/ &&
                            $istop[$inloop][$count] =~ /^\-?\d+$/ &&
                            $istep[$inloop][$count] =~ /^\-?\d+$/
                          );
            $ii[$inloop] += $istep[$inloop][$count] if $activeloop;
            if ($activeloop && $ii[$inloop] <= $istop[$inloop][$count]) {
               # add the incremented index to the list of formated indices, so former indices are still availabe for substitution
               unshift @{$ff[$inloop]}, ( $frmt[$inloop][$count] ? sprintf($frmt[$inloop][$count], $ii[$inloop]) : $ii[$inloop] );
               @{$LineBuf[$inloop]} = @{$LoopBody[$inloop][$count]};
               $LNu = $llnr[$inloop][$count];
            } else {
               $pbuf .= sprintf "#line %d end loop $inloop.$count\n", $LNr + 1 if $DEBUG > 0 ;
               $inloop--;
               # clean the loop buffers, if all loops are processed
               if ($inloop == 0) {
                  @LoopBody = ();
                  @count = ();
                  $count = $count[1];
                  $LNu = $LNr + 1;
               } else {
                  $count = $count[$inloop];
                  if ($#{$LineBuf[$inloop]} < 0) {
                     $LNu = $llnr[$inloop][$count];
                     $LNr++;
                  } else {
                     $LNu = $LNr + 1;
                  }
               }
            }
         }
         if ( ! $activeblock && /^\#line (\d+) loop/ && $DEBUG > 0) {
            # print indication for inactive loops for the sake of completeness
            s/\#line (\d+) loop/\#line $1 inactive loop/;
            $pbuf = $_;
            next LINE;
         }
      }

# evaluate function calls under same conditions as for environment variables, but after @X@ replacement
      if ( $do_replace ) {
         while ( /\&[\w_]+\([^\)]+\)/ ) {
            my $result = eval $&;
	    die "FATAL ERROR, $inp line $LNr: $@\n" if ($@);
	    $_ = $` . $result . $';   #'
         }
         while (s/\$MY\{(\w+)\}/$MY{$1}/) {
            die "FATAL ERROR, $inp line $LNr: $1 not a my variable; stopped" unless exists $MY{$1};
         }
      }

# check for local "my" variables
      if ( /^\s*my\s+(\w+)\s*=\s*(.+)$/ ) {
	 $MY{$1} = $2;
	 next LINE;
      }

# treat conditional blocks (if constructs)
# format: ifeq (string1,string2)  spaces between ( and ) are significant!
#
# $iflevel indicates the nesting level of the currently read line
# $activeblock[] indicates for each nesting level the status of 
# the conditional block processing:
#
#   0: a block with condition fulfilled has not been found yet
#   1: an if|elsif-block with condition fulfilled is currently read
#   2: an else block with condition fulfilled is currently read
#  -1: processing of the active block has finished, following blocks are to be ignored
#  -2: processing of the active block has finished, following blocks are to be ignored,
#      and no further "else" or "elsif" is allowed

# treat inactive if-blocks
      if ( $iflevel && $activeblock[$iflevel] < 1 ) {
         if ( /^\s*endif/ ) {
            print OUT "#line $LNr endif ($iflevel)\n" if $DEBUG > 0 ;
            $iflevel--;
            next LINE;
         }
         if ( /^\s*if(eq|ne|lt|gt|le|ge|like|notlike)\s*\(([^,]*),([^)]*)/ ) {
            $iflevel++;
            print OUT "#line $LNr inactive if $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            $activeblock[$iflevel] = -1;
            next LINE;
         }
         if ( /^\s*if\s*\((.+)\)/ ) {
            $iflevel++;
            print OUT "#line $LNr inactive if '$1' ($iflevel)\n" if $DEBUG > 0 ;
            $activeblock[$iflevel] = -1;
            next LINE;
         }
         if ( /^\s*elsif(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)/ ) {
            die "FATAL ERROR, found extra elsif after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 1 if (eval "\"$2\" $1 \"$3\"" ? 1 : 0);
            } else {
               print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*elsif\s*\((.+)\)/ ) {
            die "FATAL ERROR, found extra elsif after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif '$1' ($iflevel)\n" if $DEBUG > 0 ;
	       my $test = $1;
	       my $ret = eval $test;
               die "line $LNr elsif: '$test': $@\n" if($@);
               $activeblock[$iflevel] = 1 if ($ret);
            } else {
               print OUT "#line $LNr inactive elsif '$1' ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*elsif(like|notlike)\s*\(([^,]*),([^)]*)/ ) {
            die "FATAL ERROR, found extra elsif$1 after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 1 if ($1 eq "like" && $2 =~ /$3/);
               $activeblock[$iflevel] = 1 if ($1 eq "notlike" && $2 !~ /$3/);
            } else {
               print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*else/ ) { # if the else block is the "true branch"
            die "FATAL ERROR, found extra else after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr else ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 2;
            } else {
               print OUT "#line $LNr inactive else ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         next LINE;
      }

# test if condition and active block treatment
      if ( /^\s*if(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)/ ) {
         $iflevel++;
         print OUT "#line $LNr if $2 $1 $3 ($iflevel)\n"  if $DEBUG > 0 ;
         if ( eval "\"$2\" $1 \"$3\"" ? 1 : 0 ) {
           $activeblock[$iflevel] = 1;
         } else {
           $activeblock[$iflevel] = 0;
         }
         next LINE;
      }
      if ( /^\s*if\s*\((.+)\)/ ) {
         $iflevel++;
         print OUT "#line $LNr if '$1' ($iflevel)\n" if $DEBUG > 0 ;
	 my $test = $1;
	 my $ret = eval $test ? 1 : 0;
	 die "line $LNr if: '$test': $@\n" if($@);
	 $activeblock[$iflevel] = $ret;
         next LINE;
      }
      if ( /^\s*if(like|notlike)\s*\(([^,]*),([^)]*)/ ) {
         $iflevel++;
         print OUT "#line $LNr if $3 $1 $2 ($iflevel)\n" if $DEBUG > 0 ;
         if ( $1 eq "like" ) {
            if ( $2 =~ /$3/ ) {
               $activeblock[$iflevel] = 1;
            } else {
               $activeblock[$iflevel] = 0;
            }
         } else {
            if ( $2 =~ /$3/ ) {
               $activeblock[$iflevel] = 0;
            } else {
               $activeblock[$iflevel] = 1;
            }
         }
         next LINE;
      }
      if ( /^\s*endif/ ) {
         print OUT "#line $LNr endif ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = 0;
         $iflevel--;
         next LINE;
      }

# test alternatives to if-test; can only come here if
# the previous branch was the true branch; so skip the rest
      if ( /^\s*elsif(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)\)/ ||
           /^\s*elsif(like|notlike)\s*\(([^,]*),([^)]*)\)/ ||
           /^\s*elsif\s*\((.+)\)/ ) {
         die "FATAL ERROR, cannot associate elsif to any if-construct, line $LNr, stopped\n" if ($iflevel == 0 || $activeblock[$iflevel] == 2);
         print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = -1;
         next LINE;
      }
      if ( /^\s*else/ ) {
         die "FATAL ERROR, cannot associate else to any if-construct, line $LNr, stopped\n" if ($iflevel == 0 || $activeblock[$iflevel] == 2);
         print OUT "#line $LNr inactive else ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = -2;
         next LINE;
      }
# end of if processing

# evaluate [ test ] in complete
      if ( $activeblock && ! $loop && /^(\s*complete)\s*\[(.+)\]\s*$/ ) {
         my $comp = $1;
	 my $test = $2;
         my $ret = eval $test ? 1 : 0;
	 die "FATAL ERROR, line $LNr, [ $test ]: $@" if($@);
	 print OUT "#line $LNr [ $test ] -> '$ret'\n" if $DEBUG > 0 ;
         next LINE unless $ret;   # no need to include 'complete 0'
	 $_ = "$comp 1\n";
      }

      if ( $ENV{SCHEDULER} eq 'ECFLOW' ) {
        s/SMSTRIES/ECF_TRIES/g  ;
        s/complete( {1,})1/defstatus complete/g;
        if ( $ENV{PLAYFILE} eq 'climsim' ) {
        s/repeat date YMD.*/repeat enumerated YMD $ENV{climsim_ym}/g;  # Converts "repeat date" only for climsim playfile
        }
      }
      print OUT;

   }

   die "FATAL ERROR, missing endloop in template file; encountered EOF while scanning for loop body\n" if ($loop);
   die "FATAL ERROR, missing endif in template file; encountered EOF while parsing conditional body\n" if ($iflevel);

   close(IN);
   close(OUT);
   close(HTML);
}
# ------------------------------------------------------------------------------
sub findpath {
# findpath: find a file in a path
# synopsis: $full_path=findpath($Path,$File,$Mode)
#                      || die "couldn't locate $File in $Path; stopped";
# findpath works like GNU-findpath (3C)
# author: Gerard Cats, 29 May 2000

   local($dir);
   my $Path = shift(@_);
   my $File = shift(@_);
   my $Mode = shift(@_);
   $_ = $File;
   if (/^\//)
# the path is not relative:
      { testmode($Mode,"$File") && return "$File"}
   else
# the path may be relative:
   {  foreach $dir (split(/:/,$Path)){
      if ( $dir eq "" ) {
# an empty path component returns unadourned file
         testmode($Mode,"./$File") && return "$File" ;
      }
      testmode($Mode,"$dir/$File") && return "$dir/$File" ;
      }
   }
   return "";
}
# ------------------------------------------------------------------------------
sub testmode{
# testmode: test whether a file has all required modes
# synopsis: $success=testmode($Mode, $File)
# returns 1 if file $file exists and all modes in $mode are true for it, else 0
# author: Gerard Cats, 29 May 2000

   my ($Mode, $File) = @_;
   ( -e $File ) || return 0;
   $_ = $Mode;
   /r/ && (! -r _ ) && return 0;
   /w/ && (! -w _ ) && return 0;
   /x/ && (! -x _ ) && return 0;
   /f/ && (! -f _ ) && return 0;
   /b/ && (! -b _ ) && return 0;
   /c/ && (! -c _ ) && return 0;
   /d/ && (! -d _ ) && return 0;
   /p/ && (! -p _ ) && return 0;
   /u/ && (! -u _ ) && return 0;
   /g/ && (! -g _ ) && return 0;
   /k/ && (! -k _ ) && return 0;
   /s/ && (! -s _ ) && return 0;
   return 1;
}

#-----------------------------------------------------------------------
sub ResolveInc{

   my $suite = shift (@_);
   #
   # Incorporate include files
   # We do not yet handle several levels of include files
   #

   open(IN,"<$inp") || die "FATAL ERROR, couldn't open input file $inp: $!; stopped";
   $inpi="$ENV{HM_DATA}/".$suite.".tdfinc";
   print STDERR "Open include parsed file $inpi \n";
   open(OUT,">$inpi") || die "FATAL ERROR, couldn't open intermediate input file $inpi: $!; stopped";
   my $pre = 0;
   while ( <IN> ) {
      $pre = 1 if ( /^<PRE>$/ );
      $pre = 0 if ( /^<\/PRE>$/ );
      if ( $pre and $_ =~ /^\s*include\s/ ) {
      chomp ;
       @inc = split(" ") ;
        $inc = findpath($ENV{PATH}, "$inc[1]", 'r' ) ||
            die "FATAL ERROR, couldn't locate include file $inc[1] in $ENV{PATH}; stopped";
        open(INC,"<$inc") || die "FATAL ERROR, couldn't open input include file $inc: $!; stopped";
        print STDERR " include $inc \n";
        print OUT "# Start of $inc \n" if $DEBUG > 0 ;
        while ( <INC> ) {
           print OUT $_ ;
        }
        close(INC);
        print OUT "# End of $inc \n" if $DEBUG > 0 ;
      }
     print OUT $_ ;

   }

   close(OUT);
   close(IN);
   $inp = $inpi ;

}
