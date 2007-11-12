package Html;

require Exporter;

@ISA = qw(Exporter);
@EXPORT = qw(ShowFile ShowText);
@EXPORT_OK = qw(DEBUG);

$VERSION = "1.00";

=head1 NAME

ShowFile, ShowText - display html (naivly)

=head1 SYNOPSIS

use Tk;
use Html;

ShowFile(URL, MainWindow)
or
ShowText($text, MainWindow)

=head1 DESCRIPTION

This package displays HTML from a file or from a variable holding the
text. It has been built on top of Tk (version 800.015).

In the user's mainwindow, a toplevel widget is opened, within which to
display HTML, either from a local file (ShowFile) or from a text.
If ShowFile is called with a URL that is deemed not to be a local file (i.e.
starting with https?:) `mozilla' is invoked, in the hope that
mozilla is available..

This package has been designed for ease of installation (simply put
the file Html.pm in one of the @INC directories, and 'use Html'), but
you'll find it slow and missing many facilities. If you get too
much annoyed with these disadavantages, try the 'mozilla' button to
etscape them.

=head1 BUGS

The methods applied are simple, naive, and buggy. The following are known:
In tables, all formatting is suppressed
The edit-> search option does not search tables
Both of these are because the table entries are separate text widgets.

I guess that I developed the package in too low a perl version (5.004)

=head1 AUTHOR

Gerard Cats, 4 February 2001

=cut

# the following should be `our' ???
my $HtmlMW; 	# the main window for display
my $HtmlText;	# the text to be displayed
my $HtmlTextWindow;		# the text part of that window
my $fw;		# the file name entry of that window
my $HtmlFilename;	# the file name, current file
my @history;	# history of file names
my $sw;		# the status line of the display window
my $status;	# the status (help if over a button)
my $HtmlHistoryWindow;		# history window
my $HtmlHistoryListbox;		# listbox in it
my @FNTS = ();	# list of font sizes -1, 0, 1, 2, 3
my $FNTsize;	# default font size
my @Hfnts;	# to be used for h1 .. h7
my $nsDwref;	# [*FH, nsDw] for the mozilla diagnostics
my $nsDw;	# the mozilla diagnostics window

# ------------------------------------------------------------------------------
sub ShowFile{
## ShowFile: Show an html file
## synopsis: ShowFile($URL, $mainWindow, $force_reload );
## author: Gerard Cats, 20 January 2001

   my ( $URL, $mainW, $force_reload ) = @_;
   if ( $URL =~ /^https?:/i ) {
      Rnetscape( $URL, $mainW );
      MaintainHistory( $URL );
      return;
   }

   return "" unless ( Tk::Exists($mainW) );

   MakeWindow($mainW);

# force reload?
   $HtmlFilename = "" if defined($force_reload);

# forget previous tag in filename
   $HtmlFilename =~ s/#.*//;

   my ($url, $tag ) = ($URL =~ /(.*)#(.*)/);    # if there is a #
   ( $url = $URL, $tag ="" ) unless $tag;       # or if there isn't
   if ( $url ) {                                # a file component is given
      my $cf = $HtmlFilename;			# the current file
      $url =~ s(file:/+)(/)i;                   # if file://, make it a full path
      $url =~ s(^~/)($ENV{HOME}/);              # if ~/, make it $HOME/
      unless ( $url =~ m(^/) ) {                # not a full path yet
            $cf =~ s/(.*)\/+.*/$1/ and $url = "$cf/$url";
      }
      $url =~ s(/*$)();
      $url .= "/index.html" if (-d $url);       # a directory? -> use index.html

      unless ( $url eq $HtmlFilename ) {	# filename changed -> read
         local(*FH);
         if ( open(FH,"<$url") ) {
            $HtmlText = "";
            $status = "loading $url";
            while (<FH> ) { $HtmlText .= $_ };
            close(FH);
            $status = "loaded $url";
# did the user mean to open a local file?
         } elsif ( open(FH,"<$URL") ) {
            $HtmlText = "";
            $status = "loading $URL";
            while (<FH> ) { $HtmlText .= $_ };
            close(FH);
            $status = "loaded $URL";
         } else {
            $status = "could not open $url or $URL:\n$!";
            return 0;
         }
      }
   }
# Show
   ShowText($HtmlText, $mainW, $url . ( $tag ? "#$tag" : "" ) );
}
# ------------------------------------------------------------------------------
sub MaintainHistory{
## MaintainHistory: add a URL to history
## synopsis: MaintainHistory($URL);
## author: Gerard Cats, 24 January 2001
   my ( $url ) = @_;
   unless ( grep m(^$url$), @history ) {
      push( @history, $url );
      if ( Tk::Exists($HtmlHistoryListbox) ) {
         my $cl = $#history;
         $HtmlHistoryListbox -> insert('end', $url);
         $HtmlHistoryWindow -> configure (-height => $#history + 2 ) if $cl < 25;
      }
   }
}
# ------------------------------------------------------------------------------
sub ShowText{
## ShowText: display a (piece of) html
## synopsis: ShowText($html, $mainWindow, $currentfile);
## $currentfile is optional. If present, it will be used to provide the base address
## for links to other files
## author: Gerard Cats, 16 January 2001
   my ( $text, $mainW, $currentfile ) = @_;

   MakeWindow($mainW);

# forget previous tag in filename
   $HtmlFilename =~ s/#.*//;

# new filename:
   my ($url, $tag ) = ($currentfile =~ /(.*)#(.*)/);    # if there is a #
   ( $url = $currentfile, $tag ="" ) unless $tag;       # or if there isn't

# if the filename is not set, this may be a tag in the old file
   $url = $HtmlFilename if ( $HtmlFilename and $tag and not $url);

# if the filename did not change:
   if ( $HtmlFilename and $HtmlFilename eq $url ) {
      GotoTag($tag);
      return;
   }

# construct the filename and the text shown

   $HtmlFilename = $url . ( $tag ? "#$tag" : "" );
   $HtmlText = $text;

# proces the text
   $text =~ s/<!--.*?-->//gs;	# remove comments (non-nested)
   @html = split (/(<.*?>)/,$text );	# split html in segments

   my $wtitle=$HtmlFilename;	# window title
   my $LL = 40;	# number of - to represent hr
   my $result = "";             # output accumulator
# state indicators:
# list processing:
# overall quantities
   $intitle = 0;		# set to 1 while processing the title
   $inpre = 0;			# is this a preformatted segment?
   $intable = 0;		# table depth

# the tag for fonts
   $DEFFNT= "rpn1h8";		# roman, proportional, non-bold, level h8 = normal
   $FNT= $DEFFNT;		# start with the default font
   SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
   @fonts=();			# stack of fonts

# the tags for indentList and indentBlockquote
   $HtmlTextWindow -> tagConfigure("indentList0", -lmargin1 => 0, -lmargin2 => 0 );
   $indentTag = "indentList0";
   $HtmlTextWindow -> configure( -tabs => [ 30 ] );
   @LoTags = ();		# list of current tags

   $status = 'parsing';
   $HtmlTextWindow -> delete('1.0','end');

# scan through text, and display
   $position = 0;		# start position in the text
   AdvanceText($HtmlTextWindow);		# start and finish!

# jump to the indicated tag
   GotoTag($tag);
}
# ------------------------------------------------------------------------------
sub AdvanceText{
## AdvanceText: scan over the text, as available in $html
## synopsis: &AdvanceText($localTextWindow);
## treat @html[$position .. $#html]; send it to the text widget $localTextWindow
##
## author: Gerard Cats, 23 January 2001
   my ( $localTextWindow) = @_;

   local $_;


   my $listdepth = 0;           # nesting depth of lists, blockquotes
   my $bulletlist =  defined( $bulletlist ) ? $bulletlist
	: "*+=#";    		 # list of bullets
   my $bulletll = length ($bulletlist);
   my @bullet;                  # bullet for the current list depth
                                # (use 0 for an ordered list)
   my $bullet = 0;		# pointer to where we are in $bulletlist
   my @itemnr;                  # item number in list at depth listdepth
# formatting
   my $word;                    # word in a text segment
   my $tmp;                     # temporary
   my $href=0;                  # href counter
   my $aname=0;                 # count <a name=> nested inside <a href>
   my $indent = 0;		# level of indentation
   my $LL = 30;			# number of - to make up a <hr>

# tables:
   my ($nC, $nR) = ( 0, -1 );	# column, row number
   my @CR = ();			# count rows taken by `ROWSPAN'
   my $tableFrame;		# frame for table
   my $bgcolour = "#F4F4FF";	# default background colour
   my $fgcolour = "#000000";	# default foreground colour

   my ($htmltag, $qualifier, $endtag);	# tag, qulaifier, endtag?

   while ( $position <= $#html )  {
      $_ = $html[$position];
      if ( ( $endtag, $htmltag, $qualifier ) = /^<\s*(\/?)\s*(.+?)\b\s*(.*)>$/i ) {
      $htmltag   = lc( $htmltag );
# preformatting:
      if ( $htmltag eq "tt" ) {
         if ( $endtag ) {
		$inpre -- if $inpre;
		$FNT = pop @fonts;
         } else {
		$inpre ++;
		push @fonts, $FNT;
		$FNT =~ s/p/f/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
         next;
      }
      if ( $htmltag eq "pre" ) {
         if ( $endtag ) {
		$inpre -- if $inpre;
		$FNT = pop @fonts;
         } else {
		$inpre ++;
		push @fonts, $FNT;
		$FNT =~ s/p/f/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
	 $result = "\n";
         next;
      }

# bold, italic text
      if ( $htmltag eq "strong" || $htmltag eq "b" ) {
         if ( $endtag ) {
		$FNT = pop @fonts;
         } else {
		push @fonts, $FNT;
		$FNT =~ s/n/b/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
         next;
      }
      if ( $htmltag eq "em" || $htmltag eq "i" ) {
         if ( $endtag ) {
		$FNT = pop @fonts;
         } else {
		push @fonts, $FNT;
		$FNT =~ s/r/i/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
         next;
      }
# small?
      if ( $htmltag eq "small" ) {
         if ( $endtag ) {
		$FNT = pop @fonts;
         } else {
		push @fonts, $FNT;
		my ( $sizenow ) = ( $FNT =~ /...(.)/ ) ;
		my $incr = -1;
		$incr += $sizenow;
		$incr = 0 if ( $incr < 0 );
		$FNT =~ s/${sizenow}h/${incr}h/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
         next;
      }
# font: size and colour
      if ( $htmltag eq "font" ) {
         if ( $endtag ) {
		$FNT = pop @fonts;
		$fgcolour = pop @fgcol;
         } else {
		push @fonts, $FNT;
		my ( $sizenow ) = ( $FNT =~ /...(.)/ ) ;
		my $incr = 0;
		$incr = $1 if /size\s*=\s*([+-][0-9]*)/i;
		$incr += $sizenow;
		$incr = 4 if ( $incr > 4 );
		$incr = 0 if ( $incr < 0 );
		$FNT =~ s/${sizenow}h/${incr}h/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
		push @fgcol, $fgcolour;
		$fgcolour =  $1 if /color\s*=\s*"(.*?)"/i;
		eval { $localTextWindow -> tagConfigure("col$fgcolour", -foreground => $fgcolour) } if ( $fgcolour );
         }
         next;
      }

# a list:
      if ( $htmltag =~ /[uod]l/ ) {
         if ( $endtag ) {
		$listdepth -- if $listdepth;
		$indent -- if $indent;
		$indentTag = pop @indenttags;
         } else {
		$listdepth ++;
		$itemnr[ $listdepth ] = 0;
		$indent ++;
		push @indenttags, $indentTag;
         }
         $result = "\n";
         if ( $htmltag eq "ul" ) {
            if ( $endtag ) {
		$bullet -- if $bullet;
            } else {
		$bullet[ $listdepth ] = substr( $bulletlist, $bullet % $bulletll, 1);
		$bullet ++;
            }
         } else {
		$bullet[ $listdepth ] = 0;
         }
         next;
      }
# a list item
      if ( $htmltag eq "li" ) {
         unless ( $endtag ) {
		$itemnr[ $listdepth ] ++;
		$indentTag = "indentList$indent";
		if ( $bullet[ $listdepth ] ) {
		   $result = "\n$bullet[ $listdepth ]\t";
		} else {
		   $result = "\n$itemnr[ $listdepth ]\t";
		}
         }
         next;
      }
      if ( $htmltag eq "dt" ) {
         unless ( $endtag ) {
		$indentTag = "indentList$indent";
		$result = "\n";
         }
         next;
      }
      if ( $htmltag eq "dd" ) {
         unless ( $endtag ) {
		$indentTag = "indentBQ$indent";
		$result = "\n";
         }
         next;
      }
# blockquotes
      if ( $htmltag eq "blockquote" ) {
         if ( $endtag ) {
		$indent -- if $indent;
		$indentTag = pop @indenttags;
         } else {
		$indent ++;
		push @indenttags, $indentTag;
		$indentTag = "indentBQ$indent";
         }
         $result = "\n";
         next;
      }
# addresses
      if ( $htmltag eq "address" ) {
         if ( $endtag ) {
		$indent -= 2;
		$indent = 0 if ( $indent < 0 );
		$indentTag = pop @indenttags;
         } else {
		$indent += 2;
		push @indenttags, $indentTag;
		$indentTag = "indentBQ$indent";
         }
         next;
      }
# paragraphs, breaks
      if ( $htmltag eq "p" ) {
         unless ( $endtag ) {
		$result = "\n\n";
         }
         next;
      }
      if ( $htmltag eq "br" ) {
         unless ( $endtag ) {
		$result = "\n";
         }
         next;
      }
# sections
      if ( $htmltag eq "hr" ) {
         unless ( $endtag ) {
		$result = "\n" . "-" x $LL . "\n";
         }
         next;
      }
      if ( $htmltag =~ /h([1-7])/ ) {
         if ( $endtag ) {
		$FNT =~ s/h[1-8]$/h8/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         } else {
		my $level = $1;
		$FNT =~ s/h[1-8]$/h$level/;
         	SetFontTag($FNT) unless ( grep /$FNT/, $HtmlTextWindow -> tagNames() );
         }
         $result = "\n";
         next;
      }
# anchors
      if ( $htmltag eq "a" ) {
         if ( $endtag ) {
		if ( $aname ) { $aname --; next };
		map { $_ = '' if /^href/ } @LoTags;
         } else {
            if ( $qualifier =~ /(href|name)\s*=\s*"(.*?)"/i ) {
               my $tmp = lc($1);
               my $tgt = $2;
               if ( $tmp eq "name" ) {
		$HtmlTextWindow -> markSet($tgt, "end - 1 c");	#note: in the original textwindow!
		$HtmlTextWindow -> markGravity($tgt, 'left');		#note: in the original textwindow!
		$aname ++; # count how many <a name> within href
               } else {
		$tmp = "href" . $href ++;
		my $cursor = /https?:/i ? "hand1" : "arrow";
		$localTextWindow -> tagConfigure($tmp,
			-foreground => 'blue',
			-underline => 1,
		   );
		$localTextWindow -> tagBind($tmp,'<Button-1>',
 				sub { return ShowFile($tgt,$HtmlTextWindow) } );
		$localTextWindow -> tagBind($tmp,'<Any-Enter>',
				sub { $status = $tgt; shift->configure(-cursor=>$cursor) } );
		$localTextWindow -> tagBind($tmp,'<Any-Leave>',
				sub { $status = ""; shift->configure(-cursor=>'xterm') } );
		$aname = 0;
		push( @LoTags, $tmp); # this binds to the characters
               }
            }
         }
         next;
      }

# tables
# tr, td, \table: ignore outside tables, and also in nested tables
      if ( $intable == 1 ) {
         if ( $htmltag eq "td" ) {
            unless ( $endtag ) {
		my ( $rowspan, $colspan ) = ( 1, 1);
		$rowspan = $1 if ( /rowspan\s*=\s*"?\s*([0-9]*)/i );
		$colspan = $1 if ( /colspan\s*=\s*"?\s*([0-9]*)/i );
# find the next position
		$nR = 0 if ( $nR < 0 ); # no tr before td...
		$nC ++ while $CR[$nC];	# this cell taken by a previous rowspan
# open the cell
   		$localTextWindow = $tableFrame -> Scrolled("ROText", -scrollbars => 'osoe',
		                     -width => 15, -height => 2,
		                     -wrap => 'word',
		         ) -> grid( -row => $nR, -column => $nC,
		                  -rowspan => $rowspan, -columnspan => $colspan,
		                  -sticky => 'ns',
		                  -padx => 1, -pady => 1);
		while ( $colspan ) {
		   $CR[$nC] = $rowspan;
		   $nC ++;
		   $colspan --;
		}
# colour
		$colour = $bgcolour;
		$colour =  $1 if /bgcolor\s*=\s*"(.*?)"/i;
		eval { $localTextWindow -> configure(-background => $colour) } if ( $colour );
            }
            next;
         }
         if ( $htmltag eq "tr" ) {
            unless ( $endtag ) {
      		$nC = 0;
		$nR ++;
		for ( my $i = 0; $i <= $#CR; $i++ ) {
		   $CR[$i] -- if $CR[$i] ;	# free a row of `rowspan's
		}
            }
            next;
         }
# close the table
         if ( $htmltag eq "table" ) {
            if ( $endtag ) {
		$localTextWindow = pop @textWindows;
		$localTextWindow -> windowCreate('end', -window => $tableFrame);
		$intable --;
		$nC = 0;
		$nR = -1;
		@CR = ();
		$result = "\n";
            }
            next;
         }
      }
      if ( $htmltag eq "table" ) {
         if ( $endtag ) {
		$intable -- if $intable; # this must have been a neted table
         } else {
		if ( $intable ) {
# cannot handle nested tables (needs nested nC, nR, CR, time for structures...)
		   $localTextWindow -> insert('end',"cannot handle nested tables");
		} else {
		   push @textWindows, $localTextWindow;
		}
		$intable ++;
		$tableFrame = $localTextWindow -> Frame(
		                  ) -> pack(
			                    -fill => 'x', -expand => 1);
		$result = "\n";
         }
         next;
      }
# the title?
      if ( $htmltag eq "title" ) {
         if ( $endtag ) {
		$HtmlMW -> title($wtitle);
		$intitle = 0;
         } else {
		$wtitle = "";
		$intitle = 1;
         }
         next;
      }

# body
      if ( $htmltag eq "body" ) {
         unless ( $endtag ) {
# colour
		$fgcolour =  $1 if /text\s*=\s*"(.*?)"/i;
		eval { $localTextWindow -> configure(-foreground => $fgcolour) } if ( $fgcolour );
		$bgcolour =  $1 if /bgcolor\s*=\s*"(.*?)"/i;
		eval { $localTextWindow -> configure(-background => $bgcolour) } if ( $bgcolour );
         }
      }

# ignore all other tags
      } else {		# this is not a tag

         $intitle && do { $wtitle .= $_; next }; # wea re in the title

# format the text
         s/\s+/ /g unless $inpre;
# asciitise several characters
         s/&gt;/>/g;
         s/&lt;/</g;
         s/&quot;/"/g;
         s/&eacute;/e/g;
         s/&([AOUaou])uml;/$1e/g;
         s/&([aA])ring;/$1a/g;
# sorry, can't handle non-breaking spaces ...
         s/&nbsp;/ /g;

         $result .= $_;

# check existence of FNT and indentTag, and create, if necessary
         $FNT = $DEFFNT unless $FNT;
         $indentTag = "indentList0" unless defined( $indentTag );
         unless ( grep /$indentTag/, $HtmlTextWindow -> tagNames() ) {
            my $m2 = 30 * $indent;
            my $m1 = $m2;
            $m1 = $m2 - 30 unless ( $indentTag =~ /BQ/ || $m2 < 30);
            $HtmlTextWindow -> tagConfigure($indentTag, -lmargin1 => $m1, -lmargin2 => $m2 );
         }

# insert text
         $localTextWindow->insert('end', $result,
          [ $FNT, "col$fgcolour", @LoTags, $indentTag ] );
         $result = "";
      }
   } continue { $position ++ }
}
# ------------------------------------------------------------------------------
sub GotoTag{
## GotoTag: go to the indicated tag, in the current file, update history
## synopsis: &GotoTag($tag);
## author: Gerard Cats, 23 January 2001
   my $tag = shift;
   $HtmlFilename =~ s/#.*//;
   if ( $tag ) {
      eval { $HtmlTextWindow -> yview($tag) } ;
      if ( $@ ) {
         $HtmlTextWindow -> yview('1.0');
         $status = "did not find #$tag in $HtmlFilename";
      } else {
         $HtmlFilename .= "#$tag";
         $status = "'$HtmlFilename'";
      }
   } else {
      $HtmlTextWindow -> yview('1.0');
      $status = "'$HtmlFilename'";
   }
   MaintainHistory( $HtmlFilename );
}
# ------------------------------------------------------------------------------
sub SetFontTag{
## SetFontTag: set the fonts tag
## synopsis: &SetFontTag($fontTag);
## create FNT tag: fonts are [ri][pf][bn][0-4] where the last digit is size
## (0 is one step below the default, 1)
## these then lead to tags of names with h1..8 appended, where h8 is normal text
## for example, the default font tag is:
##        "rpn1h8";	#roman, proportional, non-bold, level h8 = normal
## the algorithm to convert the last four characters into weight and size is:
## for h8: delete h8; for other h: override weight and size by Hfnts
## so inside h1..7 weight and size formatting is suppressed
##
## author: Gerard Cats, 23 January 2001
   my ( $fontTag ) = @_;
   my ( $slant, $fixed, $weight, $size, $h ) =
          ( $fontTag =~ /(.)(.)(.)([0-4])+h([1-8])/ );
# Get the font associated with this tag
   my ($w, $s ) = ( $Hfnts[$h] =~ /(.)(.)/ );
   $s || die "illegal font tag $fontTag";
   ($w, $s ) = ( $weight, $size ) if ($h == 8 );
   my $fontname = "$slant$fixed$w$s";

# create the font if not there yet
   unless ( grep /$fontname/ , @FONTS ) {
      eval { $font = $HtmlTextWindow -> fontCreate( $fontname,
	-slant  => ( $slant eq 'r' ) ? "roman" : "italic",
	-family => ( $fixed eq 'f' ) ? "courier" : "times",
	-weight => ( $w eq 'n' ) ? "normal" : "bold",
	-size   => $FNTS[$s],
         ) };
      push( @FONTS, $fontname) unless $@;
   }

# create the font tag
   eval { $HtmlTextWindow -> tagConfigure($fontTag, -font => $font ) };
   if ( $@ ) { $HtmlTextWindow -> tagConfigure( $fontTag )}; # default if failed
}
# ------------------------------------------------------------------------------
sub ShowHistory {
## ShowHistory: display a listbox with the history so far
## synopsis: ShowHistory($mainW);
## author: Gerard Cats, 16 January 2001
   my $mainW = shift;
   if ( Tk::Exists( $HtmlHistoryWindow ) ) {
      $HtmlHistoryListbox -> delete('0.0', 'end');
      $HtmlHistoryWindow -> deiconify;
      $HtmlHistoryWindow -> raise;
   } else {
      $HtmlHistoryWindow = $mainW -> Toplevel;
      $HtmlHistoryWindow -> title("History");
      $HtmlHistoryWindow -> Button(-text => 'Close', -command => sub { $HtmlHistoryWindow -> destroy } )
                                       -> pack(-side => 'bottom');
      $HtmlHistoryListbox = $HtmlHistoryWindow -> Scrolled( "Listbox", -scrollbars => "osoe",
                                           -width => 60
                             ) -> pack(-side => 'left');
      $HtmlHistoryListbox->bind( '<Button-1>', sub { ShowFile($history[$HtmlHistoryListbox->curselection], $mainW)});
      $HtmlHistoryWindow -> bind('<Any-Enter>',
                sub { $status = "History window: click on file to load"});
      $HtmlHistoryWindow -> bind('<Any-Leave>',
                sub { $status = ""});
      $HtmlHistoryWindow -> OnDestroy(sub { $status = ""});
   }
   $HtmlHistoryWindow -> configure (-height => $#history + 2 );
   $HtmlHistoryListbox -> insert('end', @history);
}
# ------------------------------------------------------------------------------
sub MakeWindow {
## MakeWindow: make the main show window given the user's toplevel one
## synopsis: MakeWindow($user_main, $textwindow)
## author: Gerard Cats, 16 January 2001

   my $main = shift;

   if ( Tk::Exists($HtmlMW) ) {
       $HtmlMW -> deiconify;
       $HtmlMW -> raise;
       return 1;
   }

# font sizes
$FNTsize = $FNTsize || 11;
@FNTS  = ( $FNTsize - 2, $FNTsize, $FNTsize + 4, $FNTsize + 8, $FNTsize + 14 );
@FONTS=();	# list of fonts so far

# create the list of weights and sizes to be used for h1..h7; h8 is default
@Hfnts = ( "", "b4", "n4", "b3", "n3", "b2", "n2", "b1", "n1" );

   $status = "opening html window";
   $HtmlFilename = "";
   $HtmlMW = $main -> Toplevel;
   $HtmlMW -> title("Show html");
   $f = $HtmlMW -> Frame               -> pack(-side => 'top', -fill => 'x');
   $f -> Label(-text => "Filename:")  -> pack (-side => 'left', -anchor => 'w');
   $fw = $f -> Entry(-textvariable => \$HtmlFilename)
                                      -> pack(-side => 'left', -anchor => 'w',
                                              -fill => 'x',    -expand => 1)
                                      -> bind('<Any-Enter>',
sub { $status = "Filename: Enter new file name and press 'Load'"});
   $f -> Button(-text => 'Quit', -command => sub { $HtmlMW -> destroy; })
             -> pack(-side => 'right') -> bind('<Any-Enter>',
sub { $status = "Quit: close this window (don't!)"});
   $edit = $f -> Menubutton(-text => 'Edit', -underline => 0 ,
                            -relief => 'raised', -tearoff => 0,
            ) -> pack(-side => 'right');
$edit -> bind('<Any-Enter>', sub { $status = "Edit: Search, preferences, etc"});

$edit -> command(-label => "Search",
                 -command=> [ \& SearchWindow ],
                 -underline=>1);

   $f -> Button(-text => 'History',   -command => [ \&ShowHistory, $main ] )
             -> pack(-side => 'right') -> bind('<Any-Enter>',
sub { $status = "History: show history, to return to an earlier document"});
   $f -> Button(-text => 'mozilla', -command => sub { my $fn = \$HtmlFilename;
                                                   Rnetscape( "file:$$fn", $main ) } )
             -> pack(-side => 'right') -> bind('<Any-Enter>',
sub { $status = "mozilla: Start mozilla for file:<as shown here>"});
   $f -> Button(-text => 'Load', -command => sub { my $fn = \$HtmlFilename;
                                                   ShowFile( $$fn, $main, 1 ) } )
             -> pack(-side => 'right') -> bind('<Any-Enter>',
sub { $status = "Load: load file with the title shown here"});
   $sw = $HtmlMW -> Label(-textvariable => \$status, -relief => 'ridge',
                                                    -justify => 'left' )
                                      -> pack(-side=> 'bottom', -fill => 'x');
   $HtmlTextWindow = $HtmlMW -> Scrolled("ROText",
                            -scrollbars => 'osoe',
                            -width => 80, -height => 40,
                            -wrap => 'word',
            )   -> pack(-side => 'bottom', -fill => 'both', -expand => 1);
   my @fonts = $HtmlTextWindow -> fontNames;
   $HtmlTextWindow -> fontDelete( @fonts ) if @fonts;
   $HtmlTextWindow -> tagDelete( $HtmlTextWindow -> tagNames );
}
# ------------------------------------------------------------------------------
sub SearchWindow {
## SearchWindow: search the text window
## synopsis: &SearchWindow
## author: Gerard Cats, 5 January 2001
   if ( Tk::Exists($HtmlSearchWindow) ) {
         $HtmlSearchWindow -> deiconify;
         $HtmlSearchWindow -> raise;
   }  else {
      $HtmlSearchWindow = $HtmlTextWindow -> Toplevel;
      $HtmlSearchWindow -> title("Search");
      eval {$HtmlTextWindow -> tagConfigure("Black",
                                            -foreground => "yellow",
                                            -background => "black"); };

      my ( $startindex, $direction, $exact, $icase, $count, $string ) =
         ( '0.0',                1,      1,      1, 0, "" );
# the search command
      my $search = sub {
         my $string = \$string;
         my $startindex = \$startindex;
         my $direction = \$direction;
         my $exact = \$exact;
         my $icase = \$icase;
         my $count = \$count;
         my $dir = $$direction ? "-forwards" : "-backwards";
         my $exa = $$exact     ? "-exact"    : "-regexp";
         ( $status = "no string entered", return ) unless $$string;
         $$startindex = "1.0" unless $$startindex;
         if ( $$icase ) {
            eval { $$startindex = $HtmlTextWindow ->
               search( -count => $count, $dir, "-nocase", $exa, "--", $$string, $$startindex ) } ;
         } else {
            eval { $$startindex = $HtmlTextWindow ->
               search( -count => $count, $dir, $exa, "--", $$string, $$startindex ) } ;
         }
         if ( $@ ) {
           $status = $@;
         } else {
            if ( $$startindex ) {
               $HtmlTextWindow -> tagRemove("Black", "0.0","end");
               $HtmlTextWindow -> see( "$$startindex" );
               $HtmlTextWindow -> tagAdd("Black", $$startindex, "$$startindex + $$count chars");
               $status = $HtmlTextWindow -> get($$startindex, "$$startindex + $$count chars");
               $$startindex .=  " + $$direction chars";
            } else {
               $status = "$$string not found";
            }
         }
      };

# the text to be entered:
      my $f = $HtmlSearchWindow -> Frame ->  pack(-side => 'top', -fill => 'x', -expand => 1 );
      $HtmlSearchWindow -> Label(-text => "Search for:")  -> pack (-side => 'left', -anchor => 'w');
      my $entry = $HtmlSearchWindow -> Entry(-textvariable => \$string)
                                         -> pack(-side => 'bottom', -anchor => 'w',
                                                 -fill => 'x',    -expand => 1);

# the buttons
      my $ok = $f -> Button(-text => 'OK',   -command => $search
               ) -> pack(-side => 'left');
      $ok -> bind('<Any-Enter>', sub { $status = "OK: press to start search"});

      $f -> Checkbutton( -variable => \$icase,
                         -relief => 'raised',
                         -text => "Case insensitive"
               ) -> pack(-side => 'left'
               ) -> bind('<Any-Enter>', sub { $status = "Case insensitive: toggle case sensitivity" } );

      $f -> Checkbutton( -variable => \$direction,
                         -relief => 'raised',
                         -text => "Search forward"
               ) -> pack(-side => 'left'
               ) -> bind('<Any-Enter>', sub { $status = "Search forwards: toggle search direction" } );

      $f -> Checkbutton( -variable => \$exact,
                         -relief => 'raised',
                         -text => "Exact"
               ) -> pack(-side => 'left'
               ) -> bind('<Any-Enter>', sub { $status = "Exact: toggle between 'exact' and 'regexp'" } );

      $f -> Button(-text => 'Close',   -command => sub { $HtmlSearchWindow -> destroy }
               ) -> pack(-side => 'left'
               ) -> bind('<Any-Enter>', sub { $status = "Close: Close this window" } );

      $entry -> bind('<Any-Enter>', sub { $status = "Search: Enter string to search for and press OK"});
      $entry -> bind('<Return>', sub { $ok -> invoke } );
   }
}
# ------------------------------------------------------------------------------
sub Rnetscape {
## Rnetscape: activate netscape on the current display for URL $URL
## synopsis: Rnetscape($URL, $mainWindow)
## mainWindow is only used to open a small window to tail the diagnostics file,
## with title Html-netscape-diagnostics.4726883
## author: Gerard Cats, 5 January 2001
   my ( $url, $mainW ) = @_;
   my $diag = "Html-mozilla-diagnostics.4726883"; # the diagnostics file title
   local (*FH);
   my ($nsDw);

# open window, or raise if already existing
   if ( defined($nsDwref) and $nsDwref ) {
      ( *FH, $nsDw ) = @$nsDwref;
      if ( Tk::Exists($nsDw) ) {
         $nsDw -> deiconify;
         $nsDw -> raise;
      }  else {
         close FH;
         $nsDwref = undef;
      }
   }
   unless ( defined($nsDwref) and $nsDwref ) {
      my $tl = $mainW -> Toplevel;
      $tl -> title($diag);
      $tl -> geometry('400x180');
      my $f = $tl -> Frame -> pack(-side=>'bottom', -fill =>'x');

      $f  -> Button(-text=>"Update", -command=> [ \&Rnetscape, "", $mainW ] )
          -> pack(-side=>'right', -padx=>5, -pady=>5);
      $f  -> Button(-text=>"Close", -command=>sub { $tl->destroy() })
          -> pack(-side=>'left', -expand => 1, -fill =>'x', -padx=>5, -pady=>5);

      $nsDw = $tl -> Scrolled("ROText", -scrollbars=>'oe',
                                        -background=>'white',
                             )
                  -> pack(-expand => 1);
      $nsDwref = [ *FH, $nsDw ];
      $tl -> OnDestroy( sub { close FH; unlink $diag; $nsDwref = undef ;});

      $nsDw -> tagConfigure("oops", -background => 'red');
      system "touch", $diag;
      open(FH, "<$diag");
   }
   if ( $url ) { # if not, simply update the screen....)
 # mozilla requires full path and many ///
      unless ( $url =~ m~^https?:~i ) {
         $url =~ s~^file:~~i;
         unless ( $url =~ m~^/~ ) { my $pwd = `pwd`; chomp( $pwd ); $url = "$pwd/$url" }
         $url = "file://" . $url;
      }
      $nsDw -> delete('0.0', 'end');
      $nsDw -> insert('end', "Please press 'Update' or inspect the file\n");
      $nsDw -> insert('end', "'$diag'\n");
      $nsDw -> insert('end', "in case nothing seems to be happening.\n");
      $nsDw -> insert('end', "Submitting 'mozilla' for URL\n'$url'\n");

# submit mozilla
      system("mozilla $url >>$diag 2>&1 &");
   }

# I do not know how to invoke the following line, except by
# hoping the user will try a second time if the first try did not
# result in what was hoped for. then at least the window may
# show mozilla's complaints (if any)
# (perhaps `Update' will do?)
   while ( <FH> ) {
      my $tag = "oops";
      $tag = "" if /please wait/;
      $nsDw -> insert('end', $_, $tag)
   }
   $nsDw -> yview('end');
}
#-----------------------------------------------------------------------

=head1 NAME

Fork - Safely fork a process

=head1 SYNOPSIS

$pid_of_child = Fork(@command)

=head1 DESCRIPTION

Taken from the `camel', description of `fork'

=head1 NOTE

Must be followed by a wait to reap zombied children

=head1 AUTHOR

Gerard Cats, 4 January 2001

=cut

sub Fork{
   my $cla = @_;
   print STDERR  "Submitted by Fork: @_\n" if ( defined($DEBUG) and $DEBUG > 2 );
#   use Errno qw(EAGAIN);
FORK: {
      if ( $pid = fork ) {
         return $pid;
      } elsif ( defined $pid) {
# if output redirect or background: allow shell interpretation
         if ( grep /&|>/, @_ ) {
            { exec "@_" };
         } else {
            { exec @_ };
         }
         print "can't fork @_: $!\n"; return 0;
#  } elsif ( $! == EAGAIN) {
#     sleep 5;
#     redo FORK;
      } else {
         print "can't fork @_: $!\n";
         return 0;
      }
   }
}


# ------------------------------------------------------------------------------
1;  # so that 'use html' succeeds
# ----------------------------------------------------rcs stuff
# $Revision: 4139 $, checked in by $Author: cats $ at $Date: 2005-05-09 11:29:45 +0200 (Mon, 09 May 2005) $
# $Log$
# Revision 1.4  2005/05/09 09:29:45  cats
# The 6.3.8 changes
#
# Revision 1.3  2005/03/07 08:04:07  GerardCats
# (HIRLAM version 6.3.7)
# Correct format errors
#
# Revision 1.2  2004/02/02 07:44:42  GerardCats
# (HIRLAM version 6.2.2)
# Invoke netscape remotely if http or https
#
# Revision 1.1  2001/05/28 07:55:06  GerardCats
# Naive html browser
#
