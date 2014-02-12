package vimpack::search;

use strict;

use File::Basename;
use List::Util qw (min max);
use File::Path;

use base qw (vimpack::file);

sub new
{
  my $class = shift;

  my $self = bless { @_ }, $class;

  if ($self->{file})
    {
      ($self->{word}, $self->{rank}) = ($self->{file} =~ m/word=(\w+).*rank=(\d+)/o);
      $self->{lang} = 'vimpack::lang'->lang ($self->{file});
    }
  else
    {
      $self = $class->create (@_);
    }

  return $self;
}

sub create
{
  my ($class, %args) = @_;

  my $word  = $args{word};
  my $regex = $args{regex};
  my $rank  = $args{rank};
  my $files = $args{files};
  my $edtr  = $args{editor};
  my $lang  = $args{lang};
  my $defn  = $args{defn};  # search for definition

  return unless (@$files);

  my $ext = 'vimpack::lang'->lang2ext ($lang);
  
  my @gmkview = $edtr->gmkview ();

  my @fl1;

  &mkpath ("$edtr->{TOP}/search=");

  my $filename = "$edtr->{TOP}/search=/word=$word.rank=$rank$ext";
  my $fh = 'FileHandle'->new (">$filename");
  
  for my $f (@$files)
    {
      my $fhF;
      for my $view (@gmkview)
        {
          last if ($fhF = 'FileHandle'->new ("<src/$view/$f"));
        }
      my @text = <$fhF>;
      $fhF->close ();
  
# number of lines before/after match
      my $width = 2;
 
# have we printed something for this file ?
      my $pr = 0;

      my $k = -1;
      for (my $i = 0; $i <= $#text; $i++)
        {
# tests
          my $t1 = $text[$i] =~ m/\b$word\b/i;
          my $t2 = (! $regex) || ($text[$i] =~ $regex);

          if ($t1 && $t2)
            {

# line window
              my $j1 = &max ($k+1, $i-$width);
              my $j2 = &min ($#text, $i+$width);

              if ($pr++)
                {
                  $fh->print ($j1 > $k+1 ? "...\n" : '');
                }
              else
                {
                  $fh->print ("$f\n\n");
                  push @fl1, [ $f, $i+1 ];
                }

# before
              for (my $j = $j1; $j <= $i; $j++)
                {
                  $fh->printf ("%6d | %s", $j+1, $text[$j]);
                }

# after; see if we match some more lines and push the window ahead
              for (my $j = $i+1; $j <= $j2; $j++)
                {
                  $fh->printf ("%6d | %s", $j+1, $text[$j]);
                  if ($text[$j] =~ m/\b$word\b/i)
                    {
                      $j2 = &min ($#text, $j+$width);
                    }
                }
              $k = $i = $j2;
            }
        }

      $pr && $fh->print ("\n");
  
    }

  $fh->close ();
  
  if (@fl1 > 0)
    {

# open result file

      &VIM::DoCommand ("silent view $filename");

# make a search to highlight word
      &VIM::DoCommand ("/\\c\\<$word\\>");

      &VIM::Msg (sprintf ("`%s' was found in %d files", $word, scalar (@$files)));


    }
  elsif ($defn)
    {
      &VIM::Msg ("`$word' definition was not found");
      return undef;
    }

  if ((@fl1 == 1) && $defn)
    {

# a single file was matched; change to this file

      my ($f, $l) = @{ $fl1[0] };

      $edtr->edit (files => [ &basename ($f) . ":$l" ], hist => 0);

    }

  return $class->new (file => $filename);
}


sub do_find
{

  my ($self, %args) = @_;

  my $edtr = $args{editor};
  my $hist = $args{hist};

  my $curbuf = $edtr->getcurbuf ();
  my $curwin = $edtr->getcurwin ();

  my ($row, $col) = $curwin->Cursor ();
  
  my ($line) = $curbuf->Get ($row);

  if ($line =~ m/^\S+\.F(?:90)?(?::\d+)?$/io)
    {

# search file

      my $filename_line = &basename ($line);
      return $edtr->edit (files => [ $filename_line ], hist => $hist);
    }

  if ($line =~ m/^(\s*)(\d+)(\s*)\|/io)
    {

# we are in a search file; see if cursor is over a line number

      my ($s1, $ln, $s2) = ($1, $2, $3);
      if ($col < length ($s1) + length ($ln) + length ($s2)) 
        {
# seek back to find filename
          while ($row > 0)
            {
              $line = $curbuf->Get ($row);
              if ($line =~ m/^(\S+\.F(?:90)?)(?::\d+)?$/io)
                {
                  my $filename = &basename ($1);
                  my $filename_line = "$filename:$ln";
                  return $edtr->edit (files => [ $filename_line ], hist => $hist);
                }
              $row--;
            }
        }
    }
  elsif ($line =~ m/^<<<<\s*>>>>$/o)
    {
      my ($word, $rank) = ($self->{word}, $self->{rank});
      $rank += $edtr->{maxfind};
      return $edtr->find (word => $word, rank => $rank, hist => $hist);
    }

  $self->vimpack::source::do_find (%args);
}
  

1;
