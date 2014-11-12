package vimpack::lang::fortran;

use strict;
use base qw (vimpack::lang);

use Data::Dumper;

sub do_find
{
  my ($class, %args) = @_;

  my $word = $args{word};
  my $line = $args{line};
  my $i1   = $args{i1};
  my $i2   = $args{i2};
  my $edtr = $args{editor};
  my $defn = $args{defn};

  $word = lc ($word);

  my $linea = substr ($line, 0, $i1);
  my $lineb = substr ($line, $i2+1);


#edtr->{fhlog}->print (&Dumper ([$linea, $lineb, $word]));

  if ($defn)
    {

      if ($linea =~ m/\bcall\s*$/io)
        {

# search for subroutine definition

          return $edtr->find (word => $word, defn => 1, regex => qr/(?:subroutine|interface)\s*$word/i, hist => 1, lang => 'fortran');

        }
      elsif ($linea =~ m/\buse\s*$/io)
        {

# search for module definition

          return $edtr->find (word => $word, defn => 1, regex => qr/module\s*$word/i, hist => 1, lang => 'fortran');

        }
      elsif (($linea =~ m/#include\s*"$/o) && ($lineb =~ m/^(?:\.intfb)?\.h"\s*$/o))
        {

# search for routine definition

          return $edtr->find (word => $word, defn => 1, regex => qr/(?:subroutine|interface)\s*$word/i, hist => 1, lang => 'fortran');

        }
      elsif (($linea =~ m/^\s*type\s*\(\s*$/io) && ($lineb =~ m/^\s*\)/io))
        {
      
# search for type definition

          return $edtr->find (word => $word, defn => 1, regex => qr/(?:type)\s*$word/i, hist => 1, lang => 'fortran');

        }

    }
  else
    {
      return 'vimpack::lang'->do_find (%args);
    }

}

my $fxtran = '/cnrm/gp/mrpm/mrpm609/scratch/mt/fxtran/fxtran';

sub xml_parse
{
  my ($class, %args) = @_;

  my $edtr = $args{editor};

  use FileHandle;
  use File::Path;
  use File::Basename;
  use File::stat;

  eval "use XML::LibXML";

  if ($@)
    {
      &VIM::Msg ("Failed to load XML::LibXML: `$@'");
      return;
    }

  my $path = $args{file}->path (); # after src/local or .vimpack/src=
  my $file = $args{file}{file};    # with src/local or .vimpack/src=

  my $xml = "$edtr->{TOP}/xml=/$path.xml";

  &mkpath (&dirname ($xml));

  if (my $buf = $args{buffer})
    {
      my $text = join ("\n", $buf->Get (1 .. $buf->Count ()));
      $file = "$edtr->{TOP}/xml=/$path";

CHECK1:
# check whether buffer was modified against file
      goto CHECK2
        if (&vimpack::tools::slurp ($file) eq $text);

      'FileHandle'->new (">$file")->print ($text);
    }

CHECK2:
# check whether file was modified against xml
  if ((my $stf = stat ($file)) && (my $stx = stat ($xml)))
    {
      goto DONE
        if ($stf->mtime <= $stx->mtime);
    }

  if (system ($fxtran, qw (-show-lines -no-cpp -construct-tag), -o => $xml, $file))
    {
      &VIM::Msg (sprintf ("Failed to parse `%s'", &basename ($file)));
      return;
    }

DONE:
  return 'XML::LibXML'->load_xml (location => $xml);
}

sub _do_transform_fold_unfold
{
  my ($class, %args) = @_;

  my $edtr   = $args{editor};
  my $action = $args{action};

  my $buf = $edtr->getcurbuf ();
  my $win = $edtr->getcurwin ();

  my $dom = $class->xml_parse (editor => $edtr, buffer => $buf, file => $args{file});

  return unless ($dom);

  my ($row, $col) = $win->Cursor ();

  (my $xpc = 'XML::LibXML::XPathContext'->new ()) 
     ->registerNs ('f', 'http://fxtran.net/#syntax');

  my $Target = $class->xml_find_node_by_row_col (dom => $dom, row => $row, 
                                                 col => $col, xpc => $xpc);

   
  my ($stmt) = $xpc->findnodes ('(./ancestor::f:' . &xpath_by_type ('stmt') . ')[last()]', $Target);

  return unless ($stmt);

  my @stmt = $class->xml_if_construct_skeleton (xpc => $xpc, stmt => $stmt);

  return unless (@stmt);

  my @row = map { $class->xml_get_row (node => $_, xpc => $xpc) } @stmt;

  if ($action eq 'fold')
    {
      for my $i (0 .. $#row-1)
        {
          my ($r1, $r2) = ($row[$i]+1, $row[$i+1]-1);
          &VIM::DoCommand ("${r1},${r2}fold")
            if ($r2 > $r1);
        }
    }
  elsif ($action eq 'unfold')
    {
      my ($r1, $r2) = ($row[0], $row[-1]);
      &VIM::DoCommand ("${r1},${r2}foldopen");
    }

}

sub do_transform_fold
{
  my ($class, %args) = @_;
  $class->_do_transform_fold_unfold (action => 'fold', %args);
}

sub do_transform_unfold
{
  my ($class, %args) = @_;
  $class->_do_transform_fold_unfold (action => 'unfold', %args);
}

sub xml_get_row
{
  my ($class, %args) = @_;
  my ($node, $xpc) = @args{qw (node xpc)};
  my @L = $xpc->findnodes ('./preceding::f:L', $node);
  return scalar (@L);
}

sub xml_find_node_by_row_col
{
  my ($class, %args) = @_;

  my $dom = $args{dom};
  my $xpc = $args{xpc};

# row starts from 1, col from 0
  my $row = $args{row};
  my $col = $args{col};

  my ($L) = $xpc->findnodes ('(.//f:L)[' . $row . ']', $dom);

  my $N = $L;
  my ($col1, $col2) = (0);

  MAIN: while (1)
    {
      for (my $s = $N; $s; $s = $s->nextSibling)
        {
          my $text = $s->textContent ();
          my $secr = $text =~ m/\n/goms;

          $col2 = $col1 + length ($text);

          if (($col1 <= $col) && ($col < $col2))
            {
              if ($s->firstChild)
                {
                  $N = $s->firstChild;
                  next MAIN;
                }
              else
                {
                  return $secr ? undef : $s;
                }
            }
          else
            {
              if ($secr)
                {
                  return undef;
                }
              else
                {
                  $col1 = $col2;
                }
            }
        }
      $N = $N->parentNode;
    }

}

sub xml_if_construct_skeleton
{
  my ($class, %args) = @_;

  my $stmt = $args{stmt};
  my $xpc = $args{xpc};

  return undef
    unless ($stmt->nodeName =~ m/^(?:if-then|else-if|else|end-if)-stmt$/o);

  my ($if_construct) = $xpc->findnodes ('(./ancestor::f:if-construct)[last()]', $stmt);

  my @if_block = $xpc->findnodes ('./f:if-block', $if_construct);
  
  my @if_stmt;
  for my $if_block (@if_block)
    {
      push @if_stmt, 
        $xpc->findnodes ('(.//f:' . &xpath_by_type ('stmt') . ')[1]', $if_block);
    }
  push @if_stmt, 
    $xpc->findnodes ('(.//f:' . &xpath_by_type ('stmt') . ')[last()]', $if_block[-1]);
  
  return @if_stmt;
}

sub xpath_by_type
{
  my $type = shift;
  my $size = length ($type);
  return '*[substring(name(),string-length(name())-'.$size.')="-'.$type.'"]';
}

=pod

my $log = 0;

my $dom = 'XML::LibXML'->load_xml (location => $ARGV[0]);
my $LIN = $ARGV[1]+1;
my $COL = $ARGV[2];

(my $xpc = 'XML::LibXML::XPathContext'->new ()) 
   ->registerNs ('f', 'http://fxtran.net/#syntax');


my ($L) = $xpc->findnodes ('(.//f:L)[' . $LIN . ']', $dom);

my $N = $L;
my ($col1, $col2) = (0);

MAIN: while (1)
  {

$log && print " N =>", $N->textContent (), "<\n";

    for (my $s = $N; $s; $s = $s->nextSibling)
      {

$log && print " s =>", $s->textContent (), "<\n";

        my $text = $s->textContent ();
        my $secr = $text =~ m/\n/goms;
    

        $col2 = $col1 + length ($text);

$log && print " col1 = ", $col1, " COL = ", $COL, " col2 = ", $col2, "\n";

        if (($col1 <= $COL) && ($COL < $col2))
          {


            if ($s->firstChild)
              {

$log && print " s->firstChild =>", $s->firstChild->textContent (), "<\n";

                $N = $s->firstChild;
                next MAIN;
              }
            else
              {
                $N = $secr ? undef : $s;
                last MAIN;
              }
          }
        else
          {
            if ($secr)
              {
                $N = undef;
                last MAIN;
              }
            else
              {
                $col1 = $col2;
              }
          }
      }
    $N = $N->parentNode;
  }

sub L
{
  my $x = shift;
  my @L = $xpc->findnodes ('./preceding::f:L', $x);
  return scalar (@L) - 1;
}

if ($N)
  {
    print $N->toString (), "\n";
    print ' ' x ($COL-$col1), '^', "\n";
    my ($stmt) = $xpc->findnodes ('(./ancestor::f:' . &xpath_by_type ('stmt') . ')[last()]', $N);

    if ($stmt)
      {
        print $stmt->textContent (), "\n\n";

        if ($stmt->nodeName eq 'if-then-stmt')
          {
            my ($if_construct) = $xpc->findnodes ('(./ancestor::f:if-construct)[last()]', $stmt);
            my @if_block = $xpc->findnodes ('./f:if-block', $if_construct);

            my @if_stmt;
            for my $if_block (@if_block)
              {
                push @if_stmt, 
                  $xpc->findnodes ('(.//f:' . &xpath_by_type ('stmt') . ')[1]', $if_block);
              }
            push @if_stmt, 
              $xpc->findnodes ('(.//f:' . &xpath_by_type ('stmt') . ')[last()]', $if_block[-1]);

            for (@if_stmt)
              {
                printf ("%6d | %s\n", &L ($_) + 1, $_->textContent ());
              }

          }
      }

  }

=cut

1;
