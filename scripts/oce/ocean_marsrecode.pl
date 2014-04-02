#!/usr/bin/env perl
#!/usr/bin/perl

($#ARGV==1) or die "Usage\nocean_marsrecode.pl inputfile outputfile";

open FILE,"<$ARGV[0]";
@lines=<FILE>;
close FILE;

$filenum=1;
foreach (@lines) {
  if (/verb,/) {
    s/verb,/retreive,target=\"oceandata.$filenum\",/;
    $filenum++;
  }
  s/fdb_retrieve\@database/database/;
  s/database = fdb ocean,//;
  s/localhost //;
}

open FILE,">$ARGV[1]";
print FILE @lines;
close FILE;
