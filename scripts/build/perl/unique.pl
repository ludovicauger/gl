undef %saw;
@out = grep(!$saw{$_}++, @ARGV);

$exclude_files = $ENV{CCEXCLUDE_FILES} || "";
if( length($exclude_files) > 0 ) { 
    @excludes = split(/\s+/,$exclude_files); 
    foreach my $elem (@excludes)
    {
	@out=grep {!/^${elem}\b/} @out;
    }
}

print join(" ",@out);

