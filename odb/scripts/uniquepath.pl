undef %saw;
undef $/;
$in=<>;
@in=split/:/,$in;
@out = grep(!$saw{$_}++, @in);
print join(":",@out);
