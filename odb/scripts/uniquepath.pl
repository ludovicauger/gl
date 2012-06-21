undef %saw;
undef $/;
$in=<>;
$in=~s/\n//g;
@in=split/:/,$in;
@out=grep {-d $_ && !$saw{$_}++} @in;
print join(":",@out);
