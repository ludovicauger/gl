#!/usr/local/bin/perl5 -w
#
# A program to convert the bulk of the IFS to use ODB data structures
#
# *** This is dedicated for SCREENING port ***
#     (stems from robfilt*pl)
#
#
# Author: Sami Saarinen, ECMWF, February'99
#                               March'99    : F90/free format pain
#                               October'99  : CY21R5 (ClearCase driven)
#

$cmdname=$0;

$mode = "ROBSAR";
$nalias = 0;

while ($_ = $ARGV[0], /^-/) { 
    shift; 
    last if /^--$/;
    if (/^-m(.*)$/) { $mode = $1; }
}

if ( @ARGV <= 0 ) {
    die "Usage: $cmdname [-mROBSAR] file(s)";
}

$robsar = "$mode";

#$blank = " " x 6;
#$cont = "&\n" . " " x 12 . "& ";

$dir = "/cc/rd/ifs/module";
@files = qw(parcma yomcma yomcmddr yomcmhdr yomcmbdy);

@keyorder = ();
$keycnt = 0;

%names = ();

foreach $file ( @files ) {
    $infile = $dir . "/" . $file . ".F90";

    open(IN, "<$infile") || die "Can't open data file '$infile'" ;
    @in = <IN>;
    close(IN);

    if ($file eq "yomcmbdy") {
	$key = "NCMXXX";
	$cma{$key} = "body";
	$dim{$key} = "";
	$label{$key} = "ROBODY";
	$ref{$key} = 0;
	$keyorder[$keycnt++] = $key;
	$names{$label{$key}} = 1;

	$key = "NCMNRESECR";
	$cma{$key} = "body";
	$dim{$key} = "";
	$label{$key} = "ROBODY";
	$ref{$key} = 0;
	$keyorder[$keycnt++] = $key;
	$names{$label{$key}} = 1;

#	$key = "NCMIFC1zzz";
#	$cma{$key} = "update";
#	$dim{$key} = "";
#	$label{$key} = "ROBODY";
#	$ref{$key} = 0;
#	$keyorder[$keycnt++] = $key;
#	$names{$label{$key}} = 1;
    }
    elsif ($file eq "yomcmhdr") {
	$key = "NCMANMOM";
	$cma{$key} = "hdr";
	$dim{$key} = "";
	$label{$key} = "ROBHDR";
	$ref{$key} = 0;
	$keyorder[$keycnt++] = $key;
	$names{$label{$key}} = 1;

	$key = "NCMBAROM";
	$cma{$key} = "hdr";
	$dim{$key} = "";
	$label{$key} = "ROBHDR";
	$ref{$key} = 0;
	$keyorder[$keycnt++] = $key;
	$names{$label{$key}} = 1;
     }
    elsif ( $file eq "parcma" ) {
#-- Scan for tables ALIASies

      for (@in) {
	if (/^\s*!\s*ODB\s+ALIAS\s+(\w+)\s+IS\s+(\w+)/i) {
	    $slave = lc($1);
	    $master = lc($2);
	    $alias{$slave} = $master;
	    $nalias++;
	}
      }

      foreach $slave (keys %alias) {
	  $master = $alias{$slave};
	  print STDERR "// Table ALIAS $slave IS $master\n";
      }
    }

    if ($nalias > 0) {
	for (@in) {
	  $line = $_;
	  foreach $slave (keys %alias) {
	    if ($line =~ /\@$slave/) {
		$master = $alias{$slave};
		$line =~ s/\@$slave/\@$master/;
		$_ = $line;
		last;
	    }
	  }
	}
    }

    for (@in) {
	if (/^\s*!\s*ODB\s+/) {
#	    if (/^\s*!\s*ODB\s+LINK\s+(\w+)\s+TO\s+(\w+)/i) {
#		$key = "MDBLNK2" . lc($2) . "F" . lc($1);
#		$mapsto{$key} = "LINKOFFSET/LINKLEN(" . lc($2). ")\@$1";
#		$cma{$key}   = "LINK";
#		$dim{$key}   = "(2)";
#		$label{$key} = "<link>";
#		$ref{$key}   = 0;
#		$keyorder[$keycnt++] = $key;
#	    }
#           elsif (...)
	    if (/^\s*!\s*ODB\s+(\w+):(\w+)\@(\w+)\s+AS\s+(\w+)/i) {
		$key = "MDB_" . lc($2) . "_AT_" . lc($3);
		$mapsto{$key} = "$1:$2\@$3";
		$cma{$key}   = "GENERATED";
		$dim{$key}   = "";
		$label{$key} = $4;
		$ref{$key}   = 0;
		$keyorder[$keycnt++] = $key;
	    }
	    next;
	}
	/^[*Cc]|^[\#!]|^\s*$/ && next;      
        if (/^\s*PARAMETER\s+[(](\w+)=([0-9]*)[)]/) {
  	    $key = "\$" . lc($1);
	    $ref{$key} = $2;
        }
	elsif (/^\s*INTEGER_M\s+::\s+\b(N\w+)OC\s+/) {
	    $key = $1;
	    if (!$cma{$key}) {
#               print STDERR "bitmap-found key=$key\n";
		$cma{$key}   = "BITMAP";
		$dim{$key}   = "";
		$label{$key} = "BITMAP";
		$ref{$key}   = 0;
		$keyorder[$keycnt++] = $key;
		$dim{$key}   =~ s/\s*//g;
	    }
	}
	elsif (/^\s*INTEGER_M\s+::\s+\b(N\w+)OC([(][^)]*[)])/) {
	    $key = $1;
	    if (!$cma{$key}) {
#               print STDERR "bitmap[]-found key=$key\n";
		$cma{$key}   = "BITMAP";
		$dim{$key}   = $2;
		$label{$key} = "BITMAP";
		$ref{$key}   = 0;
		$keyorder[$keycnt++] = $key;
		$dim{$key}   =~ s/\s*//g;
	    }
	}
	elsif (/^\s*INTEGER_M\s+::\s+(NCM\w+)\s*[\&]?\s*!\s*(\w+)\s+(\w+):([^@]*)\@(\w+)/) {
	    $key = $1;
	    if ($key eq "NCM1DBP") { $key .= "_"; }
#	    print STDERR "NCM-found key=$key\n";
	    $mapsto{$key} = "$3:$4\@$5";
	    $cma{$key}   = $5;
	    $dim{$key}   = "";
	    $label{$key} = $2;
	    $ref{$key}   = 0;
	    $keyorder[$keycnt++] = $key;
	    $dim{$key}   =~ s/\s*//g;
	    $names{$label{$key}} = 1;
	}
	elsif (/^\s*INTEGER_M\s+::\s+(NCM\w+)([(][^)]*[)])\s*!\s*(\w+)\s+(\w+):([^@]*)\@(\w+)/) {
	    $key = $1;
#	    print STDERR "NCM[]-found key=$key\n";
	    $mapsto{$key} = "$4:$5\@$6";
	    $cma{$key}   = $6;
	    $dim{$key}   = $2;
	    $label{$key} = $3;
	    $ref{$key}   = 0;
	    $keyorder[$keycnt++] = $key;
	    $dim{$key}   =~ s/\s*//g;
	    $names{$label{$key}} = 1;
	}
    }
}

#
#-- Convert %label-keys with OMIT_ or BITMAP to LENGTH
#

foreach $key (keys %label) {
    if ($label{$key} eq "BITMAP" ||
        $label{$key} =~ /^OMIT_/) {
       $label{$key} = "LENGTH";
    }
}

#
#-- An explicit file exclusion list : when set 1, these routines not processed
#

%excluded = (
#	     "chdeve"   => 1,
#	     "chdeve2"  => 1,
#	     "chdsta"   => 1,
#	     "chreve"   => 1,
#	     "chrsta"   => 1,

#	     "fgchk"    => 1,
#	     "fgwnd"    => 1,
#	     "flgdge"   => 1,
#	     "flgdmx"   => 1,
#	     "flgdse"   => 1,

#	     "gedeve"   => 1,
#	     "gedeve2"  => 1,
#	     "gedsta"   => 1,
#	     "genada"   => 1,
#	     "gereve"   => 1,
#	     "gereve2"  => 1,
#	     "gersta"   => 1,

#	     "modrl"    => 1,
#	     "stord"    => 1,

	     "readoba"  => 1,
	     "writeoba"  => 1,
	     "rd_obs_boxes" => 1,
	     "obadat" => 1,
	     "suoba" => 1,
	     "chaobsio" => 1,

	     "caexco" => 1,
	     "capito" => 1,

#	     "compres" => 1,
#	     "distr" => 1,
#	     "dupli" => 1,
#	     "redor" => 1,
#	     "redrp" => 1,
#	     "redsm" => 1,
#	     "redun" => 1,
#	     "resccma" => 1,

	     "sualobs" => 1,
	     "deallo" => 1,

	     "surfaceo" => 1, # "KSET",
	     "surfactl" => 1, # "KSET",
	     "surfacad" => 1, # "KSET",

	     "upperair" => 1, # "KSET",
	     "upperatl" => 1, # "KSET",
	     "upperaad" => 1, # "KSET",

	     "tovclr" => 1, # "KSET",
	     "tovclrtl" => 1, # "KSET",
	     "tovclrad" => 1, # "KSET",

	     "satem" => 1, # "KSET",
	     "satemtl" => 1, # "KSET",
	     "satemad" => 1, # "KSET",

	     "getdep" => 1,
	     "depart" => 1,

#-- Being done already for MINIM & TRAJ > 0
	     "ecset" => 1,
	     "smtov" => 1,

#-- Now in manual mode:
	     "settc" => 1,
	     "comtc" => 1,
	     );


#
#-- ODB-masters : The routines where to include 'CALL getdb' and 'CALL putdb'
#

%masters =  (
	     "mkglobstab" => "-1",
	     "obatabs" => "-1",
	     "suobarea" => "-1",
	     "castor" => "-1",
	     "ecset" => "-1",

	     "hop"  => "KSET",
	     "hoptl"  => "KSET",
	     "hopad"  => "KSET",
	     "hretr"  => "KSET",

	     "settc" => "-1",
	     "comtc" => "-1",
	    );


#
#-- For routines we know in advance that the ROBSAR should be PREPORT or so
#

%obsar = (
	     "redts"    => "PTEMP",
	     "thickpwc" => "PREPORT",
	     "sumup"    => "PREPORT",
	     "thinup"   => "PREPORT",
	     "chrsta"   => "PREPORT",
	     "chreve"   => "PREPORT",
	     "chdsta"   => "PREPORT",
	     "chdeve"   => "PREPORT",
	     "gereve"   => "PREPORT",
	     "gedeve"   => "PREPORT",
	     "flgdse"   => "PREPORT",
	     "fgwnd"   => "PREPORT",
	     "fgchk"   => "PREPORT",
	     "modrl"   => "PREPORT",
	     "flgdmx"   => "PREPORT",
	     "gedsta"   => "PREPORT",
	     "genada"   => "PREPORT",
	     "gersta"   => "PREPORT",
	     "stord"   => "PREPORT",
	     "gereve2"   => "PREPORT",
	     "gedeve2"   => "PREPORT",
	  );
	  
#
#-- Read file(s)
#

$beginstmt='^\s*(?:IF|CALL\s+|\w+\s*=|\w+.*\)\s*=)';
$endstmt='^\s*(?:RETURN\s*$|END\s*$|END\s+SUBROUTINE\s*$)';
$nl = "\n";
$undef = "<undef>";
$saverobsar = $robsar;


foreach $infile ( @ARGV ) {
    $robsar = $saverobsar;

    if ( ! -f $infile) { 
	print STDERR "**Warning: Input file '$infile' does not exist\n";
	next;
    }

    $basename = $infile;
    $basename =~ s/\.[fF].*$//;
    $basename =~ s#.*/##;

    next if ( $basename =~ /_new$/);

    $dirname  =  $infile;
    if ( $dirname =~ m#/# ) {
	$dirname  =~ s#(.*)/.*$#$1#;
    }
    else {
	$dirname  = ".";
    }

#    print STDERR "'$dirname':'$basename'\n";
    
    $begin_done = 0;
    $end_done = 0;
    $is_master = $masters{$basename};
    if ($is_master) {
	print STDERR "### Routine '$basename' is an ODB-master\n";
	$Master = uc($basename);
    }

    $outfile = $dirname . "/" . $basename . "_new.F90";

    open(IN,  "<$infile") || die("Can't open input file '$infile'") ;
    @in = <IN>;
    close(IN);

#
#-- Check for certain conflicting NCM-words
#   Convert NCMAX to nCMAX
#   Convert NCMAFL to nCMAFL
#   Convert NCM1DBP to NCM1DBP_
#

    $anyncm = 0;
    for ( @in ) {
	while (/\bNCMAX\b/) { s/\bNCMAX\b/nCMAX/; }
	while (/\bNCMAFL\b/) { s/\bNCMAFL\b/nCMAFL/; }
	while (/\bNCM1DBP\b/) { s/\b(NCM1DBP)\b/${1}_/; }
	if (/\bNCM\w+\b/) { $anyncm = 1; }
    }
    
#
#-- Change ROBSAR to be temporarely something else for this file
#

    if ($robsar eq "ROBSAR" && defined($obsar{$basename})) {
	$robsar = $obsar{$basename};
        print STDERR "$infile: Using $robsar for ROBSAR\n";
    }

#
#-- Check whether any ROBSARs
#

    $anyrobsar = 0;
    for ( @in ) {
#	s/PREPORT/ROBSAR/g;
	if (/$robsar/) { $anyrobsar = 1; last; }
    }

    if (!$anyrobsar) {
	if ($anyncm) {
	    print STDERR "**Warning('$infile') : NO ${robsar}'s";
	    print STDERR " : NCM-words found";
	    if ($excluded{$basename}) {
		print STDERR " : in exclusion list";
	    }
	    print STDERR $nl;
	}
	next;
    }

#
#-- In exclusion list ?
#

    if ($excluded{$basename}) {
	print STDERR 
	    "**Warning: Input file '$infile' in exclusion list => not processed\n";
	next;
    }

    print STDERR "xdiff $infile $outfile\n";

#
#-- Initialize
#
    
    %names = ();

    $jloop = 0;
    
    $lnkh2b = 0;

    @rstatev = (); 
    @dstatev = ();

    @jbody = ();

    while ( ($key,$value) = each(%ref) ) {
	if ($value < 0 || $value >= 0) { $ref{$key} = 0; }
#	$ref{$key} = 0;
    }

    %usearr = ();
    %useprint = ();
    $usecnt = 0;
    @useorder = ();
 
    $hjo_trigger = 0;

#
#-- Convert all bit occurences & pointers N*(OC|BP) to n*(OC|BP)
#

    for ( @in ) {
	while (/\bN(\w+(?:OC|BP))\b/) { s/\bN(\w+(?:OC|BP))\b/n$1/; }
    }

#
#-- Scan for NCM-length references and remove them
#   Search for body loops
#   Replace STATUS & EVENT routines with statement function calls
#   Replace RTOC with TRANSFER-intrinsic
#

    $ten9s  = "9" x 10;
    $nine9s = "9" x 9;

    for ( @in ) {
#	/^[*Cc]|^[\#!]|^\s*$/ && next;
	if (/CALL\s+RTOC/) {
	    s/CALL\s+RTOC\((\s*[^,]*),(\s*[^,]*),(\s*[^,]*)\)/$2 = TRANSFER($1, $2)/;
	}

        if (/MTYPOB\(/) {
          s/=\s*(MTYPOB\([^)]*\))\s*$/= MOD($1,100)/;
        }

#	if (/^(\s*IFC1=)ICMBFL\+ICMBRIL\+(NCMIFC1)(\(NUPTRA\+1\))/) {
#	    $key = "$2zzz";
#	    $ref{$key}++;
#	    $ref{$2}++;
#	    $_ = "$1$2$3$nl";
#	    next;
#	}

#-- Do not understand this at all !!
#	if (/\+ICMBFL\+ICMBRIL/) {
#	    s/\+ICMBRIL(\+NCM)/$1/;
#	}
#
#	if (/\+ICMBFL\+NCM/) {
#	    s/\+ICMBFL\+ICMBRIL//g;
#	}
#-- End of understanding!

        if (/ICMXXX = ILFW \+ ILRIW \+ KCMXXX/) {
	    s/ICMXXX = ILFW \+ ILRIW \+ KCMXXX/ICMXXX = KCMXXX/;
	}

        if (/\bICMXXX\b/) {
	    s/\bICMXXX\b/NCMXXX/g;
	    $key = "NCMXXX";
	    $ref{$key}++;
	}

        if (/\bI(ANMOM|BAROM)HP\b\s*=\s*(NCM\w+)/) {
	    $tag = $1;
	    $anbar = $2;
	    s/\bI${tag}HP\b(\s*=\s*)NCM/NCM$tag${1}ncm/;
	    $key = "NCM$tag";
	    $ref{$key}++;
	    $ref{$anbar}++;
	}

	if (/ROBSAR/ && /\bI(ANMOM|BAROM)HP\b/) {
	  s/\+ICMHFLN\+I(ANMOM|BAROM)HP/\+NCM$1/;
	}

        if (/\b(NRESECR)\b/) {
            $key = $1;
	    s/\bNRESECR\b/NCM$key/g;
	    $key = "NCM$key";
	    $ref{$key}++;
	}

#        if (/\+\b(IFC1)\b/) {
#	    $key = "NCM${1}zzz";
#	    s/\+\b(IFC1)\b/\+$key/g;
#	    $ref{$key}++;
#	}

        if (/NCMNLV/) {
            if (/(INTREA|INT)/) {
		s/$1//;
	    }
	    if (/$robsar\((\w+)\s*\+\s*NCMNLV\s*\)/) {
	      if ($basename eq "ecset" || $basename eq "smtov") {
		s/\($robsar\((\w+)\s*\+\s*NCMNLV\s*\)\)/ ROBSU(ICURPO,MLNK_hdr2body(2))/;
		$ref{"MLNK_hdr2body"}++;
	      }
	      else {
                s/$robsar\((\w+)\s*\+\s*NCMNLV\s*\)/(MLNKH2B($1+1)-MLNKH2B($1))/;
                $jloop++;
	      }
	    }
	    elsif (/$robsar\((ICURPO\(JOBS\))\s*\+\s*NCMNLV\s*\)/) {
		s/$robsar\((ICURPO\(JOBS\))\s*\+\s*NCMNLV\s*\)/(MLNKH2B($1+1)-MLNKH2B($1))/;
		$jloop++;
	    }
        }

#	if ($basename eq "satem") {
#	    if (/^\s*\&\s*ROBSAR/) {
#   	       s/(^\s*\&\s*)[ ]ROBSAR\((ICURPO)\+1\),ICMRLN\s*$/$1 $2$nl/;
#            }
#            $names{"ROBHDR"} = 1;	    
#	}

        if ($basename eq "hdepart") {
	    if (/ROBSAR/ && /NCMIOMSN/) {
              s/(^\s*ROBSAR\(IIPOSRD\+NCMIOMSN\(NDEPNO,NUPTRA)/!-ODB $1/;
              s/ROBSAR/RobsaR/;
	      s/NCMIOMSN/ncmIOMSN/;
            }
        }
	elsif ($basename =~ /^hop/) {
	  if (/ROBSAR/ && /ICMBFL/ && /ICMBRIL/) {
#             print STDERR "$_";
		s/\+ICMBFL\+ICMBRIL//;
#             print STDERR "$_";
	  }
	}
	elsif ($basename eq "obatabs") {
	    if (/ROBSAR/ && /ICURPNT/ && /NCMRLN/) {
		s/(ICURPNT = ICURPNT \+).*$/$1 1/;
	    }
	    elsif (/^\s*ICURPNT  = KADDR/) {
		s/(ICURPNT  = KADDR)\s*$/$1 + 1$nl/;
	    }
#	    elsif ( /^\s*MOBPNT\(IOBS\) = ICURPNT/ ) {
#		s/^(\s*MOBPNT\(IOBS\) =) ICURPNT\s*$/$1 KADDR + JOBS/;
#	    }
	}
	elsif ($basename eq "mkglobstab") {
	    if (/^\s*ICURPO = NTSLPT\(JTSLOT\)/) {
		s/(ICURPO = NTSLPT\(JTSLOT\))\s*$/$1 + 1$nl/;
	    }
	}
	elsif ($basename eq "suobarea") {
	    if (/^\s*SUBROUTINE\s+SUOBAREA/) {
		s/^(\s*SUBROUTINE\s+SUOBAREA\()/$1 KTSLOTNO,/;
	    }
	}
	elsif ($basename eq "ecset") {
	    if (/^\s*SUBROUTINE\s+ECSET/) {
		s/^(\s*SUBROUTINE\s+ECSET\()/$1 KTSLOTNO,/;
	    }
#	    elsif (/^\s*IF\([.]NOT[.]LELAM[.]OR[.]ROBSAR\(ICURPO\+NCMTLA/) {
#		s/^(\s*)(IF\([.]NOT[.]LELAM[.]OR[.]ROBSAR\(ICURPO\+NCMTLA)/${1}ICURPO = MOBPNT(KOFFTOT+JOBS)$nl$1$2/;
#	    }
	}

	!/NCM/ && next;

	chomp();
        $line = $_;
	$post = $_;
	$new = "";
	while (/\b(NCM\w+)\b\s*([+,]?)/) {
	    $new .= $`;
	    $post = $';
	    $key  = $1;
	    if (!defined($label{$key})) { 
		print STDERR "--- label-KEY='$key' not defined in line:\n$line\n"; 
		$label{$key} = $undef;
	    }
	    if ($label{$key} ne "LENGTH") { $new .= $&; }
	    $_ = $post;
	}
	$_ = $new . $post . $nl;
    }

#
#-- Detect CURPO-case (generally KCURPO or ICURPO)
#
    $crp = "";
    for ( @in ) {
	if (/\b(\w+URPO\(\w+\))/ || /\b(\w+URPO)\b/) { 
	    $new = $1;
	    if ( $crp ne "" && $crp ne $new ) {
		print STDERR "CURPO changed from '$crp' to '$new'\n";
	    }
	    $crp = $new;
	}
    }

    print STDERR "CURPO-case : $crp\n";

    $b1 = "$crp\\+ICMHLN,$crp\\+IRLN-1,IBODLN";
    $b2 = "$crp\\+ICMHLN,$crp\\+ICMRLN-1,ICMBLN";
    $b3 = "\\s*1\\s*,\\s*INLV";
    $b4 = "\\s*1\\s*,\\s*ICMNLV";
    $b5 = "$crp\\+IHLN,$crp\\+IRLN-1,IBLN";
    $b6 = "$crp\\+ICMHLN,$crp\\+IRLN-1,ICMBLN"; 
    $b7 = "\\s*ITEM \\+ 1, INLV";
    $oldbdl="=\\s*(?:$b1|$b2|$b3|$b4|$b5|$b6|$b7)";
    $newbdl="= MLNKH2B($crp),MLNKH2B($crp+1)-1";

#    print STDERR "oldbdl='$oldbdl'\n";
#    print STDERR "newbdl='$newbdl'\n";

#
#-- Transform ROBSAR to {ROBHDR/MOBHDR, ROBODY/MOBODY, SAT*, ROBSIM}
#

    for ( @in ) {
#	/^[*Cc]|^[\#!]|^\s*$/ && next;

	/^\s*USE/ && next;

	if (/$oldbdl/) { 
	    $jb = $_;
	    chomp($jb);
	    if (/:/) { $jb =~ s/.*:\s*//; }
	    $jb =~ s/\s*DO\s+\b(\w+)\s*=.*/$1/;
	    if (!defined($jbody[$lnkh2b-1]) ||
		(defined($jbody[$lnkh2b-1]) && $jbody[$lnkh2b-1] ne $jb)) {
		print STDERR ">> $lnkh2b : jb = $jb\n";
		push(@jbody, $jb);
		$lnkh2b++; 
		$jloop++;
	    }
	    s/$oldbdl/$newbdl/; 
	    next;
	}

#	!/$robsar/ && next;

	if (/(CALL\s+CHRSTA\b\s*)/)        { 
	    s/$1\(\w+\b.*?'\s*(.*)'/abc = ICHSTAT_$1( abc/; 
	    s/abc/MOBHDR($crp,MDBRST)/g;
	    $ref{"NCMRST"}++;  push(@rstatev, "NCMRST");
            $names{"MOBHDR"} = 1;
	    next; 
	} elsif (/(CALL\s+CHDSTA\b\s*)/)   { 
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for CHDSTA (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/$1\(\w+\b.*'\s*(.*)'/abc = ICHSTAT_$1( abc/;
	    s/abc/MOBODY($jb,MDBDSTA)/g;
	    $ref{"NCMDSTA"}++; push(@dstatev, "NCMDSTA");
	    $names{"MOBODY"} = 1;
	    next; 
	} 

        if (/(CALL\s+CHREVE\b\s*)/)   {
	    s/$1\(\w+\b.*,.*,(.*)\s*\)\s*/abc = ICHEV1( abc,$1)$nl/;
	    s/abc/MOBHDR($crp,MDBREV1)/g;
	    $ref{"NCMREV1"}++; push(@rstatev, "NCMREV1");
            $names{"MOBHDR"} = 1;
	    next; 
	} elsif (/(CALL\s+CHDEVE\b\s*)/) { # *NOT* for datum (body) EVENT#2 (CALL CHDEVE2)
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for CHDEVE (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/$1\(\w+\b.*,.*,.*,(.*)\s*\)\s*/abc = ICHEV1( abc,$1)$nl/;
	    s/abc/MOBODY($jb,MDBDEV1)/g;
	    $ref{"NCMDEV1"}++; push(@dstatev, "NCMDEV1"); 
	    $names{"MOBODY"} = 1;
	    next; 
	}

	if (/(CALL\s+GERSTA\b\s*)/)        { 
	    s/($1\(\w+\(.*?)\+1\),.*,(.*,.*\))/$1+NCMRST),$2/;
	    push(@rstatev, "NCMRST");
	} elsif (/(CALL\s+GEDSTA\b\s*)/) {
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for GEDSTA (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\()$crp\+1\),.*,(.*,.*\))/$1$jb+NCMDSTA),$2/;
            s/GEDSTA/NGEDSTA/;
	    push(@dstatev, "NCMDSTA");
	} 

	if (/(CALL\s+GENADA\b\s*)/)        {
	    s/($1\(\w+\()$crp\+1\),.*,(.*\))/${1}1+NCMDSTA),MLNKH2B,$crp,$2/;
            s/GENADA/NGENADA/;
	    push(@dstatev, "NCMDSTA");
#	    push(@rstatev, "NCMNLV");
	    $jloop++;
	}

	if (/(CALL\s+CHDEVE2\b\s*)/)        {
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for CHDEVE2 (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\().*?\),.*,.*,(.*\))/${1}$jb+NCMDEV2),$2/;
            s/CHDEVE2/NCHDEVE2/;
	    push(@dstatev, "NCMDEV2");
	}

	if (/(CALL\s+GEREVE\b\s*)/)        { 
	    s/($1\(\w+\(.*?)\+1\).*,(.*,.*\))/$1+NCMREV1),$2/;
            s/GEREVE/NGEREVE/;
	    push(@rstatev, "NCMREV1");
	} elsif (/(CALL\s+GEDEVE\b\s*)/) {
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for GEDEVE (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\()$crp\+1\).*,(.*,.*\))/$1$jb+NCMDEV1),$2/;
            s/GEDEVE/NGEDEVE/;
	    push(@dstatev, "NCMDEV1");
	} 

	if (/(CALL\s+GEREVE2\b\s*)/)        { 
	    s/($1\(\w+\([^+]*)\+1\),.*,(.*\))/$1+NCMREV2),$2/;
            s/GEREVE2/NGEREVE2/;
	    push(@rstatev, "NCMREV2");
	} elsif (/(CALL\s+GEDEVE2\b\s*)/) {
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for GEDEVE2 (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\()$crp\+1\).*,(.*\))/$1$jb+NCMDEV2),$2/;
            s/GEDEVE2/NGEDEVE2/;
	    push(@dstatev, "NCMDEV2");
	} 

        if (/(CALL\s+FLGDSE\b\s*)/)        { 
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for FLGDSE (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\().*?\+1\).*,('.*',.*\))/$1$jb+NCMFLG),$2/;
            s/FLGDSE/NFLGDSE/;
	    push(@dstatev, "NCMFLG");
	} elsif (/(CALL\s+FLGDMX\b\s*)/)        { 
	    if (!$jbody[$lnkh2b-1]) { 
		print STDERR "??? jb NOT defined for FLGDMX (at \$lnkh2b-1 = $lnkh2b-1)\n"; 
	    }
	    $jb = defined($jbody[$lnkh2b-1]) ? $jbody[$lnkh2b-1] : $undef;
	    s/($1\(\w+\().*?\+1\).*,(.*,.*\))/$1$jb+NCMFLG),$2/;
            s/FLGDMX/NFLGDMX/;
	    push(@dstatev, "NCMFLG");
	}

        if (/CALL\s+FGWND/) {
	    s/\s+FGWND\((.*),(.*),(.*),(.*),(.*)\)/ NFGWND($1,$2)/;
	}
        elsif (/CALL\s+FGCHK/) {
	    s/\s+FGCHK\((.*),(.*),(.*)\)/ NFGCHK(KSET,JOBS)/;
	}

        if (/$robsar\s*\(NCM/) {
	    chomp();
	    $line = $_;
	    $post = $_;
	    $new = "";
	    while (/($robsar\s*\()\b(NCM\w+)\b/) {
		$pre  = $`;
		$this = $&;
		$post = $';
		$new .= $pre . $1 . "KCURPO+" . $2;
		$_ = $post;
	    }
	    $_ = $new . $post . $nl;
	}

	chomp();
        $line = $_;
	$post = $_;
	$new = "";
	while (/$robsar\s*\(.+?\+\b(NCM\w+)\b/) {
	    $pre  = $`;
	    $this = $&;
	    $post = $';

	    $_ = $this;

	    $key = $1;
	    $ref{$key}++;

	    if (!defined($cma{$key})) { 
		print STDERR "--- cma-KEY='$key' not defined\n$line\n"; 
		$cma{$key} = $undef;
		$ref{$key} = 0;
	    }
	    else {
		s/$robsar/$label{$key}/;
		$names{$label{$key}} = 1;
	    }

	    $new .= $pre . $_;
	    $_ = $post;
	}
	$_ = $new . $post . $nl;

	if (/OBODY/) {
	    s/(OBODY\(J[+-])IBODLN\+/$1#1,/;
	    s/(OBODY\(J[+-])ICMBLN\+/$1#1,/;
        }

	if (/(?:[MR]OBHDR|[MR]OBODY|SAT[MS]LEV|SATPRED|SATHDR|SATBODY|ROBSIM)/) {
	    chomp();
	    $post = $_;
	    $new = "";
	    while (/((?:[MR]OBHDR|[MR]OBODY|SAT[MS]LEV|SATPRED|SATHDR|SATBODY|ROBSIM)\s*\(\s*\w+)(\s*)\+(\s*)(\w+)/) {
		$new .= $`;
		$post = $';
		$this = "$1$2,$3$4";
		$new .= $this;
		$_ = $post;
	    }
	    $_ = $new . $post . $nl;
	}

	if (/^\s*IPOSRD/) {
 	    s/^(\s*IPOSRD=\s*\w+).*$/$1/;
 	}

	if (/OBODY\s*\(\s*(\w+),/) { 
	    $jb = $1;
	    if (!defined($jbody[$lnkh2b-1]) ||
		(defined($jbody[$lnkh2b-1]) && $jbody[$lnkh2b-1] ne $jb)) {
		print STDERR "%% $lnkh2b : jb = $jb\n";
		push(@jbody, $jb);
		$lnkh2b++; 
	    }
	    next;
	}
    }

#
#-- Handle USE-blocks
#

    scan_use();

    if ($robsar eq  "ROBSAR") {
	if (present("YOMOBA", "ROBSAR")) {
	    remove_var("YOMOBA", "ROBSAR");
	}
    }

    if ($jloop > 0) { add_vars("YOMDB", "MLNKH2B"); }

    if ($basename eq "advfl") { 
	$names{"SATMLEV"} = 1;
	@list = qw(NCM1DVP NCM1DVT1 NCM1DVT2 NCM1DVQ1 NCM1DVQ2 NCM1DVO1 NCM1DVO2);
	foreach $key ( @list ) {
	  $ref{$key} = 1;
	}
	add_vars("YOMDB", @list);
    }
    elsif ($basename eq "obatabs") {
	add_vars("YOMECTAB","NTSLOTNO");
    }
    elsif ($basename eq "hop"   || 
	   $basename eq "hoptl" || 
	   $basename eq "hopad" ||
	   $basename eq "hretr") {
	if (!present("YOMLUN","NULERR")) {
	  add_vars("YOMLUN","NULERR");
	}
    }
    elsif ($basename eq "ecset") {
	if (!present("YOMDB","MLNK_hdr2body")) {
	  add_vars("YOMDB","MLNK_hdr2body");
	}
	add_vars("YOMDIMO","NACTIM");
	add_vars("YOMCT0","NCONF");
	add_vars("YOMCOSJO","LTC");
    }
    elsif ($basename eq "smtov") {
	if (!present("YOMDB","MLNK_hdr2body")) {
	  add_vars("YOMDB","MLNK_hdr2body");
	}
    }
    elsif ($basename eq "mkglobstab") {
	if (!present("YOMDB","MLNKH2SAT")) {
	  add_vars("YOMDB","MLNKH2SAT");
	}
    }

    foreach $key (keys %names) {
	add_vars("YOMDB", $key);
    }

    if (defined($names{"SATMLEV"})) { add_vars("YOMDB", "MLNKH2SAT"); }

    add_vars("YOMCMHDR", @rstatev);
    add_vars("YOMCMBDY", @dstatev);

#
#-- Empty ROBSAR()'s  [ not yet there ]
#   Change NCM* to MDB*
#   Change N*OC to M*OC
#   Change N*BP to M*BP
#

    $in_use = 0;
    for ( $j=0; $j<@in; $j++ ) {
	$skip[$j] = 0;

	$_ = $in[$j];

	if (/^\s*USE\s+(\w+)\b\s*,\s*ONLY\s*:\s*/) { 
	    $in_use = 1;
	    $skip[$j] = 1;
	    next;
	}
	elsif ($in_use) {
	    /^[*Cc]|^[\#!]|^\s*$/ && next;
	    /^\s*USE\s+(\w+)\b\s*,\s*ONLY\s*:\s*/ && redo; # Another USE-stmt
	    if (/^\s*(IMPLICIT|INTEGER|REAL|CHARACTER)/) { # End of USEs
		$in_use = 0;
		redo;
	    }
	    elsif (/^Skip_This!/) {
		$skip[$j] = 1;
		next;
	    }
	    else {
		$in_use = 0;
	    }
	}

	if (/\b(NCM\w+)\b/) {
	    chomp();
	    $in_call = (/CALL\s+\w+/);
	    $post = $_;
	    $new = "";
	    while (/\b(NCM\w+)\b\s*[+,]?/) {
		$new .= $`;
		$post = $';
		$key  = $1;
		$this = $&;
		if ($in_call && $ref{$key} <= 0) { $ref{$key}++; }
		if (!defined($ref{$key})) { 
		    print STDERR "??? ref{$key} not defined\n"; 
		    $new .= $this;
		}
		elsif ($ref{$key} > 0) { 
		    $this =~ s/NCM/MDB/;
		    $new .= $this;
		}
		$_ = $post;
	    }
	    $_ = $new . $post . $nl;
	}

	$in[$j] = $_;
    }

#
#-- Miscellaneous filtering
#

    for ( $j=0; $j<@in; $j++ ) {
	$skip[$j] && next;

	$_ = $in[$j];

	if (/INT/) {
	    s/^(\s*.*?=\s*)REAINT\((.*)\)\s*$/$1$2$nl/;
	    s/^(\s*.*?=\s*)INTREA\((.*)\)\s*$/$1$2$nl/;
	    s/\bINTREA\s*\(MOB/\(MOB/g;
	    s/\bINT\s*\(MOB/\(MOB/g;
	    s/\bAINT\s*\(ROB/\(ROB/g;
#	    s/\bNINT\s*\(ROB/\(ROB/g;
	}

	if (/#1/) {
	    s/#1/1/g;
	}

#-- Process ABNOB & pick MOBPNT effective argument
        if (/ABNOB/) {
	    s/(ICURPO\()(\w+)\)(\s*=\s*MOBPNT\()IABNOB\)/$1$2)$3$2)/;
	    s/MOBPNT\(MABNOB\(KOBS,KSET\)\)/MOBPNT(KOBS)/;
	    if (/^\s*(IABNOB\w*)\b\s*=\s*MABNOB\(([^ ,]*),/) { $jobs{$1} = $2; }
            elsif (/^\s*(IABNOB\w*)\b\s*=\s*(KABNOB\w*)\s*$/) { $jobs{$1} = "KOBS"; }
            elsif (/^\s*(IABNOB\w*)\b\s*=\s*(\w+)\s*$/) { $jobs{$1} = $2; }
	    s/($crp\w*\s*=\s*MOBPNT\s*\()([IK]ABNOB\w*)\b\)/$1$jobs{$2}\)/;
	}

#--Doesn't work very well in certain situations ... atching parenthesis problem!
#	s/\(((?:MOB|ROB)(?:HDR|ODY)\([^,]*,[^)]*\))\)\s*$/$1$nl/;

	if (/(?:[MR]OBHDR|[MR]OBODY|SAT[MS]LEV|SATPRED|SATHDR|SATBODY|ROBSIM)/) {
	    chomp();
	    $post = $_;
	    $new = "";
	    while (/((?:[MR]OBHDR|[MR]OBODY|SAT[MS]LEV|SATPRED|SATHDR|SATBODY|ROBSIM)\s*\([^\+]*)\+(\s*)(MDB\w+)/) {
		$new .= $`;
		$post = $';
		$this = "$1,$2$3";
		$new .= $this;
		$_ = $post;
	    }
	    $_ = $new . $post . $nl;
	}

	if (/\bMDBXXX\b/) {
	    s/\bMDBXXX\b/ICMXXX/g;
	}

        if (/\bMDB(ANMOM|BAROM)\b\s*=\s*ncm/) {
	    $tag = $1;
	    s/\bMDB${tag}\b(\s*=\s*)ncm/I${tag}HP${1}MDB/;
	}

        if (/,\bMDB(ANMOM|BAROM)\b/) {
	    s/,\bMDB(ANMOM|BAROM)\b/,I${1}HP/;
	}

#	if (/\bMDBIFC1zzz\b/) {
#	    s/\bMDBIFC1zzz\b/IFC1/g;
#	}

	if (/\bMDBNRESECR\b/) {
	    s/\bMDB(NRESECR)\b/$1/g;
	    remove_var("QALBAR", "NCMNRESECR");
	    add_vars("QALBAR", "NRESECR");
	}

	s/ILEV = IPOS\+\(JNLV-1\)\*IBLN/ILEV = JNLV/;
        s/IPOS = KCURPO \+ IHLN \+ \(JNLV\-1\)\*IBLN/IPOS = JNLV/;
        s/IPOS = KCURPO \+ IHLN \+ \(J-1\)\*IBLN/IPOS = J/;
	s/ILEV = ICURPO\+ICMHLN\+\(JNLV-1\)\*IBODLN/ILEV = JNLV/;
        s/ILEV = ICURPO\+ICMHLN\+\(J-1\)\*ICMBLN/ILEV = J/;
        s/IPOS = ICURPO \+ IHLN \+ \(JNLV-1\)\*IBLN/IPOS = JNLV/;
        s/ILEV = ICURPO\+IHLN\+\(JLEV-1\)\*IBLN/ILEV = JLEV/;
	s/(IIPOS\s*=\s*ICURPO\(JOBS\))\+ICMHLN\+\(JBDY-1\)\*ICMBLN/$1/;

	if (/$ten9s/) { s/$ten9s/$nine9s/; }

	if (/$robsar/) {
	    if (/$robsar\([^\+]*\+\)/) {
		$_ = $nl;
	    } elsif (!/^[*Cc]|^[\#!]|^\s*$/) {
		s/$robsar/RobsaR/g;
	    }
	}

#-- Doesn't work very well
#	s/(=\s*)\((\w.*)\)\s*$/$1$2$nl/;

        if (/^\s*\w+\s*=\s*ICURPO\+\s*$/) { $_ = $nl; }

        if (/ICURPO/) { s/(ICURPO = ICURPO \+) INTREA\(RobsaR  \(ICURPO\+\)\)/$1 1/; }

	if (/KCURPO/) { s/(^\s*IOFFSET = KCURPO\(JOBS\))\+\s*$/$1$nl/; }

	if (/JWAG,ICMBRL,/) { s/JWAG,ICMBRL,/JWAG,/; }
	if (/JWAG,ICMBFL\+ICMBRIL\+/) { s/JWAG,ICMBFL\+ICMBRIL\+/JWAG,/; }
#	if (/\s*\+\s*ICMBFL\s*\+\s*ICMBRIL\s*$/) { s/\s*\+\s*ICMBFL\s*\+\s*ICMBRIL\s*$//; }
	if (/\s*\+\s*ICMBFL\s*\+\s*ICMBRIL\b/) { s/\s*\+\s*ICMBFL\s*\+\s*ICMBRIL\b//; }

	if (/\+-1\s*$/) { s/\+-1\s*$/$nl/; } # -- here --

	if ($basename eq "dvsfl") {
	    if (/J-1/) { s/IOFFSET\+\(J-1\)\*7\+/IJ,/; }
	    if (/DO J = 1/) { 
		s/(^\s*)(DO J = 1, KRTLEV)/$1$2$nl$1  IJ = MLNKH2SAT(IOFFSET)+(J-1)/;
		s/(^\s*)(DO J = 1, KBOTLV-KTOPLV\+1)/$1$2$nl$1  IJ = MLNKH2SAT(IOFFSET)+(J-1)/;
	    }
	}
	elsif ($basename eq "hretr" ||
	       $basename =~ /^hop/) {
	    if (/INLAMTOP/) {
		s/(^\s*)(DO JLEV = 1,INLAMTOP)/$1$2$nl$1  IJLEV = MLNKH2SAT(ICURPO)+(JLEV-1)/;
	    }
	    if (/SAT[MS]LEV/) { 
		s/(SAT[MS]LEV\b.*)-1\)\s*$/$1)$nl/; 
	        s/IPO\+\(JLEV-1\)\*NO1DVVA\+MDB1DVT2/IJLEV,MDB1DVT2/;
	    }
	    if (/SATSLEV\(IPO/) {
		s/(SATSLEV)\(IPO/$1(ICURPO/;
	    }
	    if (/SATPRED\(IPO/) {
		s/(SATPRED)\(IPO/$1(ICURPO/;
	    }
	    if (/OBODY\(/ && /ICMBLN/) {
	      s/IIPOS-ICMBLN/IIPOS-1/;
	      s/IIPOS,ICMBLN/IIPOS+1/;
	    }
	    if (/CALL NGEDSTA/) {
	      s/CALL NGEDSTA\(RobsaR\(ICURPO\(JOBS\)\+1\),IRLN,ISQN,INSTA,IDSTA\)/CALL NGEDSTA(MOBODY(ICURPO(JOBS),MDBDSTA),INSTA,IDSTA)/;
	      if (!present("YOMDB","MDBDSTA")) { add_vars("YOMDB","MDBDSTA"); }
	    }
	    if (/CALL THICKPWC/) {
		s/THICKPWC\(RobsaR\(ICURPO\(JOBS\)\+1\),ICMRLN/THICKPWC(ICURPO(JOBS)/;
	    }
	    if (/IPO =/) {
		s/(^\s*IPO = ICURPO\(JOBS\))\+\s*$/$1$nl/;
	    }

	    if (/IBDY_START/) {
		s/(^\s*IBDY_START=)ICURPO\(JOBS\)\+ICMHLN\s*$/${1}MLNKH2B(ICURPO(JOBS))/;
		s/(^\s*IIPOS=IBDY_START\+\(JBDY-1\))\*ICMBLN\s*$/${1}$nl/;
	    }
	    if ($basename eq "hop") {
	      if (/LQSCATT/) {
		s/(IF\(IOBSTYPE == NSCATT \.AND\. LQSCATT)\)/${1} .AND. NUPTRA \/= NRESUPD)/;
	      }
	      elsif (/NGEDSTA/) {
		s/(CALL NGEDSTA\(MOBODY\()ICURPO\(JOBS\)/${1}IPOS(JOBS,JBDY)/;
	      }
	    }
	}
	elsif ($basename eq "hinth") {
	  if (/\+ICMHFLN\+/) { s/\+ICMHFLN\+/,/; }
	}
	elsif ($basename eq "hjo") {
	  if ($hjo_trigger) {
	    if (!/^\!/) { s/(.*)/  $1/; }
	  }
#	  if (/ROBODY/ && /MDBIOM0/) {
#	    s/ROBODY\(IIPOSRD,MDBIOM0/$nl    ROBODY(IIPOSRD,MDBIOM0/;
#	  }
	  if (/,IABNOB,/) {
	    s/,IABNOB,/,IABNOB,IOBS,/;
	  }
	  elsif (/^\s*CALL PRETC\(1,1,1,/) {
	    s/(^\s*)(CALL PRETC\(1,1),1,/${1}IOBS = JOBS\n$1$2,IOBS,/;
	  }
	  elsif (/Store 'effective' dep/) {
	    s/(^\s*\!\*          1\.5\.5 Store 'effective' departure.*)$/$1\nIF (NUPTRA \/= NRESUPD) THEN/;
            $hjo_trigger = 1;
	  }
	  elsif (/^  ENDDO/ && $hjo_trigger) {
            s/(.*)/$1\nENDIF/;
	    $hjo_trigger = 0;
	  }
	}
	elsif ($basename eq "mkglobstab") {
	    if (/SATPRED\(ICURPO,/) {
		s/SATPRED\(ICURPO,/SATPRED(MLNKH2SAT(ICURPO),/;
	    }
	}
	elsif ($basename eq "settc") {
	  if(/OBS_LOOP1/) {
		s/(^\s*OBS_LOOP1: DO JOBS = 1, )NOBTOT(\s*)/${1}IDBINFO(1)$2/;
	  }
	}

	if (/MOPRCLS/) {
	    s/(CALL\s+MOPRCLS\(JOBS,)ICMBFL,ICMBRIL,/$1/;
	}

	$in[$j] = $_;
    }

#
#-- Convert all bit occurences & pointers n*(OC|BP) to N*(OC|BP)
#   Convert nCMAX to NCMAX back again
#   Convert nCMAFL to NCMAFL back again
#

    for ( @in ) {
	while (/\bn(\w+(?:OC|BP))\b/) { s/\bn(\w+(?:OC|BP))\b/N$1/; }
	while (/\bnCMAX\b/) { s/\bnCMAX\b/NCMAX/; }
	while (/\bnCMAFL\b/) { s/\bnCMAFL\b/NCMAFL/; }
	while (/\bMDB1DBP_\b/) { s/\b(MDB1DBP)_\b/${1}/; }
        while (/\bncmIOMSN\b/) { s/ncmIOMSN/NCMIOMSN/; }
    }

#
#-- OBODY(IPOSRD mangling ...
#

    if ($basename eq "setqccma" || $basename eq "hdepart") {
	for ( @in ) {
	  s/\bIIPOS/IPOS/g;
	  if (/OBODY\(IPOSRD/) { s/(OBODY\(IPOS)RD/$1/g; }
	  elsif (/^\s*IPOSRD\s*=\s*IPOS\s*$/) { s/^\s*IPOSRD\s*=\s*IPOS\s*$//; }
	}
    }

#== The following do not exist anymore since CY21R2 ==
#    elsif ($basename eq "extpress" || $basename eq "extpres") {
#	for ( @in ) {
#	  if (/OBODY\(IPOSRD/) { s/(OBODY\()IPOSRD/${1}J/g; }
#	  elsif (/^\s*IPOSRD\s*=\s*J\s*$/) { s/^\s*IPOSRD\s*=\s*J\s*$//; }
#	}
#    }
#=====================================================

#
#-- For some setup routines we want only the ROBSU's to be present
#

   if ( ($basename eq "ecset" || 
	 $basename eq "smtov" ||
	 $basename eq "mkglobstab" ||
	 $basename eq "obatabs" ||
	 $basename eq "suobarea") && 
	present("YOMDB","MOBHDR")) {
	for ( @in ) {
	  if (/MOBHDR/) { s/MOBHDR/ROBHDR/g; }
	}

	if ($basename eq "ecset") {
	  for ( @in ) {
	    if (/^\s*MABNOB\(ISETP,ISET\) = IOBS/) {
		s/^(\s*)(MABNOB\(ISETP,ISET\))( = IOBS)/$1$2$3\n$1ROBHDR(ICURPO,MDB_abnob_AT_index)$3\n$1ROBHDR(ICURPO,MDB_kset_AT_index) = ISET/;
	    }
	  }
	}

	if ($basename eq "smtov") {
	  for ( @in ) {
	    if (/^\s*DO JTOVS=/) {
		s/(.*)/$1\n  IOBS = IOBSV(IINDEX(JTOVS))\n  ICURPO = MOBPNT(IOBS)/;
	    }
	    if (/^\s*MLNSET\(NSETOT\) = ITV/) {
		s/^(\s*)(MLNSET\(NSETOT\) = ITV)/$1ROBHDR(ICURPO,MDB_kset_AT_index) = NSETOT\n$1$2/;
	    }
	    elsif (/^\s*MABNOB\(ITV,NSETOT\) = /) {
		s/^(\s*)(MABNOB\(ITV,NSETOT\) = )(.*$)/$1${2}IOBS\n$1ROBHDR(ICURPO,MDB_abnob_AT_index) = IOBS/;
#		s/^(\s*)(MABNOB\(ITV,NSETOT\))( = .*$)/$1$2$3\n$1ROBHDR(ICURPO,MDB_abnob_AT_index)$3/;
	    }
	    elsif (/ROBHDR\(ICURPO,MDBETM\)/) {
		s/(ROBHDR\(ICURPO,MDBETM\))/INT($1)/;
	    }
	  }
	}
	remove_var("YOMDB","MOBHDR");

	if ($basename eq "ecset" || $basename eq "smtov") {
	    add_vars("YOMDB", "MDB_kset_AT_index");
	    $ref{"MDB_kset_AT_index"} = 1;
	    add_vars("YOMDB", "MDB_abnob_AT_index");
	    $ref{"MDB_abnob_AT_index"} = 1;
	}

	for ( @in ) {
	  if (/ROBHDR/) { s/ROBHDR/ROBSU/g; }
	}
	add_vars("YOMDB", "ROBSU");
	remove_var("YOMDB","ROBHDR");

	if ($basename eq "ecset" || 
	    $basename eq "obatabs" ||
	    $basename eq "suobarea") {
	  if (!present("YOMDIMO","NOBTOT")) {
	    add_vars("YOMDIMO","NOBTOT");
	  }
	}
   }

#
#-- If it wasn't for ROBSAR, but for PREPORT or so, then
#   modify ROBHDR -> POBHDR, MOBHDR -> KOBHDR
#          ROBODY -> POBODY, MOBODY -> KOBODY etc.
#          MLNKH2B -> KLNKH2B
#   i.e. to correspond to the passed in parameters
#

    if ($robsar ne "ROBSAR") {
	if ($basename ne "thickpwc" &&
	    $basename ne "thinup"   &&
	    $basename ne "sumup") {
	    for ( @in ) {
		if (/[MR]OB/) {
		    s/ROBHDR/POBHDR/g;
		    s/MOBHDR/KOBHDR/g;
		    s/ROBODY/POBODY/g;
		    s/MOBODY/KOBODY/g;
		}
		elsif (/MLNKH2B/) {
		    s/MLNKH2B/KLNKH2B/;
		}
	    }
	    if (present("YOMDB","ROBHDR")) { remove_var("YOMDB","ROBHDR"); }
	    if (present("YOMDB","MOBHDR")) { remove_var("YOMDB","MOBHDR"); }
	    if (present("YOMDB","ROBODY")) { remove_var("YOMDB","ROBODY"); }
	    if (present("YOMDB","MOBODY")) { remove_var("YOMDB","MOBODY"); }
	    if (present("YOMDB","MLNKH2B")) { remove_var("YOMDB","MLNKH2B"); }
	}
    }

#
#-- Finally ... write it all out
#

#    add_vars("GHOST", "WAS_HERE");

    open(OUT, ">$outfile") || die("Can't open output file '$outfile'") ;
    $uses_done = 0;
    for ( $j=0; $j<@in; $j++ ) {
	$prtout = 1;
	$special = 0;
	$_ = $in[$j];
	if (!$uses_done && /^\s*USE\s+(\w+)\b\s*,\s*ONLY\s*:\s*/) { 
	    print_all_uses(OUT);
	    $uses_done = 1;
	}
	elsif (!$skip[$j]) {
	    if (!$begin_done && 
		$is_master && 
		$basename ne "comtc" &&
		/$beginstmt/) {
		print OUT "LOGICAL   :: LLDBRET\n";
		print OUT "INTEGER_M :: IDBINFO(3)\n";
	    }

	    if (!$begin_done &&
		$basename eq "comtc" &&
		/^\s*ZCORTC\(T1,T2\)=/) {
		print OUT "LOGICAL   :: LLDBRET\n";
		print OUT "INTEGER_M :: IDBINFO(3)\n\n";
		print OUT;
		$prtout = 0;
		$special = 1;
	    }
	    if (!$begin_done && (
		$basename =~ /^tovcl/ ||
		$basename eq "dvsfl"  ||
		$basename eq "advfl"  ||
		$basename eq "obatabs" ||
		$basename eq "mkglobstab" ||
		$basename eq "suobarea" ||
		$basename eq "ecset" ||
		$basename eq "settc") &&
		/$beginstmt/) {
		if ($basename =~ /^tovcl/) { 
		  print OUT "INTEGER_M :: IJLEV\n"; 
		}
		if ($basename eq "dvsfl") { 
		   print OUT "INTEGER_M :: IJ\n"; 
		   print OUT "\n";
		   $begin_done = 1;
		}
		elsif ($basename eq "advfl") { 
		   print OUT "INTEGER_M :: J, IJ\n"; 
		   print OUT "\n\n";
		   $begin_done = 1;
		}
		elsif ( $basename eq "obatabs") {
#		   print OUT "INTEGER_M :: IDBINFO(3)\n";
		   print OUT "IDBINFO(1:3) = (/NOBTOT,-1,NTSLOTNO/)\n";
		}
		elsif ($basename eq "suobarea") {
		   print OUT "INTEGER_M :: KTSLOTNO\n";
		   print OUT "IDBINFO(1:3) = (/NOBTOT,-1,KTSLOTNO/)\n";
		}
		elsif ($basename eq "ecset") {
		   print OUT "INTEGER_M :: KTSLOTNO\n";
		   print OUT "IDBINFO(1:3) = (/NOBTOT,-1,KTSLOTNO/)\n";
		}
		elsif ($basename eq "mkglobstab") {
#		   print OUT "INTEGER_M :: IDBINFO(2)\n";
		   print OUT "IDBINFO(1:2) = (/NOBTOT,-1/)\n";
		}
		elsif ($basename eq "settc") {
#		   print OUT "INTEGER_M :: IDBINFO(1)\n";
		   print OUT "IDBINFO(1) = 0\n";
		}
	    }

	    if ($basename eq "advfl") {
		if (/^(\s*)RobsaR\(IP\+JLEV\) = POUT\(JLEV\)\s*$/) {
		  print OUT "${1}JLEV = (J-1)*NO1DVVA\n";
		  print OUT "${1}IJ = MLNKH2SAT(KCURPO) + (J-1)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVP ) = POUT(JLEV+1)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVT1) = POUT(JLEV+2)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVT2) = POUT(JLEV+3)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVQ1) = POUT(JLEV+4)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVQ2) = POUT(JLEV+5)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVO1) = POUT(JLEV+6)\n";
		  print OUT "${1}SATMLEV(IJ,MDB1DVO2) = POUT(JLEV+7)\n";
		  next;
		}
                elsif ( /^(\s*)DO JLEV = 1, NLSAT\*NO1DVVA\s*$/) {
		  print OUT "${1}DO J = 1, NLSAT\n";
		  next;
		}
	    }

	    if ($is_master) { 
		if (!$begin_done && ($special || /$beginstmt/)) {
		    print OUT $nl;
		    if ($basename eq "obatabs" ||
			$basename eq "suobarea" ||
			$basename eq "ecset") {
		      print OUT "CALL GETDB('$Master', $masters{$basename}, IDBINFO, 3, LLDBRET)\n";
		      print OUT "IF (LLDBRET) RETURN\n";
		      print OUT "IF (IDBINFO(1) /= NOBTOT) THEN\n";
		      print OUT "  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')\n";
		      print OUT "  WRITE(NULERR,*)'Expecting NOBTOT=',NOBTOT,', but got =',IDBINFO(1)\n";
		      print OUT "  CALL ABOR1(' ${Master}: INCONSISTENCIES FROM GETDB')\n";
		      print OUT "ENDIF\n";
		    }
		    elsif ($basename eq "mkglobstab") {
		      print OUT "CALL GETDB('$Master', $masters{$basename}, IDBINFO, 2, LLDBRET)\n";
		      print OUT "IF (LLDBRET) RETURN\n";
		      print OUT "IF (IDBINFO(1) /= NOBTOT) THEN\n";
		      print OUT "  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')\n";
		      print OUT "  WRITE(NULERR,*)'Expecting NOBTOT=',NOBTOT,', but got =',IDBINFO(1)\n";
		      print OUT "  CALL ABOR1(' MKGLOBSTAB: INCONSISTENCIES FROM GETDB')\n";
		      print OUT "ENDIF\n";
		    }
		    elsif ($basename eq "hop" || 
			   $basename eq "hoptl" || 
			   $basename eq "hopad" || 
			   $basename eq "hretr") {
#		      print OUT "INTEGER_M :: IDBINFO(2)\n";
		      print OUT "IDBINFO(1:2) = (/MLNSET($masters{$basename}),-1/)\n\n";
		      print OUT "CALL GETDB('$Master', $masters{$basename}, IDBINFO, 2, LLDBRET)\n";
		      print OUT "IF (LLDBRET) RETURN\n";
		      print OUT "IF (IDBINFO(1) /= MLNSET($masters{$basename})) THEN\n";
		      print OUT "  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')\n";
		      print OUT "  WRITE(NULERR,*)'Expecting ',MLNSET($masters{$basename}),', but got =',IDBINFO(1)\n";
		      print OUT "  CALL ABOR1(' ${Master}: INCONSISTENCIES FROM GETDB')\n";
		      print OUT "ENDIF\n";
		    }
		    elsif ($basename eq "settc") {
		      print OUT "CALL GETDB('$Master', $masters{$basename}, IDBINFO, 1, LLDBRET)\n";
		      print OUT "IF (LLDBRET) RETURN\n";
		    }
		    else {
		      print OUT "CALL GETDB('$Master', $masters{$basename}, IDBINFO, 0, LLDBRET)\n";
		      print OUT "IF (LLDBRET) RETURN\n";
		    }
		    print OUT $nl;
		    $begin_done = 1;
		}
		elsif (!$end_done && /$endstmt/) {
#		    if ($basename eq "obatabs") {
#			print OUT "DO JOBS = 1 , KOBTOT\n";
#			print OUT "  IOBS = KOFFTOT+JOBS\n";
#			print OUT "  MOBPNT(IOBS) = IOBS\n";
#			print OUT "ENDDO\n";
#		    }
		    print OUT $nl;
		    if ($basename eq "hop" || 
			$basename eq "hoptl" || 
			$basename eq "hopad" || 
			$basename eq "hretr") {
			print OUT "IDBINFO(1:2) = (/MLNSET($masters{$basename}),-1/)\n";
			print OUT "CALL PUTDB('$Master', $masters{$basename}, IDBINFO, 2)\n";
		    }
		    else {
			print OUT "CALL PUTDB('$Master', $masters{$basename}, IDBINFO, 0)\n";
		    }
		    print OUT $nl;
		    $end_done = 1;
		    if ($basename eq "ecset") {
			print OUT "IF (NCONF/100 == 1 .AND. NACTIM > 1 .AND. LTC) CALL SETTC\n";
		    }
		}
	    }
	    if ($prtout) { print OUT; }
	}
    }
    close(OUT);

#
#-- Check if any unwritten USE blocks 
#

    for $use (keys(%usearr)) {
	if ($useprint{$use} == -1) {
	    print STDERR "$use ";
	    print STDERR $useprint{$use};
	    for (@{$usearr{$use}}) {
		print STDERR " $_";
	    }
	    print STDERR "\n";
	}
    }

}


#*****************
#-- Subroutines --
#*****************


sub scan_use {
    my($use, @vars);

    $use = "";
    for ( @in ) {
	/^[*Cc]|^[\#!]|^\s*$/ && next;
	/^\s*(IMPLICIT|INTEGER|REAL|CHARACTER)/ && last;

	if (/^\s*USE\s+(\w+)\b\s*,\s*ONLY\s*:\s*/) { 
	    $use = $1;
	    s/\&//g;
	    /^.*?ONLY\s*:\s*(.*)$/;
#-            print STDERR "(1) $use : $1\n";
	    @vars = split('\s*,\s*', $1);
	    add_vars($use, @vars);
	}
	elsif ($use eq "") { next; }

	if ($use ne "" && /^\s*\&/) {
	    s/^\s*\&/Skip_This!/;
	    s/\&//g;
	    /^Skip_This!(.*)$/;
#-            print STDERR "(2) $use : $1\n";
	    @vars = split('\s*,\s*', $1);
	    add_vars($use, @vars);
	}
    }
}


sub present {
    my($use, $key) = @_;
    my(@vars);
    @vars = @{$usearr{$use}};
    for (@vars) {
	if ($_ eq "$key") { return 1; }
    }
    return 0;
}


sub move_use {
    my($use, $to) = @_;
    @vars = @{$usearr{$use}};
    for (@vars) {
	$key = $_;
	($key eq "" ) && next;
	if (defined($ref{$key})) { 
#           print STDERR "move_use($use to $to): $key\n";
	    add_vars($to, $key); 
	    remove_var($use, $key);
	}
    }
}


sub compress_use {
    my(@vars, $use, @new, $key);
    $use = $_[0];
    @vars = @{$usearr{$use}};
    @new = ();
    for (@vars) {
	$key = $_;
#        print STDERR "compress_use > '$key' --> ";
	next if ($key eq "" );
#	if ($key eq "" ) {  print STDERR "(none)\n"; next; }
	if (defined($ref{$key})) {
	    ($ref{$key} <= 0) && next;
	    $key =~ s/\bNCM/MDB/;
	}
	$key =~ s/\bn/N/;
	$key =~ s/_\b//;
#        print STDERR "'$key'\n";
	push(@new, $key);
    }
    @{$usearr{$use}} = @new;
}


sub print_all_uses {
    my($out) = @_;
    my($j, $use);

    move_use("YOMCMHDR", "YOMDB");
    move_use("YOMCMBDY", "YOMDB");

    for ($j=0; $j<$usecnt; $j++) {
	$use = $useorder[$j];
	print_use($out, $use);
    }
}


sub print_use() {
    my($out, $start, $only, $nl, $cont, $maxlen);
    my(@vars, $argc, $k, $use, $limit, $count);
    my($line);
    my($maxline) = 70;

    $out = $_[0];
    $use = $_[1];

    compress_use("$use");
    @vars = @{$usearr{$use}};
    $argc = $#vars + 1;

    $useprint{$use} = $argc;
	
    ($argc <= 0) && return;

    $start = "USE ";
    $only  = ", ONLY : ";
    $nl    = "\n";
    $cont  = " " x 12 . "&         ";
    $maxlen = 9;

    $line = $start . buf_var("$use", $maxlen, 0) . "$only";

#    if ($use eq "YOMGLOBS") {
#	print STDERR "$use = (\n";
#	for ($k=0; $k<$argc; $k++) {
#	    print STDERR "\t$k = '$vars[$k]'\n";
#	}
#	print STDERR ")\n";
#    }
	
    $limit = 4; $count = 1;
    for ($k=0; $k<$argc; $k++) {
	my($tmp) = buf_var("$vars[$k]", $maxlen, ($k == $argc-1));
	if (length($line) + length($tmp) > $maxline) {
	    print $out "$line";
	    $line = "&" . $nl . $cont . $tmp;
	    if ($k < $argc-1) { $line .= ","; }
	    $count = 0;
	    next;
	}
	else {
	    $line .= $tmp;
	    if ($count == $limit && $k < $argc-1) {
		print $out "$line,";
		$line = "&" . $nl . $cont;
		$count = 0;
		next;
	    }
	    else {
		if ($k < $argc-1) { $line .= ","; }
		else     { 
		    print $out "$line"; 
		    $line = "$nl";
		}
	    }
	}
	$count++;
    }

    if ($line eq "$nl") { print $out "$line"; }
    elsif ($line ne "") { print $out "$line$nl"; }
}


sub buf_var {
    my($var, $maxlen, $lastvar) = @_;
    my($len) = length($var);
    my($buf) = "$var";
    if (!$lastvar && $len < $maxlen) {
	my($spaces) = " " x ($maxlen - $len);
	$buf .= "$spaces";
    }
    return $buf;
}


sub remove_var {
    my($use, $name) = @_;
    my(@vars) = @{$usearr{$use}};
    for (@vars) {
	if ($_ eq "$name") { $_ = ""; }
    }
    @{$usearr{$use}} = @vars;
}


sub add_vars {
    my($use, @name) = @_;
    if (!defined($useprint{$use})) {
	$useprint{$use} = -1;
	$useorder[$usecnt++] = $use;
    }
    my(@vars) = @{$usearr{$use}};
    my($this);
    foreach $this (@name) {
#        if ($this eq "MDB_kset_AT_index") { print STDERR "<$this>\n"; }
	my($found) = 0;
	for (@vars) {
	    if ($_ eq $this) {
		$found = 1;
		last;
	    }
	}
	if (!$found) { push(@vars, $this); }
    }
    @{$usearr{$use}} = @vars;
}

