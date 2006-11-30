#!/usr/local/bin/perl5 -w
#
# A program to create a skeleton of ecma2odb translator
#
# Author: Sami Saarinen, ECMWF, March'99
#

#$cmdname=$0;

if ( @ARGV > 0 ) {
    while ($_ = $ARGV[0], /^-/) { 
	shift; 
	last if /^--$/;
    }
}

#$blank = " " x 6;
#$cont = "\n" . " " x 5 . "&" . " " x 10;

$cont = "&\n" . " " x 4;

$dir = "/cc/rd/ifs/module";
$destdir_yomdb    = "/cc/rd/ifs/module";
#$destdir_yomdbaux = "/cc/rd/odb/module";
$destdir_yomdbaux = "/cc/rd/ifs/module";
$destdir_rest     = "/cc/rd/odb/cma2odb";

@files = qw(parcma yomcma yomcmddr yomcmhdr yomcmbdy yomnmev yomcoctp);

@keyorder = ();
$keycnt = 0;

%names = ();

$level = "(undefined)";

$nalias = 0;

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

	$key = "NCMIFC1zzz";
	$cma{$key} = "update";
	$dim{$key} = "";
	$label{$key} = "ROBODY";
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

    for (@in) {
	if (/^\s*!\s*ODB\s+/) {
	    if (/^\s*!\s*ODB\s+LINK\s+(\w+)\s+TO\s+(\w+)/i) {
		$key = "MLNK_" . lc($1) . "2" . lc($2);
		$mapsto{$key} = "LINK(" . lc($2). ")\@$1";
		$cma{$key}   = "LINK";
		$dim{$key}   = "(2)";
		$label{$key} = "LINK";
		$ref{$key}   = 0;
		$keyorder[$keycnt++] = $key;
	    }
 	    elsif (/^\s*!\s*ODB\s+(\w+):(\w+)\@(\w+)\s+AS\s+(\w+)/i) {
		$key = "MDB_" . lc($2) . "_AT_" . lc($3);
		$mapsto{$key} = "$1:$2\@$3";
		$cma{$key}   = "GENERATED";
		$dim{$key}   = "";
		$label{$key} = $4;
		$ref{$key}   = 0;
		$keyorder[$keycnt++] = $key;
	    }
	    elsif (/^\s*!\s*ODB\s+LEVEL\s+(\w+)/i) {
		$level = "$1";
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
#-- Create "$destdir_yomdb/yomdb_new.F90" and "$destdir_yomdbaux/yomdbaux_new.F90"
#

$create_yomdb=1;

if ($create_yomdb) {
    $outfile = $destdir_yomdbaux . "/yomdbaux_new.F90";
    print STDERR "Writing $outfile ...\n";
    open(OUT,">$outfile") || die("Can't open output file '$outfile'");
    print OUT "MODULE YOMDBAUX\n";
    print OUT "! Auxiliary and internal stuff for database hiding layer\n";
    print OUT "#include \"tsmbkind.h\"\n\n";
    print OUT "USE YOMDB, ONLY : MDIDB\n";
    print OUT "IMPLICIT NONE\n";
    print OUT "SAVE\n";
    print OUT "PUBLIC\n";
    print OUT "INTEGER_M, PRIVATE :: i\n";
    print OUT "INTEGER_M, PARAMETER :: JPMAXSIMVIEWS = 16\n";
    print OUT "!***  Observational array lengths\n";
    foreach $key (keys %names) {
#    foreach $key (sort keys %names) {
        next if ($key eq "LENGTH" || $key =~ /^OMIT_/);
	print OUT "INTEGER_M :: NROWS_$key = 0\n";
	print OUT "INTEGER_M :: NCOLS_$key = 0\n";
    }
    print OUT "INTEGER_M :: NROWS_MOBSU = 0\n";
    print OUT "INTEGER_M :: NCOLS_MOBSU = 0\n";
    print OUT "INTEGER_M :: NROWS_ROBSU = 0\n";
    print OUT "INTEGER_M :: NCOLS_ROBSU = 0\n";
    print OUT "INTEGER_M :: NROWS_ROBDDR = 0\n";
    print OUT "INTEGER_M :: NCOLS_ROBDDR = 0\n";

    print OUT "!***  For caching\n";
    print OUT "INTEGER_M :: MCURPO = 0      ! Current offset to ROBHDR/MOBHDR\n";
    print OUT "INTEGER_M, ALLOCATABLE :: MCACHE(:) ! Prefetched set numbers for each set\n";
    print OUT "INTEGER_M :: NCACHELEN = 0   ! Will be set to NMXLEN by default\n";
    print OUT "INTEGER_M :: NCACHESET = 1   ! How many ROBHDR/MOBHDR sets are cached in >= 1\n";
   
    print OUT "!*** Disable UNMAPDB-function\n";
    print OUT "LOGICAL :: LUNMAPDB_DO = .TRUE.\n";

    print OUT "!*** Non-IFS/ARPEGE related dynamic MDB-pointers\n";

    print OUT "!*** PREODB, BUFRBASE and PRESCREEN specific\n";
    print OUT "INTEGER_M, PARAMETER :: JP_MAXDESC = 10\n";
    print OUT "INTEGER_M, PARAMETER :: JP_MAXDUPL = 16\n";

    print OUT "INTEGER_M :: MDB_primesrc_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_creadate_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_creatime_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_creaby_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_moddate_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_modtime_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_modby_AT_desc = MDIDB\n";
    print OUT "INTEGER_M :: MDB_fulldesc_AT_desc(JP_MAXDESC) = (/(MDIDB, i=1,JP_MAXDESC)/)\n";

    print OUT "INTEGER_M :: MLNK_desc2hdr(2) = (/(MDIDB, i=1,2)/)\n";
    print OUT "INTEGER_M :: MLNK_hdr2bufr(2) = (/(MDIDB, i=1,2)/)\n";

    print OUT "INTEGER_M :: MDB_source_AT_hdr   = MDIDB\n";
    print OUT "INTEGER_M :: MDB_rdbtype_AT_hdr  = MDIDB\n";
    print OUT "INTEGER_M :: MDB_subtype_AT_hdr  = MDIDB\n";
    print OUT "INTEGER_M :: MDB_bufrtype_AT_hdr = MDIDB\n";
    print OUT "INTEGER_M :: MDB_flag_AT_hdr     = MDIDB\n";
    print OUT "INTEGER_M :: MDB_numlev_AT_hdr   = MDIDB\n";
    print OUT "INTEGER_M :: MDB_duplseqno_AT_hdr(JP_MAXDUPL) = (/(MDIDB, i=1,JP_MAXDUPL)/)\n";

    print OUT "INTEGER_M :: MDB_msg_AT_bufr = MDIDB\n";

    print OUT "INTEGER_M :: MDB_thinbox_AT_hdr  = MDIDB\n";
    print OUT "INTEGER_M :: MDB_msec_AT_hdr     = MDIDB\n";
    print OUT "INTEGER_M :: MDB_satid_AT_hdr    = MDIDB\n";
    print OUT "INTEGER_M :: MDB_orbit_AT_hdr    = MDIDB\n";
    print OUT "INTEGER_M :: MDB_fov_AT_hdr      = MDIDB\n";
    print OUT "INTEGER_M :: MDB_scanline_AT_hdr = MDIDB\n";
    print OUT "INTEGER_M :: MDB_zenith_AT_hdr   = MDIDB\n";
    print OUT "!*** End of PREODB, BUFRBASE and PRESCREEN specific\n";
    print OUT "END MODULE YOMDBAUX\n";
    close(OUT);

#----

    $outfile = $destdir_yomdb . "/yomdb_new.F90";
    print STDERR "Writing $outfile ...\n";
    open(OUT,">$outfile") || die("Can't open output file '$outfile'");
    print OUT "MODULE YOMDB\n";
    print OUT "#include \"tsmbkind.h\"\n\n";
    print OUT "USE PARCMA, ONLY : JPMXUP\n";
    print OUT "IMPLICIT NONE\n";
    print OUT "SAVE\n";
    print OUT "PUBLIC\n";
    foreach $slave (keys %alias) {
	  $master = $alias{$slave};
	  print OUT "! Table ALIAS $slave IS $master\n";
    }
    print OUT "LOGICAL :: LODB = .TRUE.\n";
    print OUT "CHARACTER(LEN=*), PARAMETER :: CLEVELDB = '$level'\n";
    print OUT "INTEGER_M       , PARAMETER :: MDIDB = 2147483647\n";
    print OUT "INTEGER_M       , PARAMETER :: JPMAXTSLDB = 25\n";
    print OUT "INTEGER_M, PRIVATE :: i\n";
    print OUT "!***  Observational arrays\n";
    foreach $key (keys %names) {
#    foreach $key (sort keys %names) {
        next if ($key eq "LENGTH" || $key =~ /^OMIT_/);
	$datatype = "REAL_B   ";
	if ($key =~ /^[M-N]/) { $datatype = "INTEGER_M"; }
	if ($key eq "SATHDR") {
		print OUT "$datatype, ALLOCATABLE, TARGET :: $key(:,:)\n";
	}
	elsif ($key eq "SATSLEV" || $key eq "SATPRED") {
		print OUT "$datatype, POINTER :: $key(:,:)\n";
	}
	else {
		print OUT "$datatype, ALLOCATABLE :: $key(:,:)\n";
	}
    }
    print OUT "!***  For OBS-setup retrievals OBS_BOXES, OBATABS, MKGLOBSTAB, SUOBAREA, ECSET, SMTOV\n";
    print OUT "INTEGER_M, ALLOCATABLE :: MOBSU(:,:)\n";
    print OUT "REAL_B,    ALLOCATABLE :: ROBSU(:,:)\n";
    print OUT "!***  Link between header & body\n";
    print OUT "INTEGER_M, ALLOCATABLE :: MLNKH2B(:)\n";
    print OUT "!***  Link between header & satellite multilevel data\n";
    print OUT "INTEGER_M, ALLOCATABLE :: MLNKH2SAT(:)\n";
    print OUT "!***  DDRs\n";
    print OUT "REAL_B, ALLOCATABLE :: ROBDDR(:,:)\n";
    print OUT "!***  Database handles\n";
    print OUT "INTEGER_M,PARAMETER :: JPMAXSIMDB = 5   ! Max. no. of simultaneously opened DBs\n";
    print OUT "INTEGER_M           :: NUMSIMDB  =  0   ! No. of presently opened DBs\n";
    print OUT "INTEGER_M :: NHANDLEDB(JPMAXSIMDB) = (/( 0, i=1,JPMAXSIMDB)/)\n";
    print OUT "INTEGER_M :: NPOOLSDB(JPMAXSIMDB)  = (/( 0, i=1,JPMAXSIMDB)/)\n";
    print OUT "INTEGER_M :: NACTIVEDB = 0 ! Index to NHANDLEDB() for active DB\n";
    print OUT "CHARACTER(LEN= 20) :: COPENDB(JPMAXSIMDB)   = (/(' ', i=1,JPMAXSIMDB)/)\n";
    print OUT "CHARACTER(LEN= 20) :: CSTATUSDB(JPMAXSIMDB) = (/(' ', i=1,JPMAXSIMDB)/)\n";
    print OUT "CHARACTER(LEN= 20) :: CACTIVEDB   = ' ' ! Say 'BUFRBASE', 'ECMA' or 'CCMA'\n";
    print OUT "!***  Miscellaneous\n";
    print OUT "CHARACTER(LEN=128) :: CACTIVERETR = ' ' ! Active retrieval name\n";
    print OUT "LOGICAL :: L_DEBUG   = .FALSE.\n";
    print OUT "LOGICAL :: L_SWAPOUT = .FALSE.\n";
    print OUT "LOGICAL :: L_CANARI  = .FALSE.\n";
    print OUT "LOGICAL :: L_DEGREES = .FALSE.\n";
#    print OUT "INTEGER_M,          ALLOCATABLE :: MVARDB(:)\n";
#    print OUT "CHARACTER(LEN=128), ALLOCATABLE :: CVARDB(:)\n";
    
    print OUT "!*** Dynamic MDB-pointers\n";

    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
        next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		 $key eq "NCMNRESECR" || 
		 $key eq "NCMIFC1zzz");
	$mdbkey = $key;
	$mdbkey =~ s/^NCM/MDB/;
        $mdbkey =~ s/_\b//;
	if ($dim{$key} eq "") {
	    printf(OUT "INTEGER_M :: %10s = MDIDB ! %s\n", 
		   $mdbkey, $mapsto{$key});
	}
	else {
	    $tmp = $dim{$key};
	    $tmp =~ s/.*\(([^)]*)\)/$1/;
	    printf(OUT "INTEGER_M :: %10s%s = (/(MDIDB, i=1,%s)/) ! %s\n", 
		   $mdbkey, $dim{$key}, $tmp, $mapsto{$key});
	}
    }
    print OUT "END MODULE YOMDB\n";
    close(OUT);
}

#
#-- Create "$destdir_rest/mapdb_new.F90"
#

$create_mapdb=1;

if ($create_mapdb) {
    $outfile = $destdir_rest . "/mapdb_new.F90";
    print STDERR "Writing $outfile ...\n";
    open(OUT,">$outfile") || die "Can't open output file '$outfile'";
    print OUT "SUBROUTINE MAPDB(CDNAME, KOLIDX)\n";
    print OUT "!*** Map dynamic MDB-pointers\n";
    print OUT "#include \"tsmbkind.h\"\n\n";
    print OUT "USE YOMDB\n";
    print OUT "USE YOMDBAUX\n";
    print OUT "USE YOMCMHDR\n";
    print OUT "USE YOMCMBDY\n";
    print OUT "IMPLICIT NONE\n";
    print OUT "CHARACTER(LEN=*),INTENT(IN) :: CDNAME\n";
    print OUT "INTEGER_M       ,INTENT(IN) :: KOLIDX\n";
    print OUT "CHARACTER(LEN=64) CLMAPVAR\n";
    print OUT "INTEGER_M :: IDX, IDXNCM\n";
    print OUT "LOGICAL LLUNDEF, LLDBG\n";
    print OUT "CLMAPVAR = ' '\n";
    print OUT "IDX = MDIDB\n";
    print OUT "IDXNCM = MDIDB\n";
    print OUT "LLUNDEF = .FALSE.\n";
    print OUT "LLDBG = L_DEBUG\n";
    print OUT "SELECT CASE (CDNAME)\n";
    my(%cases) = ();
    my(%array) = ();

    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
        next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		 $key eq "NCMNRESECR" || 
		 $key eq "NCMIFC1zzz");
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*:(.*)/$1/;
        $tmp = lc($tmp);
        if ($tmp =~ /\[/) {
	    $tmp =~ s/\[.*\]//;
	    push(@{$array{$tmp}}, $mdbkey);
        }
        else {
	    push(@{$cases{$tmp}}, $mdbkey);
	}
    }


    foreach $key (sort keys %cases) {
        if (!($key =~ /^link\(/)) {
	  $tmp = $key;
          if ($nalias > 0) {
	    foreach $slave (keys %alias) {
	      if ($tmp =~ /\@$slave/) {
		$master = $alias{$slave};
		$tmp =~ s/\@$slave/\@$master/;
		last;
	      }
            }
          }
	  printf(OUT "CASE ('%s')\n",$tmp);
	  for (@{$cases{$key}}) {
		printf(OUT "  %s = KOLIDX\n",$_);
		printf(OUT "  IF (LLDBG) THEN\n");
		s/^MDB//;
		printf(OUT "    CLMAPVAR='%s'\n",$_);
		if (/^REV2$/) {
		  printf(OUT "    IDXNCM = 2\n");
		}
		elsif (/^DEV2$/) {
		  printf(OUT "    IDXNCM = 1\n");
		}
		elsif (/^INS$/) {
		  printf(OUT "    IDXNCM = 1\n");
		}
		elsif (!(/^_/)) {
		  printf(OUT "    IDXNCM = NCM%s\n",$_);
		}
		printf(OUT "  ENDIF\n");
	  }
	}
	else {
	  $tmp = $key;
	  $tmp =~ s/^link\(/LINKOFFSET\(/;
	  printf(OUT "CASE ('%s')\n",$tmp);
	  for (@{$cases{$key}}) {
		printf(OUT "  %s(1) = KOLIDX\n",$_);
		s/^MDB//;
		printf(OUT "  IF (LLDBG) CLMAPVAR='%s(1)'\n",$_);
	  }
	  $tmp = $key;
	  $tmp =~ s/^link\(/LINKLEN\(/;
	  printf(OUT "CASE ('%s')\n",$tmp);
	  for (@{$cases{$key}}) {
		printf(OUT "  %s(2) = KOLIDX\n",$_);
		s/^MDB//;
		printf(OUT "  IF (LLDBG) CLMAPVAR='%s(2)'\n",$_);
	  }
	}
    }

    print OUT "!-- PREODB, BUFRBASE and PRESCREEN specific\n";
    foreach $key ( qw(primesrc creadate creatime creaby moddate modtime modby) ) {
      print OUT "CASE ('$key\@desc')\n";
      print OUT "  MDB_${key}_AT_desc = KOLIDX\n";
      print OUT "  IF (LLDBG) CLMAPVAR = '_${key}_AT_desc'\n";
    }

    foreach $key ( qw(source rdbtype subtype bufrtype flag numlev) ) {
      print OUT "CASE ('$key\@hdr')\n";
      print OUT "  MDB_${key}_AT_hdr = KOLIDX\n";
      print OUT "  IF (LLDBG) CLMAPVAR = '_${key}_AT_hdr'\n";
    }

    foreach $key ( qw(msg) ) {
      print OUT "CASE ('$key\@bufr')\n";
      print OUT "  MDB_${key}_AT_bufr = KOLIDX\n";
      print OUT "  IF (LLDBG) CLMAPVAR = '_${key}_AT_bufr'\n";
    }

    print OUT "CASE ('LINKOFFSET(hdr)\@desc')\n";
    print OUT "  MLNK_desc2hdr(1) = KOLIDX\n";
    print OUT "  IF (LLDBG) CLMAPVAR='MLNK_desc2hdr(1)'\n";
    print OUT "CASE ('LINKLEN(hdr)\@desc')\n";
    print OUT "  MLNK_desc2hdr(2) = KOLIDX\n";
    print OUT "  IF (LLDBG) CLMAPVAR='MLNK_desc2hdr(2)'\n";

    print OUT "CASE ('LINKOFFSET(bufr)\@hdr')\n";
    print OUT "  MLNK_hdr2bufr(1) = KOLIDX\n";
    print OUT "  IF (LLDBG) CLMAPVAR='MLNK_hdr2bufr(1)'\n";
    print OUT "CASE ('LINKLEN(bufr)\@hdr')\n";
    print OUT "  MLNK_hdr2bufr(2) = KOLIDX\n";
    print OUT "  IF (LLDBG) CLMAPVAR='MLNK_hdr2bufr(2)'\n";

    foreach $key ( qw(thinbox msec satid orbit fov scanline zenith) ) {
      print OUT "CASE ('$key\@hdr')\n";
      print OUT "  MDB_${key}_AT_hdr = KOLIDX\n";
      print OUT "  IF (LLDBG) CLMAPVAR = '_${key}_AT_hdr'\n";
    }

#    foreach $key ( qw(brtemp) ) {
#      print OUT "CASE ('$key\@body')\n";
#      print OUT "  MDB_${key}_AT_body = KOLIDX\n";
#      print OUT "  IF (LLDBG) CLMAPVAR = '_${key}_AT_body'\n";
#    }
    print OUT "!-- End of PREODB, BUFRBASE and PRESCREEN specific\n";

    print OUT "CASE DEFAULT\n";
    print OUT "  LLUNDEF = .TRUE.\n";
    print OUT "END SELECT\n";

    print OUT "IF (LLUNDEF) THEN\n";
    print OUT "  CALL MAPDIM1DB(CDNAME,IDX)\n";
#    print OUT "  write(0,*) '\"'//trim(CDNAME)//'\" : IDX=',IDX\n";
    print OUT "  SELECT CASE (CDNAME)\n";
    foreach $key (sort keys %array) {
	$tmp = $key;
        if ($nalias > 0) {
	    foreach $slave (keys %alias) {
	      if ($tmp =~ /\@$slave/) {
		$master = $alias{$slave};
		$tmp =~ s/\@$slave/\@$master/;
		last;
	      }
          }
        }
        printf(OUT "  CASE ('%s')\n",$tmp);
#	printf(OUT "    LLUNDEF = .FALSE.\n");
        for (@{$array{$key}}) {
	    printf(OUT "    %s(IDX) = KOLIDX\n",$_);
	    printf(OUT "    IF (LLDBG) THEN\n");
	    s/^MDB//;
	    printf(OUT "      WRITE(CLMAPVAR,'(A,I3,A)') '%s(',IDX,')'\n",$_);
	    printf(OUT "      IDXNCM = NCM%s(IDX)\n",$_);
	    printf(OUT "    ENDIF\n");
	}
    }

    print OUT "!-- PREODB, BUFRBASE and PRESCREEN specific\n";
    print OUT "  CASE ('fulldesc\@desc')\n";
    print OUT "    MDB_fulldesc_AT_desc(IDX) = KOLIDX\n";
    print OUT "    IF (LLDBG) THEN\n";
    print OUT "      WRITE(CLMAPVAR,'(A,I3,A)') '_fulldesc_AT_desc(',IDX,')'\n";
    print OUT "    ENDIF\n";
    print OUT "  CASE ('duplseqno\@hdr')\n";
    print OUT "    MDB_duplseqno_AT_hdr(IDX) = KOLIDX\n";
    print OUT "    IF (LLDBG) THEN\n";
    print OUT "      WRITE(CLMAPVAR,'(A,I3,A)') '_duplseqno_AT_hdr(',IDX,')'\n";
    print OUT "    ENDIF\n";
    print OUT "!-- End of PREODB, BUFRBASE and PRESCREEN specific\n";

    print OUT "  CASE DEFAULT\n";
    print OUT "    write(0,*) '*** MAPDB: Unrecognized \"'//trim(CDNAME)//'\"'\n";
    print OUT "  END SELECT\n";
    print OUT "ENDIF\n";
    print OUT "IF (LLDBG) THEN\n";
    print OUT "  write(0,*)$cont";
    print OUT "'=== MAPDB: '//trim(CDNAME)//' => MDB'//$cont";
    print OUT "trim(CLMAPVAR)//' = ',KOLIDX,$cont";
    print OUT "' ; NCM'//trim(CLMAPVAR)//' = ',IDXNCM\n";
    print OUT "ENDIF\n";
    print OUT "END SUBROUTINE MAPDB\n";
    close(OUT);
}

#
#-- Create "$destdir_rest/unmapdb_new.F90"
#

$create_unmapdb=1;

if ($create_unmapdb) {
    $outfile = $destdir_rest . "/unmapdb_new.F90";
    print STDERR "Writing $outfile ...\n";
    open(OUT,">$outfile") || die "Can't open output file '$outfile'";
    print OUT "SUBROUTINE UNMAPDB()\n";
    print OUT "!*** Unmap dynamic MDB-pointers\n";
    print OUT "#include \"tsmbkind.h\"\n\n";
    print OUT "USE YOMDB\n";
    print OUT "USE YOMDBAUX\n";
    print OUT "IMPLICIT NONE\n";
    print OUT "IF (.not.LUNMAPDB_DO) RETURN\n";
    my(%cases) = ();
    my(%array) = ();
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
        next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		 $key eq "NCMNRESECR" || 
		 $key eq "NCMIFC1zzz");
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*:(.*)/$1/;
        $tmp = lc($tmp);
        if ($tmp =~ /\[/) {
	    $tmp =~ s/\[.*\]//;
	    push(@{$array{$tmp}}, $mdbkey);
        }
        else {
	    push(@{$cases{$tmp}}, $mdbkey);
	}
    }

    foreach $key (sort keys %cases) {
        if (!($key =~ /^link\(/)) {
	  for (@{$cases{$key}}) {
		printf(OUT "%s = MDIDB\n",$_);
	  }
	}
	else {
	  $tmp = $key;
	  $tmp =~ s/^link\(/LINKOFFSET\(/;
	  for (@{$cases{$key}}) {
		printf(OUT "%s(:) = MDIDB\n",$_);
	  }
	}
    }

    foreach $key (sort keys %array) {
        for (@{$array{$key}}) {
	    printf(OUT "%s(:) = MDIDB\n",$_);
	}
    }
    print OUT "END SUBROUTINE UNMAPDB\n";
    close(OUT);
}


#
#-- Create "$destdir_rest/ecma2odb_new.F90"
#

$jphdr = 6;
%nchdr = (
      "satob" => "0*IMULT + NSATOB", # Any satob (88, 90)
      "rtovs" => "NGTHR1*IMULT + NSATEM${cont}.or.ITYPE == NGTHR2*IMULT + NSATEM",   # 211 & 212
      "atovs" => "NGTHRB*IMULT + NSATEM",  # 210
#      "scatt" => "NSCAT2*IMULT + NSCATT", # 122
      "scatt" => "0*IMULT + NSCATT", # independent of scat codetype
      "ssmi" => "NSSMI*IMULT + NSATEM",
);

%nclnk = (
      "satob" => [],
      "rtovs" => ["body", "slev", "mlev", "pred"],
#-      "rtovs" => ["body", "mlev"],
      "atovs" => ["pred"],
#      "atovs" => ["body", "pred"],
#-      "atovs" => [],  ??? where was the body ??? answer: body is empty after biascorr=>body
      "scatt" => ["body"],
      "ssmi" => ["body", "slev", "mlev"],
#-      "ssmi" => ["body", "mlev"],
);	

$jpslev = 3;
%ncslev = (
      "rtovs_slev" => "NGTHR1*IMULT + NSATEM${cont}.or.ITYPE == NGTHR2*IMULT + NSATEM",   # 211 & 212
      "ssmi_slev" => "NSSMI*IMULT + NSATEM",
);
%ofslev = (
      "rtovs_slev" => "NCM11DS",
      "ssmi_slev" => "NCM11DSS",
);

$jpmlev = 3;
%ncmlev = (
      "rtovs_mlev" => "NGTHR1*IMULT + NSATEM${cont}.or.ITYPE == NGTHR2*IMULT + NSATEM",   # 211 & 212
      "ssmi_mlev" => "NSSMI*IMULT + NSATEM",
);
%ncmlevlen = (
      "rtovs_mlev" => "NO1DVLV,${cont}NO1DVLV",   # 211 & 212
      "ssmi_mlev" => "NO1DVLVS",
);
%ofmlev = (
      "rtovs_mlev" => "NCM11DL",
      "ssmi_mlev" => "NCM11DLS",
);

$jpred = 3;
%ncpred = (
      "rtovs_pred" => "NGTHR1*IMULT + NSATEM${cont}.or.ITYPE == NGTHR2*IMULT + NSATEM",   # 211 & 212
      "atovs_pred" => "NGTHRB*IMULT + NSATEM",  # 210
);

$jpbody = 4;
%ncbody = (
      "rtovs_body" => "NGTHR1*IMULT + NSATEM${cont}.or.ITYPE == NGTHR2*IMULT + NSATEM",   # 211 & 212
#      "atovs_body" => "NGTHRB*IMULT + NSATEM",  # 210
      "ssmi_body" => "NSSMI*IMULT + NSATEM",
#      "scatt_body" => "NSCAT2*IMULT + NSCATT", # 122
      "scatt_body" => "0*IMULT + NSCATT", # independent of scat codetype
);

$create_ecma2odb=1;

if ($create_ecma2odb) {
    $outfile = $destdir_rest . "/ecma2odb_new.F90";
    print STDERR "Writing $outfile ...\n";
    open(OUT,">$outfile") || die "Can't open output file '$outfile'";
    print OUT "!define DEBUG 1\n";
    print OUT "#ifdef DEBUG\n";
    print OUT "#define OBSAR(x) array_bounds_db(POBSAR,KSIZE,x,__FILE__,__LINE__)\n";
    print OUT "#else\n";
    print OUT "#define OBSAR POBSAR\n";
    print OUT "#endif\n";
    print OUT "SUBROUTINE ECMA2ODB(KPOOLNO,POBSAR,KSIZE)\n";
    print OUT "#include \"tsmbkind.h\"\n\n";
    print OUT "USE YOMDB\n";
    print OUT "USE YOMCMDDR, ONLY : NLENCD1, NLENCD2\n";
    print OUT "USE YOMVNMB , ONLY : NVNUMB\n";
    print OUT "USE YOMNUMC\n";
    print OUT "USE YOMCMHDR\n";
    print OUT "USE YOMCMBDY\n";
    print OUT "USE YOMCMA\n";
    print OUT "USE YOMCOCTP\n";
    print OUT "USE YOMCMA, ONLY : NMXUPD\n";
    print OUT "IMPLICIT NONE\n";
    print OUT "INTEGER_M, INTENT(IN)  :: KPOOLNO, KSIZE\n";
    print OUT "REAL_B,    INTENT(IN)  :: POBSAR(KSIZE)\n";
    print OUT "INTEGER_M, PARAMETER   :: JPHDR  = $jphdr\n";
    print OUT "INTEGER_M :: ICDTHDR(JPHDR)\n";
    print OUT "INTEGER_M, PARAMETER   :: JPSLEV = $jpslev\n";
    print OUT "INTEGER_M :: ICDTSLEV(JPSLEV)\n";
    print OUT "INTEGER_M, PARAMETER   :: JPMLEV = $jpmlev\n";
    print OUT "INTEGER_M :: ICDTMLEV(JPMLEV)\n";
    print OUT "INTEGER_M :: ICNTLEN(JPMLEV)\n";
    print OUT "INTEGER_M, PARAMETER   :: JPRED  = $jpred\n";
    print OUT "INTEGER_M :: ICDTPRED(JPRED)\n";
    print OUT "INTEGER_M, PARAMETER   :: JPBODY = $jpbody\n";
    print OUT "INTEGER_M :: ICDTBODY(JPBODY)\n";
    print OUT "INTEGER_M, ALLOCATABLE :: IPTR(:), ILEV(:)\n";
    print OUT "INTEGER_M, ALLOCATABLE :: IOBSTYPE(:), ICODETYPE(:)\n";
    print OUT "INTEGER_M, ALLOCATABLE :: ICOUNT(:), ITYPOB(:)\n";
    print OUT "INTEGER_M, ALLOCATABLE :: IDATOB(:), ITIMOB(:)\n";
    print OUT "INTEGER_M :: I, J, JLEV, JUP, JS, ITYPE, IADDR, IOFF\n";
    print OUT "INTEGER_M :: IRLEN, IHLEN, IBLEN, IREP, ILEN, IVARNO\n";
    print OUT "INTEGER_M :: IMINCDT, IMAXCDT, IMULT, IOBT, ICDT, INSAT\n";
    print OUT "INTEGER_M :: INFO(3)\n";
    print OUT "INTEGER_M :: ICMRLN, ICMFHL, ICMRBLN, ICMFBL, IUPD\n";
    print OUT "!INTEGER_M :: IHH, IMM, ISS\n";
    print OUT "CHARACTER(LEN=8) :: CLSTATID\n";
    print OUT "REAL_B :: RAD2DEG, ZARG, ZU, ZV, ZFORCE, ZDIR\n";
    print OUT "LOGICAL :: LLSATOB, LLSCATT, LLDBRET\n";
    print OUT "#ifdef DEBUG\n";
    print OUT "REAL_B, external :: array_bounds_db\n";
    print OUT "#endif\n";
    print OUT "! RAD2DEG(ZARG) = 57.295779513082323_JPRB * ZARG\n";
    print OUT "  RAD2DEG(ZARG) = RDEGREE * ZARG\n";
#    print OUT "#include \"stmfun.h\"\n";

#***
    print OUT "\n!-- Prepare --\n";
    print OUT "ICMRLN = NCMRLN\n";
    print OUT "INFO(:) = 0\n\n";
    print OUT "IMINCDT = 0\n";
    print OUT "IMULT = LOG10(REAL(MAX(1,2**NCDTOC - 1),JPRB)) + 1\n";
    print OUT "IMULT = 10**IMULT\n";
    print OUT "IMAXCDT = IMULT * 100\n";
    print OUT "IMULT = 100\n";

    print OUT "ICDTHDR(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %nchdr) {
	$tmp = $nchdr{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jphdr-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

    print OUT "ICDTSLEV(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %ncslev) {
	$tmp = $ncslev{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jpslev-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

    print OUT "ICDTMLEV(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %ncmlev) {
	$tmp = $ncmlev{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jpmlev-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

    print OUT "ICNTLEN(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %ncmlevlen) {
	$tmp = $ncmlevlen{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jpmlev-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

    print OUT "ICDTPRED(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %ncpred) {
	$tmp = $ncpred{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jpred-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

    print OUT "ICDTBODY(:) = (/${cont}";
    $comma=","; $j = 0;
    foreach $key (sort keys %ncbody) {
	$tmp = $ncbody{$key};
	$tmp =~ s/$cont\.or\.ITYPE == /,$cont/;
       $j++; if ($j == $jpbody-1) { $comma=""; }
       print OUT "$tmp$comma$cont";
    }
    print OUT "/)\n\n";

#***
    print OUT "IREP = 0\n";
    print OUT "IOFF = 0\n";
    print OUT "DO WHILE (IOFF < KSIZE)\n";
    print OUT "  IREP  = IREP + 1\n";
    print OUT "  IRLEN = OBSAR(IOFF+ICMRLN)\n";
    print OUT "  IOFF  = IOFF + IRLEN\n";
    print OUT "ENDDO\n";

#***
    print OUT "\n!-- Allocate --\n";
    print OUT "ALLOCATE(IPTR(IREP))\n";
    print OUT "ALLOCATE(ILEV(IREP))\n";
    print OUT "ALLOCATE(IOBSTYPE(IREP))\n";
    print OUT "ALLOCATE(ICODETYPE(IREP))\n";
    print OUT "ALLOCATE(IDATOB(IREP))\n";
    print OUT "ALLOCATE(ITIMOB(IREP))\n";
    print OUT "ALLOCATE(ITYPOB(IREP))\n";

#***
    print OUT "\n!-- Setup ROBSAR pointers --\n";
    print OUT "IOFF = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IPTR(J) = IOFF\n";
    print OUT "  IRLEN = OBSAR(IOFF+ICMRLN)\n";
    print OUT "  IOFF  = IOFF + IRLEN\n";
    print OUT "ENDDO\n";

#***
    print OUT "\n!-- Cross-check dates & create IDATOB/ITIMOB-arrays --\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  IDATOB(J) = OBSAR(IOFF+NCMDAT)\n";
    print OUT "  ITIMOB(J) = OBSAR(IOFF+NCMETM)\n";
    print OUT "ENDDO\n\n";
    print OUT "!DO J=1,IREP\n";
    print OUT "!  IF (MOD(ITIMOB(J),100) == 60) THEN\n";
    print OUT "!    ISS = 00\n";
    print OUT "!    IMM = MOD(ITIMOB(J)/100,100) + 1\n";
    print OUT "!    IHH = ITIMOB(J)/10000\n";
    print OUT "!    IF (IMM == 60) THEN\n";
    print OUT "!      IMM = 00\n";
    print OUT "!      IHH = IHH + 1\n";
    print OUT "!    ENDIF\n";
    print OUT "!    ITIMOB(J) = IHH*10000 + IMM*100 + ISS\n";
    print OUT "!  ENDIF\n";
    print OUT "!ENDDO\n";

#***
#    print OUT "\n!-- Create timeslots --\n";
#    print OUT "CALL TSLOTDB(IREP, IDATOB, ITIMOB, ITSLOT, KANDAT, KANTIM, KNUMTSL, KTSL)\n";

#***
    print OUT "\n!-- Handle obscode counts --\n";

    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  ITYPE = OBSAR(IOFF+NCMOTP)\n";
    print OUT "  IOBSTYPE(J) = ITYPE\n";
    print OUT "  ITYPE = OBSAR(IOFF+NCMOCH)\n";
    print OUT "  ITYPE = IBITS(ITYPE,NCDTBP,NCDTOC)\n";
    print OUT "  ICODETYPE(J) = ITYPE\n";
    print OUT "  ITYPE = ICODETYPE(J) * IMULT + IOBSTYPE(J)\n";
    print OUT "  ITYPOB(J) = ITYPE\n";
    print OUT "  ILEV(J) = OBSAR(IOFF+NCMNLV)\n";
    print OUT "ENDDO\n";

    print OUT "\nALLOCATE(ICOUNT(IMINCDT:IMAXCDT))\n";
    print OUT "ICOUNT(:) = 0\n\n";

#***
    print OUT "\n!-- Header: Get STATID --\n";
    print OUT "INFO(1) = IREP\n";
    print OUT "INFO(2) = KPOOLNO\n";
    print OUT "CALL GETDB('\@HDR', -1, INFO, 2, LLDBRET)\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  DO JS=1,8\n";
    print OUT "    CLSTATID(JS:JS) = CHAR(INT(OBSAR(IOFF+NCMSID+JS-1)))\n";
    print OUT "  ENDDO\n";
    print OUT "  IADDR = IADDR + 1\n";
    $key = "NCMSID";
    print OUT "  ROBHDR(IADDR,MDBSID)=TRANSFER(CLSTATID,ROBHDR(IADDR,MDBSID)) ! $mapsto{$key}\n";
    print OUT "ENDDO\n";

    print OUT "\n!-- Header: Count satellites --\n";
    print OUT "INSAT = 0\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IADDR = IADDR + 1\n";
    print OUT "  ITYPE = ITYPOB(J)\n";
    $elif = "  IF";
    foreach $key (sort keys %nchdr) {
	if ($key eq "satob") {
	  print OUT "${elif} (IOBSTYPE(J) == NSATOB) THEN\n";
	}
	elsif ($key eq "scatt") {
	  print OUT "${elif} (IOBSTYPE(J) == NSCATT) THEN\n";
    	  print OUT "    ITYPE = IOBSTYPE(J)\n";
	}
	else {
	  $tmp = $nchdr{$key};
	  $tmp =~ s/\.or\.ITYPE /  \.or\. ITYPOB(J) /;
 	  print OUT "${elif} (ITYPOB(J) == $tmp) THEN\n";
	}
	print OUT "    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1\n";
	print OUT "    INSAT = INSAT + 1\n";
        print OUT "    ROBHDR(IADDR,MLNK_hdr2sat(2)) = 1\n";
	$elif = "  ELSE IF";
    }
    print OUT "  ELSE\n";
    print OUT "    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1\n";
    print OUT "  ENDIF\n";
    print OUT "ENDDO\n\n";

    print OUT "IF (L_DEBUG) THEN\n";
    print OUT "  DO J=IMINCDT,IMAXCDT\n";
    print OUT "    IF (ICOUNT(J)>0) THEN\n";
    print OUT "      write(0,*)'Obscode / count :',J,' / ',ICOUNT(J)\n";
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "ENDIF\n";

#***
#    print OUT "\n!-- Index (initial & unsorted) --\n";
#    print OUT "INFO(1) = IREP\n";
#    print OUT "INFO(2) = KPOOLNO\n";
#    print OUT "CALL GETDB('\@INDEX', -1, INFO, 2, LLDBRET)\n";
#    print OUT "IADDR = 0\n";
#    print OUT "DO J=1,IREP\n";
#    print OUT "  IOFF = IPTR(J)\n";
#    print OUT "  IADDR = IADDR + 1\n";
#    print OUT "  MOBHDR(IADDR,MDB_procid_AT_index) = KPOOLNO\n";
#    print OUT "  MOBHDR(IADDR,MDB_kset_AT_index) = 0\n";
#    print OUT "  MOBHDR(IADDR,MDB_tslot_AT_index) = ITSLOT(J)\n";
#    print OUT "  MOBHDR(IADDR,MLNK_index2hdr(2)) = 1\n";
#    print OUT "ENDDO\n";
#    print OUT "CALL PUTDB('\@INDEX', -1, INFO, 2)\n";

#***
    print OUT "\n!-- Header: The rest --\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    print OUT "  IADDR = IADDR + 1\n";
    print OUT "  ROBHDR(IADDR,MLNK_hdr2body(2)) = ILEV(J)\n";
    print OUT "  ROBHDR(IADDR,MLNK_hdr2errstat(2)) = ILEV(J)\n";
    print OUT "  ROBHDR(IADDR,MLNK_hdr2update(2)) = ILEV(J)\n";
    $anemobaro = 0;
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	$xkey = $key;
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz" ||
		$key eq "NCMTLA" ||
		$key eq "NCMTLO" ||
		$key eq "NCMLON" ||
		$key eq "NCMETM" ||
		$key eq "NCMSTD");
	next if ($anemobaro && 
		($key =~ /^NCMHOAN[SDTP]/ || $key =~ /^NCMHOBA[SDTP]/));
	next if ($key =~ /^NCMSID[2-8]?/);
	$tmp = $label{$key};
	next if (!($tmp =~ /[RM]OBHDR/));
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
#--	  print STDERR "<'$key'>\n";
	if ($key =~ /^NCMINS\b/) { 
	  $key = "ICMFHL+1"; 
	  print OUT "  ROBHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$xkey}\n";
	}
	elsif ($key =~ /^NCMREV2\b/) { 
	  $key = "ICMFHL+2"; 
	  print OUT "  ROBHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$xkey}\n";
	}
	elsif ($key eq "NCMLAT") {
	  print OUT "  IF (L_DEGREES) THEN\n";
	  $key = "NCMLAT";
	  print OUT "    ROBHDR(IADDR,MDBLAT) = RAD2DEG(OBSAR(IOFF+NCMLAT)) ! $mapsto{$key}\n";
	  $key = "NCMLON";
	  print OUT "    ROBHDR(IADDR,MDBLON) = RAD2DEG(OBSAR(IOFF+NCMLON)) ! $mapsto{$key}\n";
	  print OUT "  ELSE\n";
	  $key = "NCMLAT";
	  print OUT "    ROBHDR(IADDR,MDBLAT) = OBSAR(IOFF+NCMLAT) ! $mapsto{$key}\n";
	  $key = "NCMLON";
	  print OUT "    ROBHDR(IADDR,MDBLON) = OBSAR(IOFF+NCMLON) ! $mapsto{$key}\n";
	  print OUT "  ENDIF\n";
#	  print OUT "  IF (ABS(OBSAR(IOFF+NCMTLA)) == MDIDB) THEN\n";
#	  print OUT "    ROBHDR(IADDR,MDBTLA) = OBSAR(IOFF+NCMLAT)\n";
#	  print OUT "  ELSE\n";
#	  print OUT "    ROBHDR(IADDR,MDBTLA) = OBSAR(IOFF+NCMTLA)\n";
#	  print OUT "  ENDIF\n";
	  $key = "NCMTLA";
	  print OUT "  ROBHDR(IADDR,MDBTLA) = OBSAR(IOFF+NCMTLA) ! $mapsto{$key}\n";

#	  print OUT "  IF (ABS(OBSAR(IOFF+NCMTLO)) == MDIDB) THEN\n";
#	  print OUT "    ROBHDR(IADDR,MDBTLO) = OBSAR(IOFF+NCMLON)\n";
#	  print OUT "  ELSE\n";
#	  print OUT "    ROBHDR(IADDR,MDBTLO) = OBSAR(IOFF+NCMTLO)\n";
#	  print OUT "  ENDIF\n";
	  $key = "NCMTLO";
	  print OUT "  ROBHDR(IADDR,MDBTLO) = OBSAR(IOFF+NCMTLO) ! $mapsto{$key}\n";
	}	
	elsif ( $key eq "NCMBOX" ) {
	  print OUT "  IF (L_CANARI) THEN\n";
	  $key = "NCMBOX";
	  print OUT "    ROBHDR(IADDR,MDBBOX) = OBSAR(IOFF+NCMBOX) ! $mapsto{$key}\n";
	  $key = "NCMSTD";
	  print OUT "    ROBHDR(IADDR,MDBSTD) = OBSAR(IOFF+NCMSTD) ! $mapsto{$key}\n";
	  print OUT "  ENDIF\n";
	}
	elsif ($key eq "NCMSSIA") {
	  print OUT "  IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN\n";
	  print OUT "    ROBHDR(IADDR,$mdbkey) = OBSAR(IOFF+ICMFHL+$key) ! $mapsto{$key}\n";
	  print OUT "  ENDIF\n";
	}
	elsif ($key eq "NCMDAT") {
	  $key = "NCMDAT";
	  print OUT "  ROBHDR(IADDR,MDBDAT) = IDATOB(J) ! $mapsto{$key}\n";
	  $key = "NCMETM";
	  print OUT "  ROBHDR(IADDR,MDBETM) = ITIMOB(J) ! $mapsto{$key}\n";
	}
	elsif ($key =~ /^NCMHOAN[SDTP]/ || $key =~ /^NCMHOBA[SDTP]/) {
	  print OUT "  IF (IOBSTYPE(J) == NSYNOP) THEN\n";
	  $key = "NCMHOANS";
	  print OUT "    ROBHDR(IADDR,MDBHOANS) = OBSAR(IOFF+ICMFHL+NCMHOANS) ! $mapsto{$key}\n";
	  $key = "NCMHOBAS";
	  print OUT "    ROBHDR(IADDR,MDBHOBAS) = OBSAR(IOFF+ICMFHL+NCMHOBAS) ! $mapsto{$key}\n";
	  print OUT "  ELSE IF (IOBSTYPE(J) == NDRIBU) THEN\n";
	  $key = "NCMHOAND";
	  print OUT "    ROBHDR(IADDR,MDBHOAND) = OBSAR(IOFF+ICMFHL+NCMHOAND) ! $mapsto{$key}\n";
	  $key = "NCMHOBAD";
	  print OUT "    ROBHDR(IADDR,MDBHOBAD) = OBSAR(IOFF+ICMFHL+NCMHOBAD) ! $mapsto{$key}\n";
	  print OUT "  ELSE IF (IOBSTYPE(J) == NTEMP) THEN\n";
	  $key = "NCMHOANT";
	  print OUT "    ROBHDR(IADDR,MDBHOANT) = OBSAR(IOFF+ICMFHL+NCMHOANT) ! $mapsto{$key}\n";
	  $key = "NCMHOBAT";
	  print OUT "    ROBHDR(IADDR,MDBHOBAT) = OBSAR(IOFF+ICMFHL+NCMHOBAT) ! $mapsto{$key}\n";
	  print OUT "  ELSE IF (IOBSTYPE(J) == NPILOT) THEN\n";
	  $key = "NCMHOANP";
	  print OUT "    ROBHDR(IADDR,MDBHOANP) = OBSAR(IOFF+ICMFHL+NCMHOANP) ! $mapsto{$key}\n";
	  $key = "NCMHOBAP";
	  print OUT "    ROBHDR(IADDR,MDBHOBAP) = OBSAR(IOFF+ICMFHL+NCMHOBAP) ! $mapsto{$key}\n";
	  print OUT "  ENDIF\n";
	  $anemobaro = 1;
	}
	else {
	  print OUT "  ROBHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	}
    }
    print OUT "ENDDO\n";
    print OUT "CALL PUTDB('\@HDR', -1, INFO, 2)\n";

#***
    print OUT "\n!-- Sat: Linkage table for specific satellites --\n";
    print OUT "INFO(1) = INSAT\n";
    print OUT "INFO(2) = KPOOLNO\n";
    print OUT "CALL GETDB('\@SAT', -1, INFO, 2, LLDBRET)\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    $elif = "  IF";
    foreach $key (sort keys %nchdr) {
	if ($key eq "satob") {
	  print OUT "${elif} (IOBSTYPE(J) == NSATOB) THEN\n";
	}
	elsif ($key eq "scatt") {
	  print OUT "${elif} (IOBSTYPE(J) == NSCATT) THEN\n";
	}
	else {
	  $tmp = $nchdr{$key};
	  $tmp =~ s/\.or\.ITYPE /  \.or\. ITYPOB(J) /;
 	  print OUT "${elif} (ITYPOB(J) == $tmp) THEN\n";
	}
        print OUT "    IADDR = IADDR + 1\n";
	print OUT "    SATHDR(IADDR,MLNK_sat2${key}(2)) = 1\n";
	$elif = "  ELSE IF";
    }
    print OUT "  ENDIF\n";
    print OUT "ENDDO\n";
    print OUT "CALL PUTDB('\@SAT', -1, INFO, 2)\n";

#***
#    print OUT "\n!-- Desc --\n";
#    print OUT "INFO(1) = 1\n";
#    print OUT "INFO(2) = KPOOLNO\n";
#    print OUT "CALL GETDB('\@DESC', -1, INFO, 2, LLDBRET)\n";
#    print OUT "MOBHDR(1,MDB_andate_AT_desc) = KANDAT\n";
#    print OUT "MOBHDR(1,MDB_antime_AT_desc) = KANTIM\n";
#    print OUT "MOBHDR(1,MLNK_desc2ddrs(2)) =MAX(MOBHDR(1,MLNK_desc2ddrs(2)),KDDR)\n";
#    print OUT "MOBHDR(1,MLNK_desc2index(2))=MOBHDR(1,MLNK_desc2index(2)) + IREP\n";
#    print OUT "CALL PUTDB('\@DESC', -1, INFO, 2)\n";

#    print OUT "\n!-- DDRs --\n";
#    print OUT "IF (KDDR > 0) THEN\n";
#    print OUT "  INFO(1) = KDDR\n";
#    print OUT "  INFO(2) = KPOOLNO\n";
#    print OUT "  CALL GETDB('\@DDRS', -1, INFO, 2, LLDBRET)\n";
#    print OUT "  IOFF = 0\n";
#    print OUT "  DO J=1,NLENCD1\n";
#    print OUT "    ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 1\n";
#    print OUT "    ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J\n";
#    print OUT "  ENDDO\n";
#    print OUT "  IOFF = NLENCD1\n";
#    print OUT "  DO J=1,NLENCD2\n";
#    print OUT "    ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 2\n";
#    print OUT "    ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J\n";
#    print OUT "  ENDDO\n";
#    print OUT "  ROBDDR(1:KDDR,MDB_bulkdata_AT_ddrs) = PDDR(1:KDDR)\n";
#    print OUT "  CALL PUTDB('\@DDRS', -1, INFO, 2)\n";
#    print OUT "ENDIF\n";

#***
    print OUT "\n!-- Body (w/o update and errstat) --\n";
    print OUT "INFO(1) = SUM(ILEV(1:IREP))\n";
    print OUT "INFO(2) = KPOOLNO\n";
    print OUT "CALL GETDB('\@BODY', -1, INFO, 2, LLDBRET)\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  IHLEN = OBSAR(IOFF+NCMHLN)\n";
    print OUT "  IBLEN = OBSAR(IOFF+NCMBLN)\n";
    print OUT "  ICMFBL = OBSAR(IOFF+NCMBFL)\n";
    print OUT "  ICMRBLN = OBSAR(IOFF+NCMBRL)\n";
#    print OUT "  write(0,'(6i6)')j,ilev(j),ihlen,iblen,ioff,int(obsar(ioff+1))\n";
    print OUT "  DO JLEV=1,ILEV(J)\n";
    print OUT "    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN\n";
    print OUT "    IADDR = IADDR + 1\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if (!($tmp =~ /[RM]OBODY/));
#	print STDERR "$key = $tmp\n";
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
	next if ($tmp ne "body");
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	if ($key =~ /^NCMDEV2\b/) {
	  $key = "ICMFBL+ICMRBLN+1";
	  print OUT "    ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+$key)\n";
	}
	elsif ($key eq "NCMVNM") {
	  print OUT "    IVARNO               = OBSAR(IOFF+NCMVNM) ! $mapsto{$key}\n";
	  print OUT "    ROBODY(IADDR,MDBVNM) = IVARNO\n";

	  print OUT "    IF (JLEV < ILEV(J) .AND. &\n";
	  print OUT "        (IVARNO == NVNUMB( 1) .OR. &\n";
	  print OUT "         IVARNO == NVNUMB(56) .OR. &\n";
	  print OUT "         IVARNO == NVNUMB(62))) THEN\n";
	  print OUT "      ZU = OBSAR(IOFF+NCMVAR)\n";
	  print OUT "      ZV = OBSAR(IOFF+IBLEN+NCMVAR)\n";
	  print OUT "      ZFORCE = SQRT(ZU*ZU+ZV*ZV)\n";
	  print OUT "      ROBODY(IADDR,MDB_aux1_AT_body) = ZFORCE\n";
	  print OUT "    ELSE IF (JLEV > 1 .AND. &\n";
	  print OUT "        (IVARNO == NVNUMB( 2) .OR. &\n";
	  print OUT "         IVARNO == NVNUMB(57) .OR. &\n";
	  print OUT "         IVARNO == NVNUMB(61))) THEN\n";
	  print OUT "      ZU = OBSAR(IOFF-IBLEN+NCMVAR)\n";
	  print OUT "      ZV = OBSAR(IOFF+NCMVAR)\n";
	  print OUT "      IF (ZU==0 .AND. ZV==0) THEN\n";
	  print OUT "        ZDIR = 0\n";
	  print OUT "      ELSE\n";
	  print OUT "        ZDIR = ATAN2(ZU,ZV)\n";
	  print OUT "      ENDIF\n";
	  print OUT "      ZDIR = RAD2DEG(ZDIR)\n";
	  print OUT "      ROBODY(IADDR,MDB_aux1_AT_body) = ZDIR\n";
	  print OUT "    ELSE\n";
	  print OUT "      ROBODY(IADDR,MDB_aux1_AT_body) = -abs(MDIDB)\n";
	  print OUT "    ENDIF\n";
	}
	elsif (!($key =~ /^(NCMSYPC|NCMTELID|NCMPILID|NCMTORB|NCMTORBA|NCMSSRB)\b/)) {
	  print OUT "    ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	}
	else {
	  if ($key =~ /^NCMSYPC\b/ ) {
		print OUT "    IF (IOBSTYPE(J) == NSYNOP) THEN\n";
	  }
	  elsif ($key =~ /^NCMTELID\b/) {
		print OUT "    IF (IOBSTYPE(J) == NTEMP) THEN\n";
	  }
	  elsif ($key =~ /^NCMPILID\b/) {
		print OUT "    IF (IOBSTYPE(J) == NPILOT) THEN\n";
	  }
	  elsif ($key eq "NCMTORB") {
		print OUT "    IF (ITYPOB(J) == NGTHR1*IMULT + NSATEM .or.$cont";
		print OUT "    ITYPOB(J) == NGTHR2*IMULT + NSATEM) THEN\n";
	  }
	  elsif ($key eq "NCMTORBA") {
		print OUT "    IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN\n";
	  }
	  elsif ($key eq "NCMSSRB") {
		print OUT "    IF (ITYPOB(J) == NSSMI*IMULT + NSATEM) THEN\n";
	  }
	  print OUT "      ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+ICMFBL+ICMRBLN+$key) ! $mapsto{$key}\n";
#	  print OUT "    ELSE\n";
#	  print OUT "      ROBODY(IADDR,$mdbkey) = 0 ! $mapsto{$key}\n";
	  print OUT "    ENDIF\n";
	}
    }
    print OUT "  ENDDO\n";
    print OUT "ENDDO\n";
    print OUT "CALL PUTDB('\@BODY', -1, INFO, 2)\n";

#***
    print OUT "\n!-- Body (only errstat) --\n";
    print OUT "INFO(1) = SUM(ILEV(1:IREP))\n";
    print OUT "INFO(2) = KPOOLNO\n";
    print OUT "CALL GETDB('\@ERRSTAT', -1, INFO, 2, LLDBRET)\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  IHLEN = OBSAR(IOFF+NCMHLN)\n";
    print OUT "  IBLEN = OBSAR(IOFF+NCMBLN)\n";
    print OUT "  ICMFBL = OBSAR(IOFF+NCMBFL)\n";
    print OUT "  ICMRBLN = OBSAR(IOFF+NCMBRL)\n";
#    print OUT "  write(0,'(6i6)')j,ilev(j),ihlen,iblen,ioff,int(obsar(ioff+1))\n";
    print OUT "  DO JLEV=1,ILEV(J)\n";
    print OUT "    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN\n";
    print OUT "    IADDR = IADDR + 1\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if (!($tmp =~ /[RM]OBODY/));
#	print STDERR "$key = $tmp\n";
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
	next if ($tmp ne "errstat");
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	if ($key =~ /^NCMDEV2\b/) {
	  $key = "ICMFBL+ICMRBLN+1";
	  print OUT "    ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	}
	elsif (!($key =~ /^(NCMSYPC|NCMTELID|NCMPILID)\b/)) {
	  print OUT "    ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	}
	else {
	  if ($key =~ /^NCMSYPC\b/ ) {
		print OUT "    IF (IOBSTYPE(J) == NSYNOP) THEN\n";
	  }
	  elsif ($key =~ /^NCMTELID\b/) {
		print OUT "    IF (IOBSTYPE(J) == NTEMP) THEN\n";
	  }
	  elsif ($key =~ /^NCMPILID\b/) {
		print OUT "    IF (IOBSTYPE(J) == NPILOT) THEN\n";
	  }
	  print OUT "      ROBODY(IADDR,$mdbkey) = OBSAR(IOFF+ICMFBL+ICMRBLN+$key) ! $mapsto{$key}\n";
#	  print OUT "    ELSE\n";
#	  print OUT "      ROBODY(IADDR,$mdbkey) = 0\n";
	  print OUT "    ENDIF\n";
	}
    }
    print OUT "  ENDDO\n";
    print OUT "ENDDO\n";
    print OUT "CALL PUTDB('\@ERRSTAT', -1, INFO, 2)\n";

#***
    print OUT "\n!-- Body (only update) --\n";
    print OUT "INFO(1) = SUM(ILEV(1:IREP))\n";
    print OUT "INFO(2) = KPOOLNO\n";
    print OUT "CALL GETDB('\@UPDATE', -1, INFO, 2, LLDBRET)\n";
    print OUT "IADDR = 0\n";
    print OUT "DO J=1,IREP\n";
    print OUT "  IOFF = IPTR(J)\n";
    print OUT "  IHLEN = OBSAR(IOFF+NCMHLN)\n";
    print OUT "  IBLEN = OBSAR(IOFF+NCMBLN)\n";
    print OUT "  ICMFBL = OBSAR(IOFF+NCMBFL)\n";
    print OUT "  IUPD = MIN(NMXUPD,NRESUPD)\n";
    print OUT "  DO JUP=1,IUPD\n";
    print OUT "    DO JLEV=1,ILEV(J)\n";
    print OUT "      IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL\n";
    $nodim = 0;
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	$xkey = $key;
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if (!($tmp =~ /[RM]OBODY/));
#	print STDERR "$key = $tmp\n";
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
	next if ($tmp ne "update");
	if ($dim{$key} eq "") {
	  $nodim++;
	  next;
	}
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
	$mdbkey .= "(JUP)";
	$key .= "(JUP)";
        $key =~ s/_\b//;
	print OUT "      ROBODY(IADDR+JLEV,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$xkey}\n";
    }
    print OUT "    ENDDO\n";
    print OUT "  ENDDO\n";
    print OUT "  DO JUP=IUPD+1,NMXUPD\n";
    print OUT "    DO JLEV=1,ILEV(J)\n";
    $nodim = 0;
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	$xkey = $key;
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if (!($tmp =~ /[RM]OBODY/));
#	print STDERR "$key = $tmp\n";
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
	next if ($tmp ne "update");
	if ($dim{$key} eq "") {
	  $nodim++;
	  next;
	}
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
	$mdbkey .= "(JUP)";
	$key .= "(JUP)";
        $key =~ s/_\b//;
	print OUT "      ROBODY(IADDR+JLEV,$mdbkey) = -abs(MDIDB) ! $mapsto{$xkey}\n";
    }
    print OUT "    ENDDO\n";
    print OUT "  ENDDO\n";
    if ($nodim > 0) {
      print OUT "  IF (L_CANARI) THEN\n";
      print OUT "    DO JLEV=1,ILEV(J)\n";
      print OUT "      IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN\n";
      for ($j=0; $j<$keycnt; $j++) {
	  $key = $keyorder[$j];
	  next if ($label{$key} eq "LENGTH");
	  next if ($key eq "NCMXXX" || 
		  $key eq "NCMNRESECR" || 
		  $key eq "NCMIFC1zzz" ||
		  $key eq "NCMRBPIO" ||
		  $key eq "NCMRBOE");
	  $tmp = $label{$key};
	  next if (!($tmp =~ /[RM]OBODY/));
#	  print STDERR "$key = $tmp\n";
          $tmp = $mapsto{$key};
          $tmp =~ s/^.*\@(.*)/$1/;
	  next if ($tmp ne "update");
          next if ($dim{$key} ne "");
	  $mdbkey = $key;
          $mdbkey =~ s/^NCM/MDB/;
	  next if ($mdbkey =~ /^MDB_/);
          $mdbkey =~ s/_\b//;
#	  $mdbkey .= "(JUP)";
#	  $key .= "(JUP)";
          $key =~ s/_\b//;
#+ICMFBL
	  if (	$key eq "NCMRBVC" ) {
	    $key = "NCMRBVC";
	    print OUT "      ROBODY(IADDR+JLEV,MDBRBVC)  = OBSAR(IOFF+ICMFBL+NCMRBVC)  ! $mapsto{$key}\n";
	    $key = "NCMRBPIO";
	    print OUT "      ROBODY(IADDR+JLEV,MDBRBPIO) = OBSAR(IOFF+ICMFBL+NCMRBPIO) ! $mapsto{$key}\n";
	    $key = "NCMRBOE";
	    print OUT "      ROBODY(IADDR+JLEV,MDBRBOE)  = OBSAR(IOFF+ICMFBL+NCMRBOE)  ! $mapsto{$key}\n";
	  }
	  else {
	    print OUT "      ROBODY(IADDR+JLEV,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	  }
      }
      print OUT "    ENDDO\n";
      print OUT "  ELSE ! .not. L_CANARI\n";
      print OUT "    DO JLEV=1,ILEV(J)\n";
      print OUT "      IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN\n";
      for ($j=0; $j<$keycnt; $j++) {
	  $key = $keyorder[$j];
	  next if ($label{$key} eq "LENGTH");
	  next if ($key eq "NCMXXX" || 
		  $key eq "NCMNRESECR" || 
		  $key eq "NCMIFC1zzz" ||
		  $key eq "NCMRBPIO" ||
		  $key eq "NCMRBOE");
	  $tmp = $label{$key};
	  next if (!($tmp =~ /[RM]OBODY/));
#	  print STDERR "$key = $tmp\n";
          $tmp = $mapsto{$key};
          $tmp =~ s/^.*\@(.*)/$1/;
	  next if ($tmp ne "update");
          next if ($dim{$key} ne "");
	  $mdbkey = $key;
          $mdbkey =~ s/^NCM/MDB/;
	  next if ($mdbkey =~ /^MDB_/);
          $mdbkey =~ s/_\b//;
#	  $mdbkey .= "(JUP)";
#	  $key .= "(JUP)";
          $key =~ s/_\b//;
	  if ($key ne "NCMRBVC") {
	    print OUT "      ROBODY(IADDR+JLEV,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	  }
      }
      print OUT "    ENDDO\n";
      print OUT "  ENDIF\n";
    }
    print OUT "  IADDR = IADDR + ILEV(J)\n";
    print OUT "ENDDO\n";
    print OUT "CALL PUTDB('\@UPDATE', -1, INFO, 2)\n";
#    print OUT "CALL PUTDB('\@BODY', -1, INFO, 2)\n";
#    print OUT "RETURN\n";

#***
    $prev = "";
    $elif = "    IF";
    print OUT "\nI = 0\n";
    print OUT "DO WHILE (I < JPHDR)\n";
    print OUT "  I = I + 1\n";
    print OUT "  ITYPE = ICDTHDR(I)\n";
    print OUT "  IOBT = MOD(ITYPE,IMULT)\n";
    print OUT "  LLSATOB = (IOBT == NSATOB)\n";
    print OUT "  LLSCATT = (IOBT == NSCATT)\n";
    print OUT "  IF (LLSATOB) THEN\n";
    print OUT "    ILEN = 0\n";
    print OUT "    DO J=IMINCDT,IMAXCDT\n";
    print OUT "      IOBT = MOD(J,IMULT)\n";
    print OUT "      IF (IOBT == NSATOB) ILEN = ILEN + ICOUNT(J)\n";
    print OUT "    ENDDO\n";
    print OUT "  ELSE\n";
    print OUT "    ILEN = ICOUNT(ITYPE)\n";
    print OUT "  ENDIF\n";
    print OUT "  IF (ILEN == 0) CYCLE\n\n";

    print OUT "  INFO(1) = ILEN\n";
    print OUT "  INFO(2) = KPOOLNO\n";
    print OUT "  INFO(3) = ITYPE\n";
    print OUT "  CALL GETDB('\@SATHDR', -1, INFO, 3, LLDBRET)\n";
    print OUT "  IF (LLDBRET) CYCLE\n\n";

    print OUT "  ICDT = ITYPE/IMULT\n";
    print OUT "\n!-- Satellite header --\n";
    print OUT "  IADDR = 0\n";
    print OUT "  DO J=1,IREP\n";
    print OUT "    IF (LLSATOB .AND. IOBSTYPE(J) /= NSATOB) CYCLE\n";
    print OUT "    IF (LLSCATT .AND. IOBSTYPE(J) /= NSCATT) CYCLE\n";
    print OUT "    IF (.NOT.LLSATOB .AND. .NOT.LLSCATT .AND. ICODETYPE(J) /= ICDT) CYCLE\n";
    print OUT "    IOFF = IPTR(J)\n";
    print OUT "    ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    print OUT "    IOFF = IOFF + ICMFHL\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz" ||
		$key =~ /NCMSBQI[2-3]/);
	$tmp = $label{$key};
	next if ($tmp ne "SATHDR");
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
        if ($tmp ne $prev) {
	  print OUT "!*** $tmp\n";
	  if ($tmp eq "satob") {
            print OUT "${elif} (LLSATOB) THEN\n";
	  }
	  else {
#	      print STDERR "$tmp\n";
	    $xtmp = $nchdr{$tmp};
	    $xtmp =~ s/(\.or\.)(ITYPE )/    $1 $2/;
            print OUT "${elif} (ITYPE == $xtmp) THEN\n";
	  }
	  $elif = "    ELSE IF";
	  print OUT "      IADDR = IADDR + 1\n";
	  @vars = @{$nclnk{$tmp}};
#	  print STDERR "$tmp : $#vars\n";
	  for (@vars) {
		if ($_ eq "mlev") {
		    $xtmp = "${tmp}_$_";
		    $xtmp = $ncmlevlen{$xtmp};
		    $xtmp =~ s/,${cont}NO1DVLV//;
		    print OUT "      SATHDR(IADDR,MLNK_${tmp}2${tmp}_$_(2)) = $xtmp\n";
		} 
		elsif ($_ eq "body") {
		    print OUT "      SATHDR(IADDR,MLNK_${tmp}2${tmp}_$_(2)) = ILEV(J)\n";
		} 
		else {
		    print OUT "      SATHDR(IADDR,MLNK_${tmp}2${tmp}_$_(2)) = 1\n";
		}
	  }
	  $prev = $tmp;
	}
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
        if ($tmp eq "satob") {
#=== Start of Pre-CY21R2
#	  if ($key eq "NCMSBDPT") {
#	    print OUT "      SATHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
#	    print OUT "      IF (ICODETYPE(J) == NSTBCD) THEN\n";
#	    print OUT "        SATHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
#	    print OUT "      ELSE IF (ICODETYPE(J) == NSTB86) THEN\n";
#	    print OUT "        SATHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
#	    print OUT "      ELSE\n";
#	    print OUT "        SATHDR(IADDR,$mdbkey) = -abs(MDIDB) ! $mapsto{$key}\n";
#	    print OUT "      ENDIF\n";
#	  }
#	  elsif ($key eq "NCMSBQI1") {
#=== End of Pre-CY21R2
	  if ($key eq "NCMSBQI1") {
	    print OUT "      IF (ICODETYPE(J) == NSTB87) THEN\n";
	    $key = "NCMSBQI1";
	    print OUT "        SATHDR(IADDR,MDBSBQI1) = OBSAR(IOFF+NCMSBQI1) ! $mapsto{$key}\n";
	    $key = "NCMSBQI2";
	    print OUT "        SATHDR(IADDR,MDBSBQI2) = OBSAR(IOFF+NCMSBQI2) ! $mapsto{$key}\n";
	    $key = "NCMSBQI3";
	    print OUT "        SATHDR(IADDR,MDBSBQI3) = OBSAR(IOFF+NCMSBQI3) ! $mapsto{$key}\n";
	    print OUT "      ELSE\n";
	    $key = "NCMSBQI1";
	    print OUT "        SATHDR(IADDR,MDBSBQI1) = -abs(MDIDB) ! $mapsto{$key}\n";
	    $key = "NCMSBQI2";
	    print OUT "        SATHDR(IADDR,MDBSBQI2) = -abs(MDIDB) ! $mapsto{$key}\n";
	    $key = "NCMSBQI3";
	    print OUT "        SATHDR(IADDR,MDBSBQI3) = -abs(MDIDB) ! $mapsto{$key}\n";
	    print OUT "      ENDIF\n";
	  }
	  else {
	    print OUT "      SATHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	  }
	}
	else {
	  print OUT "      SATHDR(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
	}
    }
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "  CALL PUTDB('\@SATHDR', -1, INFO, 3)\n";
    print OUT "ENDDO\n";

#***
    $prev = "";
    $elif = "    IF";
    print OUT "\n!-- Satellite single level variables --\n";
    print OUT "I = 0\n";
    print OUT "DO WHILE (I < JPSLEV)\n";
    print OUT "  I = I + 1\n";
    print OUT "  ITYPE = ICDTSLEV(I)\n";
    print OUT "  IF (ICOUNT(ITYPE) == 0) CYCLE\n";
    print OUT "  INFO(1) = ICOUNT(ITYPE)\n";
    print OUT "  INFO(2) = KPOOLNO\n";
    print OUT "  INFO(3) = ITYPE\n";
    print OUT "  CALL GETDB('\@SATSLEV', -1, INFO, 3, LLDBRET)\n";
    print OUT "  IF (LLDBRET) CYCLE\n";
    print OUT "  ICDT = ITYPE/IMULT\n";

#--    print OUT "#define SATSLEV SATHDR\n";
    print OUT "  IADDR = 0\n";
    print OUT "  DO J=1,IREP\n";
    print OUT "    IF (ICODETYPE(J) /= ICDT) CYCLE\n";
    print OUT "    IOFF = IPTR(J)\n";
    print OUT "    ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	$xkey = $key;
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if ($tmp ne "SATSLEV");
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
        if ($tmp ne $prev) {
#--	      print STDERR "$tmp\n";
	  print OUT "!*** $tmp\n";
          print OUT "${elif} (ITYPE == $ncslev{$tmp}) THEN\n";
	  $elif = "    ELSE IF";
	  $offset = $ofslev{$tmp};
	  print OUT "      IOFF = IPTR(J)+ICMFHL+$offset-1\n";
	  print OUT "      IADDR = IADDR + 1\n";
	  $prev = $tmp;
	}
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	print OUT "      SATSLEV(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$xkey}\n";
    }
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "  CALL PUTDB('\@SATSLEV', -1, INFO, 3)\n";
#--    print OUT "#undef SATSLEV\n";
    print OUT "ENDDO\n";


#***
    $prev = "";
    $elif = "    IF";
    print OUT "\n!-- Satellite bias correction predictors --\n";
    print OUT "I = 0\n";
    print OUT "DO WHILE (I < JPRED)\n";
    print OUT "  I = I + 1\n";
    print OUT "  ITYPE = ICDTPRED(I)\n";
    print OUT "  IF (ICOUNT(ITYPE) == 0) CYCLE\n";
    print OUT "  INFO(1) = ICOUNT(ITYPE)\n";
    print OUT "  INFO(2) = KPOOLNO\n";
    print OUT "  INFO(3) = ITYPE\n";
    print OUT "  CALL GETDB('\@SATPRED', -1, INFO, 3, LLDBRET)\n";
    print OUT "  IF (LLDBRET) CYCLE\n";
    print OUT "  ICDT = ITYPE/IMULT\n";

#--    print OUT "#define SATPRED SATHDR\n";
    print OUT "  IADDR = 0\n";
    print OUT "  DO J=1,IREP\n";
    print OUT "    IF (ICODETYPE(J) /= ICDT) CYCLE\n";
    print OUT "    IOFF = IPTR(J)\n";
    print OUT "    ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    print OUT "    IOFF = IOFF + ICMFHL\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if ($tmp ne "SATPRED");
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
	next if ($mdbkey =~ /^MDB1BCPTS1/);
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
        if ($tmp ne $prev) {
#--	      print STDERR "$tmp\n";
	  print OUT "!*** $tmp\n";
          print OUT "${elif} (ITYPE == $ncpred{$tmp}) THEN\n";
	  $elif = "    ELSE IF";
	  print OUT "      IADDR = IADDR + 1\n";
	  $prev = $tmp;
	}
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	print OUT "      SATPRED(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
    }
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "!*** atovs_pred\n";
    print OUT "  IF (ICOUNT(ITYPE) > 0 .AND. (ITYPE == NGTHRB*IMULT + NSATEM)) THEN\n";
    print OUT "    IUPD = MIN(NMXUPD,NRESUPD)\n";
    print OUT "    DO JUP=1,IUPD\n";
    print OUT "      IADDR = 0\n";
    print OUT "      DO J=1,IREP\n";
    print OUT "        IF (ICODETYPE(J) /= ICDT) CYCLE\n";
    print OUT "        IOFF = IPTR(J)\n";
    print OUT "        ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    print OUT "        IOFF = IOFF + ICMFHL\n";
    print OUT "        IADDR = IADDR + 1\n";
    $key = "NCM1BCPTS1";
    print OUT "        SATPRED(IADDR,MDB1BCPTS1(JUP)) = OBSAR(IOFF+NCM1BCPTS1(JUP)) ! $mapsto{$key}\n";
    print OUT "      ENDDO\n";
    print OUT "    ENDDO\n";
    print OUT "  ENDIF\n";
    print OUT "  CALL PUTDB('\@SATPRED', -1, INFO, 3)\n";
#--    print OUT "#undef SATPRED\n";

#    print OUT "\n  CALL PUTDB('\@SATHDR', -1, INFO, 3)\n";
    print OUT "ENDDO\n";    


#***
    $prev = "";
    $elif = "    IF";
    $jump = "???";
    print OUT "\n!-- Satellite multilevel variables --\n";
    print OUT "I = 0\n";
    print OUT "DO WHILE (I < JPMLEV)\n";
    print OUT "  I = I + 1\n";
    print OUT "  ITYPE = ICDTMLEV(I)\n";
    print OUT "  IF (ICOUNT(ITYPE) == 0) CYCLE\n";
    print OUT "  ILEN = ICOUNT(ITYPE) * ICNTLEN(I)\n";
    print OUT "  INFO(1) = ILEN\n";
    print OUT "  INFO(2) = KPOOLNO\n";
    print OUT "  INFO(3) = ITYPE\n";
    print OUT "  CALL GETDB('\@SATMLEV', -1, INFO, 3, LLDBRET)\n";
    print OUT "  IF (LLDBRET) CYCLE\n";
    print OUT "  ICDT = ITYPE/IMULT\n";
    print OUT "  IADDR = 0\n";
    print OUT "  DO J=1,IREP\n";
    print OUT "    IF (ICODETYPE(J) /= ICDT) CYCLE\n";
    print OUT "    IOFF = IPTR(J)\n";
    print OUT "    ICMFHL = OBSAR(IOFF + NCMHFLN)\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	if ($label{$key} eq "LENGTH") { 
	  $jump = $key;
	  $jump =~ s/.*(DL)([A-Z]?)$/NO1DVVA$2/;
	}
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if ($tmp ne "SATMLEV");
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
        if ($tmp ne $prev) {
          if ($prev ne "") { 
	    print OUT "      ENDDO\n"; 
	  }
	  print OUT "!*** $tmp\n";
          print OUT "${elif} (ITYPE == $ncmlev{$tmp}) THEN\n";
	  $elif = "    ELSE IF";
	  $offset = $ofmlev{$tmp};
	  print OUT "      DO JLEV=1,ICNTLEN(I)\n";
	  print OUT "        IOFF = IPTR(J)+ICMFHL+(JLEV-1)*$jump+$offset-1\n";
	  print OUT "        IADDR = IADDR + 1\n";
	  $prev = $tmp;
	}
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	print OUT "        SATMLEV(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
    }
    print OUT "      ENDDO\n";
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "  CALL PUTDB('\@SATMLEV', -1, INFO, 3)\n";
    print OUT "ENDDO\n";


#***
    $prev = "";
    $elif = "    IF";
    print OUT "\n!-- Satellite body --\n";
    print OUT "I = 0\n";
    print OUT "DO WHILE (I < JPBODY)\n";
    print OUT "  I = I + 1\n";
    print OUT "  ITYPE = ICDTBODY(I)\n";
    print OUT "  IF (ICOUNT(ITYPE) == 0) CYCLE\n";
    print OUT "  IOBT = MOD(ITYPE,IMULT)\n";
    print OUT "  LLSCATT = (IOBT == NSCATT)\n";
    print OUT "  ILEN=0\n";
    print OUT "  IF (LLSCATT) THEN\n";
    print OUT "    DO J=1,IREP\n";
    print OUT "      IF (IOBSTYPE(J) == ITYPE) ILEN = ILEN+ILEV(J)\n";
    print OUT "    ENDDO\n";
    print OUT "  ELSE\n";
    print OUT "    DO J=1,IREP\n";
    print OUT "      IF (ITYPOB(J) == ITYPE) ILEN = ILEN+ILEV(J)\n";
    print OUT "    ENDDO\n";
    print OUT "  ENDIF\n";
    print OUT "  INFO(1) = ILEN\n";
    print OUT "  INFO(2) = KPOOLNO\n";
    print OUT "  INFO(3) = ITYPE\n";
    print OUT "  CALL GETDB('\@SATBODY', -1, INFO, 3, LLDBRET)\n";
    print OUT "  IF (LLDBRET) CYCLE\n";
    print OUT "  IADDR = 0\n";
    print OUT "  DO J=1,IREP\n";
    print OUT "    IF (ITYPOB(J) /= ITYPE) CYCLE\n";
    print OUT "    IOFF = IPTR(J)\n";
    print OUT "    IHLEN = OBSAR(IOFF+NCMHLN)\n";
    print OUT "    IBLEN = OBSAR(IOFF+NCMBLN)\n";
    print OUT "    ICMFBL = OBSAR(IOFF+NCMBFL)\n";
    print OUT "    ICMRBLN = OBSAR(IOFF+NCMBRL)\n";
    for ($j=0; $j<$keycnt; $j++) {
	$key = $keyorder[$j];
	next if ($label{$key} eq "LENGTH");
	next if ($key eq "NCMXXX" || 
		$key eq "NCMNRESECR" || 
		$key eq "NCMIFC1zzz");
	$tmp = $label{$key};
	next if ($tmp ne "SATBODY");
#	print STDERR "$key = $tmp\n";
	$mdbkey = $key;
        $mdbkey =~ s/^NCM/MDB/;
	next if ($mdbkey =~ /^MDB_/);
        $mdbkey =~ s/_\b//;
        $tmp = $mapsto{$key};
        $tmp =~ s/^.*\@(.*)/$1/;
        if ($tmp ne $prev) {
          if ($prev ne "") {
		print OUT "      ENDDO\n"; 
	  }
	  print OUT "!*** $tmp\n";
          print OUT "${elif} (ITYPE == $ncbody{$tmp}) THEN\n";
	  $elif = "    ELSE IF";
	  print OUT "      DO JLEV=1,ILEV(J)\n";
	  print OUT "        IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL+ICMRBLN\n";
	  print OUT "        IADDR = IADDR + 1\n";
	  $prev = $tmp;
	}
	$mdbkey .= $dim{$key};
	$key .= $dim{$key};
        $key =~ s/_\b//;
	print OUT "        SATBODY(IADDR,$mdbkey) = OBSAR(IOFF+$key) ! $mapsto{$key}\n";
    }
    print OUT "      ENDDO\n";
    print OUT "    ENDIF\n";
    print OUT "  ENDDO\n";
    print OUT "  CALL PUTDB('\@SATBODY', -1, INFO, 3)\n";
    print OUT "ENDDO\n";

#***
    print OUT "\n!-- Deallocate --\n";
    print OUT "DEALLOCATE(IPTR)\n";
    print OUT "DEALLOCATE(ILEV)\n";
    print OUT "DEALLOCATE(IOBSTYPE)\n";
    print OUT "DEALLOCATE(ICODETYPE)\n";
    print OUT "DEALLOCATE(IDATOB)\n";
    print OUT "DEALLOCATE(ITIMOB)\n";
    print OUT "DEALLOCATE(ITYPOB)\n";
    print OUT "DEALLOCATE(ICOUNT)\n";

    print OUT "\nEND SUBROUTINE ECMA2ODB\n";
    close(OUT);
}



