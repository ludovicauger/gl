#!/usr/bin/perl
#
# submit_aid.pl : provides recommended settings for batch jobs at FMI
# Written by Sami Saarinen (CSC/Finland), 18-Nov-2013 for FMI
#

use warnings;
use strict;
use Getopt::Long;
use Scalar::Util qw(looks_like_number);

# Some defaults

my $submit = 0; # submit immediately 

my $fsync = 0; # SAMIO fsync on/off (1/0)

my $system = "gnu"; # .. or intel .. or cray ..

my $fmi = 1;
my $csc = 0;
my $ecmwf = 0;
my $center = "fmi"; 

#my $nppn_pbs = 24;   # Assuming here ECMWF's Cray XC30 (24 IvB-cores/node) [please check]
my $nppn_pbs = 20;   # Assuming here FMI's Cray XC30 (20 IvB-cores/node)
my $nppn_slurm = 16; # Assuming here CSC's Cray XC30 (16 SnB-cores/node)

my $hugetlb=500; 

my $loop = 1;
my $tcmalloc = 1; # Booster for GNU & INTEL !!
my $prof = 0; # Special profiling : run just ll=h01 (no need to specify) w/o output, w/o rad calc
my $keep = 0; # keep large binary output files if on

my $verbose = 0;
my $pbs = 0;
my $slurm = 0;
my $aprun = 1; # Enter -noaprun to disable

my $jobfile = "";

my $jobname = "undef";
my $queue = "undef";
my $time = "undef";

my $select = "undef";
my $ll = "undef";

my $master = 0; # separate master node for the first MPI-task (enter --master to enable)

my $totnodes = 0;
my $nppn = 0;

my $ionodes = 0;
my $ionppn = 1; # by default just one I/O-task per I/O-node
my $iopes = 0; # alias "SAMIO_NUM_IOPES" -- calculated
my $mfio = 0; # activate MF I/O-server

my $omp = 1;
my $depth = 0; # will be set >= $omp eventually

my $ht = 0;
my $j = 1; # when $ht set, will become 2

my $nproc = 0;
my $nprocx = 0;
my $nprocy = 0;

my $env = "";
my $nodes_pp = 0;
my $nppn_given = 0;

# Parse default values from jobfile -- if given

&get_defaults(@ARGV);

# Command line options

GetOptions( 
    "verbose+" => \$verbose,                   # increasing number of verbosity
    "submit!" => \$submit,                     # submit directly via qsub / sbatch (if jobfile was supplied, too)
    "fsync!" => \$fsync,                       # perform SAMIO_FSYNC (output file sync before closing it)
    "master!" => \$master,                     # separate master node
    "pbs!" => \$pbs,                           # show PBS (qsub) settings
    "slurm!" => \$slurm,                       # show SLURM (sbatch) settings
    "aprun!" => \$aprun,                       # show aprun template
    "jobname=s" => \$jobname,                  # job name
    "queue=s" => \$queue,                      # queue or partition name
    "time=s" => \$time,                        # job wall clock time
    "select=s" => \$select,                    # grab select string (in new PBS) -- not used for anything just yet
    "ll=s" => \$ll,                            # forecast length e.g. in hours --ll=h06 or timesteps --ll=t40
    "nppn|ntasks-per-node=i" => \$nppn,        # number of (compute) cores per nodes to be used
    "nodes|numnodes=i" => \$totnodes,          # total number of nodes to be reserved
    "ionodes|numionodes=i" => \$ionodes,       # number of separated I/O nodes
    "ionppn|iotasks-per-node=i" => \$ionppn,   # number of cores per I/O node to be used
    "omp|openmp=i" => \$omp,                   # OpenMP thread count to be used (compute nodes only)
    "depth=i" => \$depth,                      # Depth for compute MPI-tasks
    "ht!" => \$ht,                             # hyper-threading on
    "nproc=i" => \$nproc,                      # Total number of computational MPI-tasks (precedence over $totnodes; determines $nprocx & $nprocy)
    "system=s" => \$system,                    # Compiler system used in PrgEnv-<system> i.e. one of cray, intel or gnu
    "hugetlb=i" => \$hugetlb,                  # Number of hugepages (in MB) to be allocated per MPI-task
    "mfio!" => \$mfio,                         # MF I/O-server on (NPROC_IO from other I/O params)
    "center|centre=s" => \$center,             # Choose center -- one of { fmi, ecmwf, csc } -- the letter-case does not matter  [not implemented yet]
    "loop=i" => \$loop,                        # Running more that 1 aprun-job per batch-job in a loop (varying NPROCX & NPROCY)
    "prof!" => \$prof,                         # Special profiling run
    "tcmalloc!" => \$tcmalloc,                 # Use libtcmalloc_minimal.so via LD_PRELOAD method
    "keep!" => \$keep,                         # Keep large binary output files after the run
    ) || die "submit_aid.pl: Invalid option(s)";

# Options in a form of [no]variable or variable=value

LOOP: for(@ARGV) {
    chomp;
    s/\s+//g;
    print STDERR "$_\n" if ($verbose > 1);
    my ($var, $value) = split(/=/);
    $var = lc($var);
    $value = "" if (!defined($value));
    print STDERR "$_ --> var='$var' ; value = '$value'\n" if ($verbose > 1);
    if ("$value" eq "") {
      SWITCH: {
	  $verbose++,    last SWITCH if ($var eq "verbose");
	  $submit = 1,   last SWITCH if ($var eq "submit");
	  $submit = 0,   last SWITCH if ($var eq "nosubmit");
	  $fsync = 1,    last SWITCH if ($var eq "fsync");
	  $fsync = 0,    last SWITCH if ($var eq "nofsync");
	  $master = 1,   last SWITCH if ($var eq "master");
	  $master = 0,   last SWITCH if ($var eq "nomaster");
	  $pbs = 1,      last SWITCH if ($var eq "pbs");
	  $pbs = 0,      last SWITCH if ($var eq "nopbs");
	  $slurm = 1,    last SWITCH if ($var eq "slurm"  );
	  $slurm = 0,    last SWITCH if ($var eq "noslurm");
	  $aprun = 1,    last SWITCH if ($var eq "aprun"  );
	  $aprun = 0,    last SWITCH if ($var eq "noaprun");
	  $ht = 1,       last SWITCH if ($var eq "ht");
	  $ht = 0,       last SWITCH if ($var eq "noht");
	  $mfio = 1,     last SWITCH if ($var eq "mfio");
	  $mfio = 0,     last SWITCH if ($var eq "nomfio");
	  $prof = 1,     last SWITCH if ($var eq "prof");
	  $prof = 0,     last SWITCH if ($var eq "noprof");
	  $tcmalloc = 1, last SWITCH if ($var eq "tcmalloc");
	  $tcmalloc = 0, last SWITCH if ($var eq "notcmalloc");
	  $keep = 1,     last SWITCH if ($var eq "keep");
	  $keep = 0,     last SWITCH if ($var eq "nokeep");
#	  $jobfile = "$var" if (-r "$var");
	  next LOOP;
	}
    }
    else {
      SWITCH: {
	  $jobname = "$value", last SWITCH if ($var eq "jobname");
	  $queue = "$value",   last SWITCH if ($var eq "queue");
	  $time = "$value",    last SWITCH if ($var eq "time");
	  $select = "$value",  last SWITCH if ($var eq "select");
	  $ll = "$value",      last SWITCH if ($var eq "ll");
	  $nppn = $value,      last SWITCH if ($var eq "nppn" || $var eq "ntasks-per-node");
	  $totnodes = $value,  last SWITCH if ($var eq "nodes" || $var eq "numnodes");
	  $ionodes = $value,   last SWITCH if ($var eq "ionodes" || $var eq "numionodes");
	  $ionppn = $value,    last SWITCH if ($var eq "ionppn" || $var eq "iotasks-per-node");
	  $omp = $value,       last SWITCH if ($var eq "omp" || $var eq "openmp");
	  $depth = $value,     last SWITCH if ($var eq "depth");
	  $nproc = $value,     last SWITCH if ($var eq "nproc");
	  $system = "$value",  last SWITCH if ($var eq "system");
	  $hugetlb = $value,   last SWITCH if ($var eq "hugetlb");
	  $center = "$value",  last SWITCH if ($var eq "center" || $var eq "centre");
	  $loop = $value,      last SWITCH if ($var eq "loop");
	  next LOOP;
	}
    }
}

# Sanity checks

my $errcnt = 0;

$errcnt++, warn "Error: Supply PBS (-pbs) or SLURM (-slurm), but not both -- or supply your jobfile" if ($pbs && $slurm);
$errcnt++, warn "Error: Either PBS or SLURM must be selected" if (!$pbs && !$slurm);

$j = 2 if ($ht);

my $nppn_default = 1; #  just a bailout value
$nppn_default = $nppn_pbs   if ($pbs && !$slurm);
$nppn_default = $nppn_slurm if (!$pbs && $slurm);
$nppn_default *= $j;

if ($nppn_given > 0) {
    $nppn = &min($nppn_given * $j, $nppn_default);
}

$nppn = $nppn_default   if ($nppn <= 0);

$nproc = 0      if ($nproc < 0);

$totnodes = 0   if ($totnodes < 0);
$ionodes = 0    if ($ionodes < 0);

$omp = 1        if ($omp < 1);
$depth = $omp   if ($depth < $omp);
$omp = $nppn    if ($omp > $nppn);
$depth = $nppn  if ($depth > $nppn);

$ionppn = 1     if ($ionppn < 1);
$ionppn = $nppn if ($ionppn > $nppn);

$master = 0 if ($nproc == 1);

if ($totnodes == 0 && $nodes_pp > 0) {
    if ($slurm) {
	$totnodes = $master + &rndup($nodes_pp,$j) + $ionodes;
    }
    elsif ($pbs) {
	$totnodes = $master + $nodes_pp + $ionodes;
    }
}

my $mpipn = &rndup($nppn,$depth);
my $compnodes = 0;

my $nproc_supplied = 0;

if ($nproc > 0) {
    $nproc_supplied = 1;
    $compnodes = $master + &rndup($nproc - $master, $mpipn);
    $totnodes = $compnodes + $ionodes;
    print STDERR 
	"At if (nproc > 0) : nproc=$nproc, master=$master, compnodes=$compnodes, ionodes=$ionodes, totnodes=$totnodes, mpipn=$mpipn\n" 
	if($verbose > 0);
}

$ionodes = 0 if ($totnodes <= $ionodes);

if ($totnodes > 0) {
    $compnodes = $totnodes - $ionodes;
    $master = 0 if ($compnodes == 1);
    $nproc = ($compnodes - $master) * $mpipn if (!$nproc_supplied);
    ($nprocx, $nprocy) = &most_squared($nproc);
    $nproc = $nprocx * $nprocy;
    $totnodes = $compnodes + $ionodes;
    print STDERR 
	"At if (totnodes > 0) : nproc/nprocx/nprocy=$nproc/$nprocx/$nprocy, master=$master, compnodes=$compnodes, ionodes=$ionodes, totnodes=$totnodes, mpipn=$mpipn\n"
	if($verbose > 0);
}

$errcnt++, warn "Error: Number of computational nodes must be > 0" if ($compnodes <= 0);

die "Abort: $errcnt error(s) were encountered : Some insane values were supplied" if ($errcnt > 0);

$ionppn = 1 if ($ionodes <= 0);
$iopes = $ionodes * $ionppn;

my $mdepth = $nppn;
my $iodepth = ($ionppn > 1) ? &rndup($nppn,$ionppn) : $nppn;

my $totalmpi = $nproc + $iopes;

my $mppwidth = $totnodes * $nppn;

&info();
&show_aprun();

&show_pbs();
&show_slurm();

sub info
{
    print "\n";
    print "# -----------------------------------------------------------------------\n";
    print "# Batch queueing system is PBS\n" if ($pbs);
    print "# Batch queueing system is SLURM\n" if ($slurm);
    print "# Total number of nodes to be allocated = $totnodes\n";
    print "# Total number of MPI-tasks (computational + I/O) = $totalmpi\n";
    print "# Hyper-threading is ",$ht ? "ON" : "OFF", "\n";
    print "# Forecast length is $ll\n" if ("$ll" ne "undef");
    print "# *** For computational nodes :\n";
    print "#   Number of nodes = $compnodes ",$master ? "of which one is a master-node\n" : " w/o master-node\n";
    print "#   Cores per node = $nppn\n";
    print "#   MPI-tasks per node = $mpipn",$master ? " (except on master-node there is just one)\n" : "\n";
    print "#   Depth per MPI-task = $depth",$master ? " (except for master full node is given)\n" : "\n";
    print "#   MPI-tasks alias NPROC = $nproc with NPROCX = $nprocx and NPROCY = $nprocy\n";
    print "#   OpenMP-tasks : env OMP_NUM_THREADS=$omp\n";
    print "# *** For I/O-nodes :\n";
    print "#   Total number of I/O-tasks (SAMIO_NUM_IOPES) = $iopes\n";
    print "#   MF I/O-server takes precedence (1=yes) ? $mfio\n";
    print "#   Number of I/O-nodes = $ionodes\n";
    print "#   MPI-tasks per node = $ionppn with depth of $iodepth\n";
    print "#   Calling fsync() before closing output files is ", $fsync ? "ON" : "OFF", "\n";
    print "# -----------------------------------------------------------------------\n";
    print "\n";
}

sub show_pbs
{
    if ($pbs) {
	print "### --- PBS --- ###\n";
	my $v = "${env}master=$master,nproc=$nproc,omp=$omp,depth=$depth,iopes=$ionodes:$ionppn,system=$system,j=$j,r=0";
	$v .= ",hugetlb=$hugetlb,fsync=$fsync,mfio=$mfio,loop=$loop,prof=$prof,tcmalloc=$tcmalloc,keep=$keep";
	$v .= ",ll=$ll" if ("$ll" ne "undef");
	$v =~ s/\s+//g;
	my @v = split(/,/,$v);
	my %v = ();
	for (@v) {
	    my ($key, $value) = split(/=/);
	    $v{$key} = "$value" if (defined($key) && defined($value));
	}
	$v = "";
	for my $key (sort keys %v) {
	    $v .= ",$key=$v{$key}";
	}
	$v =~ s/^,//;
	print "#!/bin/bash\n";
	print "#PBS -S /bin/bash\n";
#	print "#PBS -l mppwidth=$mppwidth\n"; # obsolete
#	print "#PBS -l mppnppn=$nppn\n";      # obsolete
	print "#PBS -l place=scatter:excl\n";
	print "#PBS -l select=${totnodes}:ncpus=${nppn_pbs}:mpiprocs=${nppn_pbs}\n";
	print "#PBS -q $queue\n";
	print "#PBS -l walltime=$time\n";
	my $s1 = substr($system,0,1); # 1st letter of the running system
	my $jn = "$s1$jobname";
	print "#PBS -N $jn\n";
	print "#PBS -j oe\n";
	print "#PBS -v '$v'\n";
	print "#PBS\n";
#	print "#---PBS -l mppnodect=$totnodes (read/only)\n"; # Not needed -- included already in -l select=<totnodes>:ncpus=...
	print "\n";
	$submit = 0 if (! -r "$jobfile");
#	my $cmd="qsub -l mppwidth=$mppwidth -l mppnppn=$nppn -q $queue -l walltime=$time \\\n"; # mppwidth & mppnppn now obsolete
	my $cmd="qsub -q $queue -l walltime=$time -l place=scatter:excl \\\n";
	$cmd .= "-l select=${totnodes}:ncpus=${nppn_pbs}:mpiprocs=${nppn_pbs} \\\n";
	$cmd .= "-v '$v' \\\n";
	$cmd .= "-N $jn -j oe $jobfile\n";
	if (!$submit) {
	    print "Suggested submission command :\n\n";
	    print "$cmd\n";
	}
	system("set -x; $cmd") if ($submit);
    }
}

sub show_slurm
{
    if ($slurm) {
	print "### --- SLURM --- ###\n";
	my $v = "master=$master nproc=$nproc omp=$omp depth=$depth iopes=$ionodes:$ionppn system=$system j=$j r=0";
	$v .= " hugetlb=$hugetlb fsync=$fsync mfio=$mfio loop=$loop prof=$prof tcmalloc=$tcmalloc keep=$keep";
	$v .= " ll=$ll" if ("$ll" ne "undef");
	my @v = split(/\s+/,$v);
	my %v = ();
	for (@v) {
	    my ($key, $value) = split(/=/);
	    $v{$key} = "$value" if (defined($key) && defined($value));
	}
	$v = "";
	for my $key (sort keys %v) {
	    $v .= " $key=$v{$key}";
	}
	$v =~ s/^\s+//;
	print "#!/bin/bash\n";
	print "#SBATCH -N $totnodes\n";
	print "#SBATCH --ntasks-per-node=$nppn\n";
	print "#SBATCH -p $queue\n";
	print "#SBATCH -t $time\n";
	my $s1 = substr($system,0,1); # 1st letter of the running system
	my $jn = "$s1$jobname";
	print "#SBATCH -J $jn\n";
	print "#SBATCH -o $jn.o%j\n";
	print "#SBATCH -e $jn.o%j\n";
	print "#SBATCH --exclusive\n";
	print "#SBATCH\n";
	print "\n";
	$submit = 0 if (! -r "$jobfile");
	my $cmd = "env $v \\\n";
	$cmd .= "sbatch -N $totnodes --ntasks-per-node=$nppn -p $queue -t $time -J $jn \\\n";
	$cmd .= "-o $jn.o%j -e $jn.o%j --exclusive $jobfile\n";
	if (!$submit) {
	    print "Suggested submission command :\n\n";
	    print "$cmd\n";
	}
	system("set -x; $cmd") if ($submit);
    }
}

sub show_aprun
{
    if ($aprun) {
	print "### --- APRUN-template --- ###\n";
	my $huge = ($hugetlb > 0) ? "-m${hugetlb}hs " : "";
	my $hugenv = ($hugetlb > 0) ? "HUGETLB_MORECORE=yes " : "";
	my $common = "/path/MASTERODB args -nproc $nproc";
	my $aff="";
	my $cc="-cc cpu -ss";
	if ("$system" eq "intel") {
	    $aff = "KMP_AFFINITY=none";
	    $cc = "-cc none";
	}
	print "env OMP_NUM_THREADS=$omp SAMIO_NUM_IOPES=$iopes $hugenv$aff \\\n";
	if ($master) {
	    my $nproc_m1 = $nproc - $master;
	    print "    aprun -q -j$j -r0 -n 1 -d $mdepth $cc -N 1 $huge$common : \\\n";
	    print "             -j$j -r0 -n $nproc_m1 -d $depth $cc $common";
	}
	else {
	    print "    aprun -q -j$j -r0 -n $nproc -d $depth $cc $huge$common";
	}
	if ($iopes > 0) {
	    print " : \\\n";
	    print "             -j$j -r0 -n $iopes -d $iodepth -N $ionppn env OMP_NUM_THREADS=1 $common\n";
	}
	else {
	    print "\n";
	}
	print "\n";
    }
}

sub rndup
{
    my ($x, $div) = @_;
    my $rc;
    if (defined($x) && defined($div) && $div > 0) {
	$rc = int(($x + $div - 1)/$div);
    }
    elsif (defined($x)) {
	$rc = $x;
    }
    else {
	$rc = 0;
    }
    return $rc;
}

sub most_squared
{
    my ($n) = @_;
    my ($nx, $ny) = (0,0);
    if (defined($n)) {
	my $s = int(sqrt($n));
	$s-- while ($s > 1 && $n % $s != 0);
	$nx = $s;
	$ny = int($n/$s);
    }
    return ($nx, $ny);
}

sub min
{
    my ($a, $b) = @_;
    my $rc = 0;
    if (defined($a) && defined($b)) {
	$rc = ($a < $b) ? $a : $b;
    }
    return $rc;
}

sub get_defaults
{
    my @argv = @_;
    my $file = "";

    for (@argv) {
	chomp;
	$verbose = 1, next if (m/^(verbose|-verbose|--verbose|-v)$/);
	next if (m/^-/ || m/=/);
	$file = "$_", last if (-r "$_");
    }

    if ( "$file" ne "" && -r "$file") {
	if (open(IN,"< $file")) {
	    my @lines = <IN>;
	    close(IN);
	    # PBS or SLURM ?
	    $pbs = $slurm = 0;
	    for (@lines) {
		chomp;
		$pbs = 1, $slurm = 0, last if (m/^\#\s*PBS\b/);
		$pbs = 0, $slurm = 1, last if (m/^\#\s*SBATCH\b/);
	    }
	    if ($pbs) {
		for (@lines) {
		    chomp;
		    last if (m/^\#\s*PBS\b\s*$/);
		    if (m/^\#\s*PBS\b/) {
			print STDERR "$_\n" if ($verbose > 1);
#			$nodes_pp = $1, next if ($nproc == 0 && m/^\#\s*PBS\s+-l\s*mppwidth=(\d+)/); # obsolete
#			$nppn_given = $1, next if ($nppn == 0 && m/^\#\s*PBS\s+-l\s*mppnppn=(\d+)/); # obsolete
			$time = "$1", next if ("$time" eq "undef" && m/^\#\s*PBS\s+-l\s*walltime=(\S+)/);
			$select = "$1", next if ("$select" eq "undef" && m/^\#\s*PBS\s+-l\s*select=(\S+)/);
			$queue = "$1", next if ("$queue" eq "undef" && m/^\#\s*PBS\s+-q\s*(\S+)/);
			$jobname = "$1", next if ("$jobname" eq "undef" && m/^\#\s*PBS\s+-N\s*(\S+)/);
			$env = "$1,", next if (m/^\#\s*PBS\s+-v\s*\'(\S+)\'/ || m/^\#\s*PBS\s+-v\s*\"(\S+)\"/);
		    }
		}
		if ($select ne "undef") {
		    $nodes_pp = $1 if ($nproc == 0 && $select =~ m/^\s*(\d+).*/);
		    $nppn_given = $1 if ($nppn == 0 && $select =~ m/^.*\bncpus=(\d+).*/);
		}
		if ("$env" ne "") {
		    my $v = "$env";
		    $v =~ s/\s+//g;
		    my @v = split(/,/,$v);
		    my @add = ();
		    for (@v) { # scan for the special case "iopes=<ionodes>[:<ionppn>]"
			my ($key, $value) = split(/=/);
			if (defined($key) && defined($value)) {
			    if ("$key" eq "iopes") {
				my ($a,$b) = split(/:/,$value);
				push(@add, "ionodes=$a") if (defined($a) && looks_like_number($a));
				push(@add, "ionppn=$b") if (defined($b) && looks_like_number($b));
			    }
			}
		    }
		    push(@v,@add);
		    for (@v) {
			my ($key, $value) = split(/=/);
			if (defined($key) && defined($value)) {
			    my $evalcmd;
			    if (looks_like_number($value)) {
				$evalcmd = "\$$key = $value";
			    }
			    else {
				$evalcmd = "\$$key = '$value'";
			    }
			    print STDERR "PBS -v env-evaluation of < $evalcmd >\n" if ($verbose > 0);
			    eval "$evalcmd";
			}
		    }
		}
	    }
	    elsif ($slurm) {
		for (@lines) {
		    chomp;
		    last if (m/^\#\s*SBATCH\b\s*$/);
		    if (m/^\#\s*SBATCH\b/) {
			print STDERR "$_\n" if ($verbose > 1);
			$nodes_pp = $1, next if ($nproc == 0 && m/^\#\s*SBATCH\s+-N\s*(\d+)/);
			$nppn_given = $1, next if ($nppn == 0 && m/^\#\s*SBATCH\s+--ntasks-per-node=(\d+)/);
			$time = "$1", next if ("$time" eq "undef" && m/^\#\s*SBATCH\s+-t\s*(\S+)/);
			$queue = "$1", next if ("$queue" eq "undef" && m/^\#\s*SBATCH\s+-p\s*(\S+)/);
			$jobname = "$1", next if ("$jobname" eq "undef" && m/^\#\s*SBATCH\s+-J\s*(\S+)/);
		    }
		}
	    }
	    $verbose = 0;
	    $jobfile = $file;
	} # if (open(IN,"< $file")) ...
    }
}
