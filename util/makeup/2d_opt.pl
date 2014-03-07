#!/usr/bin/perl

use strict;
use warnings;

my ($min_nodes, $max_nodes) = (1, 172);
my ($nn, $nx, $ny, $mpi, $omp, $ncores, $NNact, $NCres, $nprocx, $nprocy, $mpiact);
my $nppn = 20;
my @omplist = (1,2,5,10);
my %seen = ();

printf("%9s %9s %9s %9s %9s %9s %9s %9s %9s %9s %9s %9s",
       "#Nodes", "~NPROCX", "~NPROCY", "~MPI#", "OMP#", "#Cores", "#NNact", "#NCres", "=NPROCX", "=NPROCY", "Diff", "=#MPI");

for $nn ($min_nodes .. $max_nodes)
{
    my $cnt = 0;
    for $omp (@omplist)
    {
	my $ncavail = $nn*$nppn;
	$ny = $nx = int(sqrt($ncavail/$omp));
	$mpi = $nx * $ny;
	$ncores = $mpi * $omp;
	$NNact = int(($ncores + $nppn - 1)/$nppn);
	$NCres = $NNact * $nppn;
	my $n = $ncavail / $omp;
	my $s = int(sqrt($n));
	--$s while ($s > 1 && $n%$s != 0);
	$nprocx = $s;
	$nprocy = int($n/$s);
	my $diff = (100.0*($nprocy - $nprocx))/$nprocy;
	$mpiact = $nprocx * $nprocy;
#tmp=$(echo "$NPES" | awk '{n=$1;s=int(sqrt(n));while(s>1 && n%s!=0)--s;print s":"int(n/s)}')
#export NPROCX=$(echo "$tmp" | cut -d: -f1) # smaller
#export NPROCY=$(echo "$tmp" | cut -d: -f2) # bigger
	my $key = "$mpi,$omp,$nprocx,$nprocy,$mpiact";
	if (!defined($seen{$key})) {
	    printf("\r\n%9d %9d %9d %9d %9d %9d %9d%s %8d %9d %9d %8.2f%% %8d%s",
		   $nn, $nx, $ny, $mpi, $omp, $ncores, $NNact,
		   ($NCres == $ncores) ? "=" : ($NNact == $nn) ? "*" : " ",
		   $NCres,$nprocx,$nprocy,$diff,$mpiact,
		   ($mpi == $mpiact) ? "=" : " ");
#	    $seen{$key} = 1;
	    ++$cnt;
	}
    }
#    printf("\tfound %d\r\n",$cnt) if ($cnt > 0);
    printf("\r\n");
}
