#!/usr/bin/perl

use strict;
use warnings;
use File::Basename;

my $in_ifs_stat = 0;
my $flushed = 1;
my $runpath = "/dev/null";
my ($fchour, $initim, $total, $maxts, $corespernode, $maxnodes) = (0, 0, 0, 360, 20, 172);

# Create CSV file
open(OUT,"| sed 's/,/\\t/g'");
printf(OUT "system,label,%%-mach,nnodes,ncores,master,ionodes,ionppn,numiot,mpi,omp,nprocx,nprocy,fchour,depth,j,r,initim,total,avgts,est54h,hhmmss,runpath\n");
close(OUT);

my $totcol = 21;
open(OUT,"| sed 's/,/\\t/g; s/\\./,/g; s/ZZZZ/./g;' | sort -n --key=$totcol,$totcol | uniq");

my @files = ();
for (@ARGV) {
    my $file = $_;
    push(@files, $file) if ( -f  $file);
}

my $count = 0;
for my $file (@files) {
    open(IN,"< $file");
    my @in = <IN>;
    close(IN);
    my $IS_ifs_stat = ($file =~ m%/ifs[.]stat$%);
    my $dirname = basename(dirname($file));
    for (@in) {
	chomp;
	next if (m/^[+]\s+tail/);
	if ($IS_ifs_stat || m%head\b.*\s+(\S+)/ifs[.]stat%) {
# echo gnu.L.N37.m1.IO8.MPIxOMP_320x2.g_16x20.io4_2.h06.j1.r0.none.100224.sdb | awk -F. '{for(i=1;i<=NF;++i) print $i}'
	    &flush();
	    $runpath = $IS_ifs_stat  ? "$dirname" : "$1";
	    $IS_ifs_stat = 0;
	    my @x = split(/[.]/,$runpath);
	    $runpath =~ s/[.]/ZZZZ/g;
	    my $cnt = 0;
	    my ($system, $label, $nnodes, $ncores, $master, $numiot) = ("unknown", "??", 0, 0, 0, 0);
	    my ($mpi, $omp, $nprocx, $nprocy, $ionodes, $ionppn) = (0, 0, 0, 0, 0, 0);
	    my ($depth, $jopt, $ropt) = (0, 1, 0);
	    $fchour = 0;
	    for (@x) {
		last if (++$cnt > 12);
		if ($cnt == 1) { $system = $_; }
		elsif ($cnt == 2) { $label = $_; }
		elsif (m/^N(\d+)$/) { $nnodes = $1; }
		elsif (m/^m(\d+)$/) { $master = $1; }
		elsif (m/^IO(\d+)$/) { $numiot = $1; }
		elsif (m/^mfio(\d+)$/) { $numiot = -$1; } # negative value denotes that NPROC_IO = abs(value) in MF I/O server mode
		elsif (m/^MPIxOMP_(\d+)x(\d+)$/) { $mpi = $1; $omp = $2; }
		elsif (m/^g_(\d+)x(\d+)$/) { $nprocx = $1; $nprocy = $2; }
		elsif (m/^io(\d+)_(\d+)$/) { $ionodes = $1; $ionppn = $2; $ionppn = 0 if ($ionodes <= 0); }
		elsif (m/^h[0]*(\d+)$/) { $fchour = $1; }
		elsif (m/^d(\d+)$/) { $depth = $1; }
		elsif (m/^j(\d+)$/) { $jopt = $1; }
		elsif (m/^r(\d+)$/) { $ropt = $1; }
	    }
	    $maxts = ($fchour > 0) ? $fchour * 60 : 360;
	    $depth = $omp if ($depth == 0);
	    $ncores = ($nnodes * $corespernode) / $jopt;
	    my $prcmach = 100.0 * ($nnodes / $maxnodes);
	    printf(OUT "$system,$label,%.0f,$nnodes,$ncores,$master,$ionodes,$ionppn,$numiot,$mpi,$omp,$nprocx,$nprocy,$fchour,$depth,$jopt,$ropt",$prcmach);
	    $initim = $total = 0;
	    $flushed = 0;
	    $in_ifs_stat = 1;
	}
	elsif ($in_ifs_stat && m/^\s+\d+:/) {
#egrep '((CNT0|SAMIOEND)[ ]+360|0AAX00000|head.*ifs.stat)' omp_1/scanall.640.640x1 |less
# 09:10:18 0AAA00AAA STEPO       17     0.439    0.439    0.439      0:49      0:49 0.10573819173494E-03    2560GB       1MB
#     0       1        2          3       4        5        6          7         8    9                      10          11
	    s/^\s+//;
	    my @x = split(/\s+/);
	    my $key1 = $x[1];
	    my $key2 = $x[2];
	    my $ts  = $x[3];
	    my $tim = $x[8];
	    my @tim = split(/:/,$tim);
	    my $wt = $tim[0] * 60 + $tim[1]; 
	    my $mem = $x[10];
	    my $stk = $x[11];
	    if ($ts == $maxts && ($key2 eq "CNT0" || $key2 eq "SAMIOEND")) {
		$total = $wt;
	    }
	    elsif ($initim == 0 && $key1 eq "0AAX00000") {
		$initim = $wt;
	    }
	}
	else {
	    &flush();
	    $in_ifs_stat = 0;
	}
    }
    &flush();
    $in_ifs_stat = 0;
}

close(OUT);

sub flush {
    return if ($flushed);
    my $avgts = ($total - $initim) / (1.0 * $maxts);
    my $est54h = ($fchour > 0) ? int($initim + (54.0/(1.0 * $fchour)) * ($total - $initim) + 0.5) : 0;
    my $mm = int($est54h/60.0);
    my $hh = int($mm/60.0);
    $mm %= 60;
    my $ss = $est54h % 60;
    printf(OUT ",%d,%d,%.3f,%d,=\"%d:%2.2d:%2.2d\",=\"%s\"\n",$initim,$total,$avgts,$est54h,$hh,$mm,$ss,$runpath);
    $flushed = 1;
}
