## -*- cperl -*-
sub get_job {

use POSIX;
use List::Util qw(min);

@tmp = split('/',shift) or die "No argument given to get_job \n" ;
$job = pop @tmp ;
$job_name= $ENV{EXP} . ':' . $job;
%PREFIX = ( 'prod' => 'm', 'test' => 'T', 'preop' => 'X', '' => 'U' );
if ( $ENSMBR >= 0 ) {
  $job_name = sprintf "%s%d:%s", $PREFIX{$ENV{'MEPS_VERSION'}}, $ENSMBR, $job;
}

############################
# Start of user definitions #
############################

# Define submission type

$submit_type ='#SBATCH' ;
$submit      = "/usr/bin/sbatch $jobfile-q";
$SMSHOST     = $ENV{ "HOST$host" };
$TARGETNODE  = $SMSHOST;

my $is_cooper = ($ENV{USER} eq 'cooper');
my $is_forecast = ($ENV{USER} eq 'metno_op');
my $is_priuser = ( $is_cooper || $is_forecast );
my $is_production = ( $ENV{'MEPS_VERSION'} eq 'prod' || $ENV{'MEPS_VERSION'} eq 'preop' );
my $is_preop= ( $ENV{'MEPS_VERSION'} eq 'preop' );
my $is_control = ($ENSMBR == 0);
my $is_arome_ctl = ($ENSMBR == 0);
my $is_alaro_ctl = 0;
#
# SETTINGS
#

$ompthreads=1;
##Forecast
$ompth_fc = 2;
# use hyper-threading iff omp_threads > 1
$tpn_fc = ( $ompth_fc == 1 ? 16 : int(32/$ompth_fc) );

##Screening and minimization
##$ompth_min = 16;
$ompth_min = 1;

$ompth_1nod = 16;

# Number of processors and pools
if ( $is_arome_ctl ) {
  if ( $is_production ) {
    if ( $is_preop ){
      $nprocx=12;
      $nprocy=16;
    }else{
      $nprocx=12;
      $nprocy=16;
    }
  }else{
    $nprocx=6;
    $nprocy=10;
  }
}elsif ( $is_alaro_ctl ) {  ## not used
  if ( $is_production ) {
    $nprocx=16;
    $nprocy=33;
  }else{
    $nprocx=4;
    $nprocy=7;
    $nprocy=8 if ($job eq "Dfi");
  }
}else{
  if ( $is_production ) {
    $nprocx=12;
    $nprocy=16;
  }else{
    $nprocx=4;
    $nprocy=7;
 }
}
if ( $ENV{IO_SERVER} eq 'yes' ) {
  $nproc_io=$tpn_fc;  # always 1 node
} else {
  $nproc_io=0;
}
$nproc = $nprocx * $nprocy ;
$maxtasks=16 ;
$ntasks=16 ;

if ( $job eq "Forecast" ) {
  if ( $nproc + $nproc_io < $maxtasks ) { $ntasks=$nproc + $nproc_io ; } ;
} else {
  if ( $nproc < $maxtasks ) { $ntasks=$nproc ; } ;
}

$nnode_fc = ceil( ($nprocx*$nprocy + $nproc_io) / $tpn_fc);

if ( $is_production ) {
  $nnode_min = 8;
}else{
  $nnode_min= 1;
}
$npools = $nnode_min*$ntasks;

# Canari pools, could be different
if ( $is_production ) {
  $npools_canari= 128;
}else{
  $npools_canari= 16;
}
$npools_canari = $nproc if ( $npools_canari > $nproc );
$nodes_canari= ceil($npools_canari / $maxtasks );

%backg_job= (
  'ZEMPTY'     => '',
  'BACKGROUND' => '1',
  'SUBMIT'     => "$jobfile-q > $jobout 2>&1 &",
  'KILL'       => 'KillPid $$',
  'SMSHOST'    => $ENV{HOST0},
  'HOST'       => '0',
  'ZOMP_NUM_THREADS' => 'export OMP_NUM_THREADS=1',
);


# Create default job with keywords
%scalar_job = (
   'BACKGROUND'      => '0',
   'SUBMIT'          => $submit,
   'SMSHOST'         => $ENV{HOST0},
   'HOST'            => '0',
   ##'RISK'            => $submit_type.' --qos=risk',
   'NODES'           => $submit_type.'  -N 1',
   'SHARED'          => $submit_type.' --exclusive',
   'TASKS_PER_NODE'  => $submit_type.' --ntasks-per-node=1',
   'NTPC'            => $submit_type.' --ntasks-per-core=1',
   'WALLTIME'        => $submit_type.'  -t 00:30:00',
   'OUTFILE'         => $submit_type.'  -o '.$jobout,
   'ERRFILE'         => $submit_type.'  -e '.$jobout,
   'NAME'            => $submit_type.'  -J '.$job,
   'KILL'            => 'scancel $SLURM_JOB_ID',
   'ZNPROC'          => 'export NPROC=1' ,
   'ZNPROCX'         => 'export NPROCX=1' ,
   'ZNPROCY'         => 'export NPROCY=1' ,
   'ZNPOOLS'         => 'export NPOOLS='.$npools ,
   'ZMPPEXEC'        => 'export MPPEXEC="mpprun"' ,
   'ZMPPGL'          => 'export MPPGL=""' ,
   'ZOMP_NUM_THREADS' => 'export OMP_NUM_THREADS=1',
   'ZAAEMPTY'        => '',
);

#
# Define the default parallell job
#
%par_job = %scalar_job ;

$par_job{'TASKS_PER_NODE'}  = $submit_type.' --ntasks-per-node='.$ntasks,
$par_job{'WALLTIME'}        = $submit_type.'  -t 00:50:00',
$par_job{'ZNPROC'}          = 'export NPROC='.$nproc ;
$par_job{'ZNPROCX'}         = 'export NPROCX='.$nprocx ;
$par_job{'ZNPROCY'}         = 'export NPROCY='.$nprocy ;
$par_job{'ZKMP_AFFINITY'}   = 'export KMP_AFFINITY=disabled';
$par_job{'ZKMP_STACKSIZE'}  = 'export KMP_STACKSIZE=128m';
$par_job{'ZKMP_DET_RED'}    = 'export KMP_DETERMINISTIC_REDUCTION=1';
$par_job{'ZOMP_NUM_THREADS'} = 'export OMP_NUM_THREADS='.$ompthreads;
##$par_job{'ZMPI1'}           = 'export I_MPI_DEBUG=6';
##$par_job{'ZMPI2'}           = 'export I_MPI_JOB_FAST_STARTUP=no';
##$par_job{'ZMPI3'}           = 'export I_MPI_JOB_SIGNAL_PROPAGATION=yes';
##$par_job{'ZMPI4'}           = 'export I_MPI_ABORT_SIGNAL=15';
$par_job{'ZMPI1'}           = 'export I_MPI_HYDRA_PMI_CONNECT=alltoall';
$par_job{'ZMPI2'}           = 'export I_MPI_ADJUST_ALLREDUCE=6';
$par_job{'ZMPI3'}           = 'export I_MPI_ADJUST_BARRIER=1';
$par_job{'ZMPI4'}           = 'export I_MPI_ADJUST_ALLTOALLV=2';
$par_job{'ZMEM1'}           = 'export MALLOC_MMAP_MAX_=0';
$par_job{'ZMEM2'}           = 'export MALLOC_TRIM_THRESHOLD_=-1';
$par_job{'ZMKL1'}           = 'export MKL_CBWR=COMPATIBLE';
$par_job{'ZMKL2'}           = 'export MKL_NUM_THREADS=1';
$par_job{'ZZJOBINFO'}       = 'echo "==> JobID:$SLURM_JOB_ID, nodes:$SLURM_JOB_NUM_NODES, ' .
  'tasks_per_node:$SLURM_NTASKS_PER_NODE, tasks_per_core:$SLURM_NTASKS_PER_CORE, nodelist:$SLURM_NODELIST"';

#
# Build list of jobs
#
# The default list should contain the word 'default'
# Jobs deviating from default has to be defined as well
#

@backg_list = ('FirstGuess','Listen','Prepare_cycle','Boundary_strategy','ExtractBD',
	      'Fetch_assim_data','Archive_odb','Archive_mars','CollectLogs','Tar_vfld',
	      'Field_monitor','SaniDisk','LogProgress','Wrapup') ;

# Scalar jobs
@scalar_list = ('default','Build_rootpack','Listen4Postpp','Fldextr',
	        'Climate','Prepare_pgd_fa','Prepare_pgd_lfi','Addsurf',
	        'OI_main','gl_bd','LBCn_all','Makeup_configure','Fldextr_all','PertAna','Pertdia');

# Parallell jobs
@par_list    = ('Makeup','Dfi','Forecast','Minim','Screening','Canari','Postpp',
                'gl_bd','Listen2file','4DVprolog','4DVscreen','4DVminim','4DVtraj',
                'TL_test','AD_test','Prep_ini_surfex',
                'Bator','Bator_conv_sfc','Bator_conv',
                'Bator_sevb','Bator_amsua','Bator_amsub',
                'Bator_atms','Bator_iasi','Bator_paob',
                'Bator_ascat','Bator_radar','Bator_gpsro',
                'fph2l','fpl2h_fg','fpl2h_an','obsmon_stat_sfc','obsmon_stat_ecma','obsmon_stat_ccma');


# Create the full list of jobs
%job_list = () ;
&build_list(('backg','scalar','par')) ;


#
# Make task specific changes
#
for my $task ( 'Forecast', 'Dfi' ) {
  $job_list{$task}{'ZNPROC_IO'} = 'export NPROC_IO='.$nproc_io;
  $job_list{$task}{'NODES'}     = $submit_type.'  -N '.$nnode_fc;
  $job_list{$task}{'TASKS_PER_NODE'} = $submit_type.' --ntasks-per-node='.$tpn_fc;
  $job_list{$task}{'ZOMP_NUM_THREADS'} = 'export OMP_NUM_THREADS='.$ompth_fc;
  $job_list{$task}{'ZDR_HOOK_IGNORE_SIGNALS'} = 'export DR_HOOK_IGNORE_SIGNALS=8' ;
  $job_list{$task}{'ZDR_HOOK_OPT'} = 'export DR_HOOK_OPT=prof'; 
  $job_list{$task}{'ZDR_HOOK_PROFILE'} = 'export DR_HOOK_PROFILE=drhook.prof.%d';
  if ($ompth_fc > 1) {
    $job_list{$task}{'ZMPI5'}         = 'export I_MPI_PIN_DOMAIN=omp:compact';
    $job_list{$task}{'ZKMP_AFFINITY'} = 'export KMP_AFFINITY="granularity=thread,scatter"';
    ## turn on hyper-threading
    $job_list{$task}{'NTPC'} = $submit_type.' --ntasks-per-core=2';
  } else {
    $job_list{$task}{'ZMPI5'}         = 'export I_MPI_PIN_PROCESSOR_LIST=0-15';
    $job_list{$task}{'ZKMP_AFFINITY'} = 'export KMP_AFFINITY="disabled"';
  }
}

$job_list{'Listen'}{'ZNPROC_IO'}   = 'export NPROC_IO='.$nproc_io;
$job_list{'Listen'}{'ZMPPGL'}   = 'export MPPGL="mpprun -np 1"';

$job_list{'Build_rootpack'}{'WALLTIME'}        = $submit_type.'  -t 5:00:00';
$job_list{'Build_rootpack'}{'NODES'}           = $submit_type.'  -N 1';
$job_list{'Build_rootpack'}{'TASKS_PER_NODE'}  = $submit_type.' --ntasks-per-node='.$maxtasks;
$job_list{'Build_rootpack'}{'ZGMK_THREADS'}    = 'export GMK_THREADS='.$maxtasks;
$job_list{'Build_rootpack'}{'ZNPROC'}          = 'export NPROC='.$maxtasks;

$job_list{'Prep_ini_surfex'}{'NODES'}   = $submit_type.' -N 1';
$job_list{'Prep_ini_surfex'}{'TASKS_PER_NODE'}  = $submit_type.' --ntasks-per-node=1';
$job_list{'Prep_ini_surfex'}{'ZNPROC'}   = 'export NPROC=1';
$job_list{'Prep_ini_surfex'}{'ZNPROCX'}  = 'export NPROCX=1';
$job_list{'Prep_ini_surfex'}{'ZNPROCY'}  = 'export NPROCY=1';
$job_list{'Prep_ini_surfex'}{'ZOMP_NUM_THREADS'} = 'export OMP_NUM_THREADS='.$ompth_1nod;
$job_list{'Prep_ini_surfex'}{'ZKMP_AFFINITY'}   = 'export KMP_AFFINITY=compact';
$job_list{'Prep_ini_surfex'}{'ZI_MPI_PIN_DOMAIN'}   = 'export I_MPI_PIN_DOMAIN=omp:platform';

$job_list{'Listen4Postpp'}{'ZNPROCX'}  = 'export NPROCX=1' ;
$job_list{'Listen4Postpp'}{'ZNPROCY'}  = 'export NPROCY=32' ;
$job_list{'Listen4Postpp'}{'ZNPROC'}   = 'export NPROC=32' ;
$job_list{'Listen4Postpp'}{'NODES'}    = $submit_type.'  -N 2';
$job_list{'Listen4Postpp'}{'TASKS_PER_NODE'} = $submit_type.' --ntasks-per-node='.$maxtasks;

# Makeup
$job_list{'Makeup'}{'NODES'}             = $submit_type.' -N 1';
$job_list{'Makeup'}{'TASKS_PER_NODE'}    = $submit_type.' --ntasks-per-node='.$maxtasks;
$job_list{'Makeup'}{'ZNPROC'}            = 'export NPROC='.$maxtasks;

# Change timing
$job_list{'Listen4Postpp'}{'WALLTIME'}   = $submit_type.'  -t 3:30:00';
$job_list{'Listen2file'}{'WALLTIME'}     = $submit_type.'  -t 3:30:00';
$job_list{'Listen'}{'WALLTIME'}          = $submit_type.'  -t 3:30:00';
$job_list{'Forecast'}{'WALLTIME'}        = $submit_type.'  -t 3:30:00';
$job_list{'Climate'}{'WALLTIME'}         = $submit_type.'  -t 2:00:00';
$job_list{'Makeup'}{'WALLTIME'}          = $submit_type.'  -t 3:00:00';
$job_list{'Makeup_configure'}{'WALLTIME'}= $submit_type.'  -t 1:30:00';
$job_list{'Prepare_pgd_fa'}{'WALLTIME'}  = $submit_type.'  -t 2:00:00';
$job_list{'Prepare_pgd_lfi'}{'WALLTIME'} = $submit_type.'  -t 2:00:00';
$job_list{'Prep_ini_surfex'}{'WALLTIME'} = $submit_type.'  -t 2:00:00';
$job_list{'Prepare_pgd_fa'}{'FAT_NODE'}  = $submit_type.'  -C fat';
$job_list{'Prepare_pgd_lfi'}{'FAT_NODE'} = $submit_type.'  -C fat';
$job_list{'Archive_mars'}{'WALLTIME'}    = $submit_type.'  -t 1:00:00';
$job_list{'Canari'}{'WALLTIME'}          = $submit_type.'  -t 2:00:00';

# Environment variables settings
$job_list{'Listen2file'}{'ZLISTENER_MAXPIDS'} = 'export LISTENER_MAXPIDS=3';
$job_list{'Listen2file'}{'ZMPPEXEC'}          = 'export MPPEXEC="mpprun -np 1"';
$job_list{'Listen2file'}{'ZOMP_NUM_THREADS'}  = 'export OMP_NUM_THREADS=10';
$job_list{'Listen2file'}{'NTPC'}              = $submit_type.' --ntasks-per-core=2';


# Set NPOOLS correctly
$job_list{'FirstGuess'}{'ZNPOOLS'}         = 'export NPOOLS='.$npools ;
for $task ( 'Bator','Bator_conv_sfc','Bator_conv',
            'Bator_sevb','Bator_amsua','Bator_amsub',
            'Bator_atms','Bator_iasi','Bator_paob',
            'Bator_ascat','Bator_radar','Bator_gpsro' ){
    $job_list{$task}{'ZNPOOLS'}          = 'export NPOOLS='.$npools ;
    $job_list{$task}{'ZNPOOLS_CANARI'}   = 'export NPOOLS_CANARI='.$npools_canari ;
    $job_list{$task}{'NODES'}            = $submit_type.'  -N 6';
    $job_list{$task}{'TASKS_PER_NODE'}   = $submit_type.' --ntasks-per-node=1';
    $job_list{$task}{'ZMPPEXEC'}         = 'export MPPEXEC="mpprun -np 1"';
}

# Canari runs with less pools/cores
$job_list{'Canari'}{'NODES'}           = $submit_type.'  -N '.$nodes_canari;
$job_list{'Canari'}{'ZNPROC'}          = 'export NPROC='.$npools_canari;
$job_list{'Canari'}{'ZNPROCX'}         = 'export NPROCX=1';
$job_list{'Canari'}{'ZNPROCY'}         = 'export NPROCY='.$npools_canari ;
$job_list{'Canari'}{'ZNPOOLS'}         = 'export NPOOLS='.$npools_canari ;

# Variational jobs are 1D
#
for $task ( 'Screening','Minim','4DVscreen','4DVminim','4DVtraj') {
  $job_list{$task}{'NODES'}        = $submit_type.'  -N '.$nnode_min;
  $job_list{$task}{'ZNPOOLS'}      = 'export NPOOLS='.$npools ;
  $job_list{$task}{'ZNPROC'}       = 'export NPROC='.$npools;
  $job_list{$task}{'ZNPROCX'}      = 'export NPROCX=1';
  $job_list{$task}{'ZNPROCY'}      = 'export NPROCY='.$npools ;
  $job_list{$task}{'ZMPI5'}        = 'export I_MPI_PIN_PROCESSOR_LIST=0-15';
} 

$job_list{'4DVtraj'}{'ZMPPEXEC_CONV'}      = 'export MPPEXEC_CONV="mpprun -n 1"' ;

for $task ( '4DVprolog','fpl2h_fg','fpl2h_an' ) {
  $job_list{$task}{'NODES'}           = $submit_type.'  -N 1';
  $job_list{$task}{'TASKS_PER_NODES'} = $submit_type.' --ntasks-per-node=16',
  $job_list{$task}{'WALLTIME'}        = $submit_type.'  -t 00:50:00',
  $job_list{$task}{'ZNPROC'}          = 'export NPROC=16' ;
  $job_list{$task}{'ZNPROCX'}         = 'export NPROCX=1' ;
  $job_list{$task}{'ZNPROCY'}         = 'export NPROCY=16' ;
} 

# Addsurf
$job_list{'Addsurf'}{'ZMPPEXEC'}          = '' ;

# OpenMP
for $task ( 'OI_main','gl_bd','Fldextr','4DVprolog_surfex' ) {
 $job_list{$task}{'ZOMP_NUM_THREADS'}  = 'export OMP_NUM_THREADS='.$ompth_1nod;
 $job_list{$task}{'ZKMP_STACKSIZE'}    = 'export KMP_STACKSIZE=128m';
}

for $task ( 'LBCn_all','Fldextr_all' ) {
  $job_list{$task}{'NODES'} = $submit_type.' -N '.min($LL,$ENV{NBDMAX},25);
  $job_list{$task}{'TASKS_PER_NODE'} = $submit_type.' --ntasks-per-node='.$ntasks;
  $job_list{$task}{'ZOMP_NUM_THREADS'}  = 'export OMP_NUM_THREADS='.$ompth_1nod;
  $job_list{$task}{'ZKMP_STACKSIZE'}    = 'export KMP_STACKSIZE=128m';
}
$job_list{'Listen2file'}{'NODES'}   = $submit_type.' -N '.&Env('MAKEGRIB_LISTENERS',$ENSMBR);
$job_list{'PertAna'}{'ZOMP_NUM_THREADS'}  = 'export OMP_NUM_THREADS='.$ompth_1nod;
$job_list{'PertAna'}{'ZKMP_STACKSIZE'}    = 'export KMP_STACKSIZE=128m';
my $bdint = $ENV{PERTDIA_BDINT} || 1;
$job_list{'Pertdia'}{'NODES'} = $submit_type.' -N '.int(1 + $LL/$bdint);
$job_list{'Pertdia'}{'TASKS_PER_NODE'} = $submit_type.' --ntasks-per-node='.$ntasks;

# Set parallell obsmon tasks
$job_list{'obsmon_stat_sfc'}{'ZOBSMON_MAXPIDS'}   = 'export OBSMON_MAXPIDS=16';
$job_list{'obsmon_stat_sfc'}{'NODES'} = $submit_type.' -N 1';
$job_list{'obsmon_stat_ecma'}{'ZOBSMON_MAXPIDS'}   = 'export OBSMON_MAXPIDS=12';
$job_list{'obsmon_stat_ecma'}{'NODES'} = $submit_type.' -N 10';
$job_list{'obsmon_stat_ccma'}{'ZOBSMON_MAXPIDS'}   = 'export OBSMON_MAXPIDS=16';
$job_list{'obsmon_stat_ccma'}{'NODES'} = $submit_type.' -N 5';


##########################
# End of user definitions
##########################

 return &return_job($job) or return "# This is a background job";

}

########################################
########################################
########################################
sub return_job
{
    my $tmp ;
    $family = shift ;

    unless ( exists $job_list{$family} ) { $family = 'default'; } ;

    $submit  = $job_list{$family}{'SUBMIT'};
    $host    = $job_list{$family}{'HOST'};
    $smshost = $job_list{$family}{'SMSHOST'};
    $kill    = $job_list{$family}{'KILL'};

    for $role ( sort keys %{ $job_list{$family} } ) {
       unless ( $role =~ /HOST/ || $role eq 'BACKGROUND'
		|| $role eq 'SUBMIT' || $role eq 'KILL' ) {
          $tmp .= "$job_list{$family}{$role} \n";
       }
    }

    return ($tmp,$submit,$host,$smshost,$kill);
}
########################################
########################################
########################################
sub build_list
{

 foreach $f ( @_) {

    $my_list = $f."_list";
    $my_job  = $f."_job";

    foreach $job ( @${my_list} ) {
      for my $key ( keys %${my_job} ) {
        $job_list{$job}{$key} = ${${my_job}}{$key} ;
      }
    }

 }

}

1;
