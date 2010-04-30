sub get_job
{

@tmp = split('/',shift) or die "No argument given to get_job \n" ;
$job = pop @tmp ;

############################
# Start of use definitions #
############################

# Define submission type

$submit_type ='#PBS' ;
$submit      = "qsub $jobfile-q";
$SMSHOST     = $ENV{ "HOST$host" };
$TARGETNODE  = $SMSHOST;

# Create default job with keywords
%scalar_job = (
        'NODES'     => $submit_type.' -l mppwidth=1,mppnppn=1',
        'WALLTIME'  => $submit_type.' -l walltime=00:10:00',
        'OUTPFILE'  => $submit_type.' -o '.$jobout,
        'OUTPUT'    => $submit_type.' -j oe',
        'NAME'      => $submit_type.' -N '.$job,
        'ZNPROC'   => 'export NPROC=1' ,
        'ZMPPEXEC' => 'export MPPEXEC="aprun -n 1"' ,
        'ZMPPGL'   => 'export MPPGL=""' ,
        'ZAAEMPTY'  => ''
    );


#
# Define the default parallell job
#

%par_job = %scalar_job ;
$par_job{'NODES'} = $submit_type.' -l mppwidth=4,mppnppn=2';
$par_job{'ZNPROC'} = 'export NPROC=4' ;
$par_job{'ZMPPEXEC'} = 'export MPPEXEC="aprun -n 4"' ;
 

#
# Build list of jobs
# Tasks not included in the list are by default background jobs
#

# Scalar jobs
@scalar_list = ('Make_gl','Make_monitor','Makegrib','Run_fldver','hir2ald','ClimateInter','Climate');

# Parallell jobs
@par_list    = ('Dfi','Forecast','Postpp');

%job_list    = () ;
&build_list() ;

#
# Make task specific changes
#

# Postpp
$job_list{'Postpp'}{'WALLTIME'} =  $submit_type.' -l walltime=00:05:00';
$job_list{'Postpp'}{'NODES'}    =  $submit_type.' -l mppwidth=2,mppnppn=2';
$job_list{'Postpp'}{'ZNPORC'}   =  'export NPROC=2';


##########################
# End of user definitions
##########################

 return &return_job($job) or return "# This is a background job";

} ;
