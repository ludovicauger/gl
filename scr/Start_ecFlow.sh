# ecFlow startup script for Harmonie
# Ole Vignes, 15.12.2016

## Recover original HARMONIE system environment
if [ ! -s $ENV_SYSTEM ]; then
   echo "FATAL ERROR: HARMONIE system environment file $ENV_SYSTEM not found!"
   exit 1
fi
. $ENV_SYSTEM

## Check ECF_HOST and ECF_PORT have been set, and set whitelist and LOGNAME (latter for modules at ECMWF)
 
username=`id -nu`
ECF_PORT=${ECF_PORT?"FATAL ERROR: variable ECF_PORT must be set at this point, but it isn't"}
ECF_HOST=${ECF_HOST?"FATAL ERROR: variable ECF_HOST must be set at this point, but it isn't"}
ECF_LISTS=${ECF_LISTS:-$JOBOUTDIR/ecf.lists}
LOGNAME=${LOGNAME:-$USER}

## Checking if the server is running if not start it 
## Start with a clean environment via `env -i` or ssh and only set required variables, LOGNAME is required for succesfully loading some modules at ECMWF.

ecflow_client --port $ECF_PORT --host $ECF_HOST --ping || \
if [ "$ECF_HOST" = "$(hostname)" ]; then
  env -i USER=$USER HOME=$HOME PATH=$PATH ECF_PORT=$ECF_PORT ECF_HOST=$ECF_HOST ECF_LISTS=$ECF_LISTS LOGNAME=$LOGNAME ecflow_start.sh -d $JOBOUTDIR
else
  ${RSH-ssh} $ECF_HOST env PATH=$PATH ECF_PORT=$ECF_PORT ECF_HOST=$ECF_HOST ECF_LISTS=$ECF_LISTS ecflow_start.sh -d $JOBOUTDIR
fi

# Clear ECF_LOG
$HM_LIB/scr/Clear_ecf_log

## The default values are recovered from ecflow_start.sh 

cd $HM_DATA
echo "ecflow_client --port "$ECF_PORT" --host "$ECF_HOST" --begin" $EXP

## Delete suite before we launch it
 
ecflow_client --port $ECF_PORT --host $ECF_HOST --delete=force yes /$EXP || true

## Load and play the suite

ecflow_client --port $ECF_PORT --host $ECF_HOST --load=${PLAYFILE}.def
ecflow_client --port $ECF_PORT --host $ECF_HOST --begin $EXP

## Set up the server for the ecflow gui
 
echo 'connect:true' > $HOME/.ecflowrc/$username.options 
grep $username $HOME/.ecflowrc/servers || echo $username $ECF_HOST $ECF_PORT > $HOME/.ecflowrc/servers

## Start log server (should be externalized to Env_submit for ecgate-cca)

if [ "$COMPCENTRE" = "ECMWF" ]; then
  joboutdirh1=$(echo $JOBOUTDIR | sed 's/\/hpc//')
  ssh $ECF_LOGHOST start_logserver -d $joboutdirh1 -m $JOBOUTDIR:$joboutdirh1 -l $joboutdirh1/logsvr.log
fi 
