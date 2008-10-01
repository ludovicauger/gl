%comment
$Id: hosts.h 4860 2007-01-08 22:07:16Z towil $

hosts.h: how to define hosts, operating system, compile system, etc.
	TARGETNODE: host name of machine for which to compile or
		link, as it is known on SMSNODE
	If only OS and CS need to be changed (eg for crosscompilations),
        includes hostDescriptions.h :- should have been made before, by InitRun.pl
%end

TARGETNODE=%TARGETNODE%	export TARGETNODE

# make the system known to this run
Env_system=%Env_system%		export Env_system
. $Env_system
SETENV=$HM_LIB/config-sh/PseudoEnvironment	export SETENV

[ "%R_HOST%" -a "%SRC_DIR%" ] &&
{  SRC_R_HOST=`( SMSHOST=$%R_HOST% bvn=5.1.2; . ./$Env_system; echo $%SRC_DIR% )`
   R_HOST=%R_HOST%
   export R_HOST SRC_R_HOST
}

#======================================================= cwd
cd $HM_DATA

%include <hostDescriptions.h>
%include <config_exp.h>
%include <config_updated.h>
