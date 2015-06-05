%comment
$Id: hosts.h 4860 2007-01-08 22:07:16Z towil $

hosts.h: how to define hosts, operating system, compile system, etc.
	If only OS and CS need to be changed (eg for crosscompilations),
        includes hostDescriptions.h :- should have been made before, by InitRun.pl
%end

# make the system known to this run
Env_system=%Env_system%		export Env_system
. $Env_system
SETENV=$HM_LIB/config-sh/PseudoEnvironment	export SETENV

#======================================================= cwd
cd $HM_DATA

%include <hostDescriptions.h>
%include <config_exp.h>
%include <config_updated.h>
