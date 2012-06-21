SUBROUTINE CONTROL_SSA

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMIODSSA, ONLY : NULOUT, NDEVNULL
USE YOMSSA
USE YOMSUR   , ONLY : RMXHSG
USE YOMSST   , ONLY : LSSMIDATA, LSSTNMC,NSSMIDATES,LFGCHECK1,LICENMC
use yomiod,only : nout, namlis, nstderr
use strhandler, only : toupper
USE yomvar, only : NUPTRA  ! From IFS modules

IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "setlim.h"
#include "setnum.h"
#include "setnmb.h"
#include "setcomssa.h"
#include "inisnw.h"
#include "init2m.h"
#include "snow_analysis.h"
#include "t2m_analysis.h"
#include "fdb_output.h"
#include "memory_usage.h"
#include "feedback.h"
#include "plotdata.h"
#include "print_nml.h"
#include "print_summary.h"
#include "setup_obsort.h"
#include "finish_obsort.h"
END INTERFACE

#include "namssa.h"

INTEGER_M :: myproc, nproc, nprocA, nprocB
INTEGER_M :: iret, communicator
logical LL_open_logfile, LL_use_lib_option
logical LL_parallel_proc, LL_close_logfile
logical LL_use_odb
character(len=10) CLdbname

!-----------------------------------------------------------------------
!**   Timer
INTEGER_M :: t1, t2, iusrcl, info
INTEGER_M :: ts, te
external iusrcl
REAL_H :: timediff
timediff(t1,t2) = dble(t2-t1)/1000.0_JPRB


!**   Start timer


t1 = iusrcl()


!**    Preset some variables before starting up


NSTDERR = 0
NOUT = 9
call util_cgetenv('PARALLEL_LOGFILE','-',C_logfile,iret)


!**   Initialize message passing parallel processing and open logfile



!--   Input parameters
LL_open_logfile   = .TRUE.
LL_use_lib_option = .TRUE.
LL_parallel_proc  = .TRUE.

!--   Set some values for NPROCA & NPROCB.
!     setup_obsort() will resolve us the proper values 
!     from corresponding UNIX-environment variables

NPROCA = 1
NPROCB = 1

!--   16/8/98 by Sami Saarinen: Due to setup_obsort() changes.
myproc = 1
nproc  = 1
!--   End of changes

CALL setup_obsort(&
     &LL_open_logfile, LL_use_lib_option, LL_parallel_proc,&
     &NOUT, C_logfile,&
     &nprocA, nprocB,&
     &myproc, nproc, communicator,&
     &iret)

if (iret /= 0) then
  WRITE(nstderr,*)&
   &'CONTROL_SSA: Problems to initialize the OBSORT-environment'
  call endrun
endif

if (nproc /= 1) then
  WRITE(nstderr,*)&
   &'CONTROL_SSA: Surface and Screen-level Analysis '//&
   &'is not designed to use message passing'
  call endrun
endif


!**   Initialize variables


call SETNUM
call SETNMB
call SETLIM
call SETCOMssa

open(NDEVNULL, file='/dev/null', status='unknown')


!**   Read NAMELIST and check validity of some of its variables


call PRINT_NML(NULOUT, 'Default NAMSSA')

write(NULOUT,*)'Opening NAMELIST-file "'//trim(adjustl(C_namlis))//'"'

open(NAMLIS, file=trim(adjustl(C_namlis)),status='old',position='rewind')
read(NAMLIS,nml=NAMSSA)
close(NAMLIS)


!**   Check for surface analysis type


call TOUPPER(C_SSA_type)

L_snow_analysis = ( C_SSA_type == 'SNOW' )
L_t2m_analysis  = ( C_SSA_type == 'T2M'  )
L_rh2m_analysis = ( C_SSA_type == 'RH2M' )
L_sst_analysis  = ( C_SSA_type == 'SST' )

if (L_snow_analysis) C_SSA_type = 'SNOW'
if (L_t2m_analysis)  C_SSA_type = 'T2M'
if (L_rh2m_analysis) C_SSA_type = 'RH2M'
if (L_sst_analysis)  C_SSA_type = 'SST'


!**   Make sure certain conflicts in NAMELIST are removed


if (L_t2m_analysis .or. L_rh2m_analysis) then
  nmaxscan = max(1,min(nmaxscan, maxscans))
elseif(L_snow_analysis .or. L_sst_analysis) then
  nmaxscan = 1
  L_OI = .false.
  L_makeice = .false.
endif

if (L_OI) then
  nmaxscan = 1
  if (sigmaB < 0) then
    if (L_t2m_analysis) then
      sigmaB =  1
    else if (L_rh2m_analysis) then
      sigmaB = 10
    endif
  endif
  if (sigmaO < 0) then
    if (L_t2m_analysis) then
      sigmaO =  1
    else if (L_rh2m_analysis) then
      sigmaO = 10
    endif
  endif
  if (abs(sigmaB**2 + sigmaO**2) < 1D-20) then
    sigmaB = 0
    sigmaO = 1
  endif
endif


!**   Print the (possibly adjusted) NAMELIST


call PRINT_NML(NOUT, 'User-altered NAMSSA')

if ( .not. L_snow_analysis .and.&
     &.not. L_t2m_analysis .and.&
     &.not. L_rh2m_analysis .and.&
     &.not. L_sst_analysis ) then
  write(nstderr,*)&
   &'*** Error: Unknown surface analysis ="'//trim(C_SSA_type)//'"'
  call ENDRUN
endif


!**   Print banner of analysis type in concern


1000 format(//,1x,70('*'),//,10x,a,'   A n a l y s i s',//,1x,70('*'),/)

if (L_snow_analysis) then
  write(NULOUT,1000) 'S n o w   S u r f a c e'
  write(  NOUT,1000) 'S n o w   S u r f a c e'
else if (L_t2m_analysis) then
  write(NULOUT,1000) '2 meter  T e m p e r a t u r e'
  write(  NOUT,1000) '2 meter  T e m p e r a t u r e'
else if (L_rh2m_analysis) then
  write(NULOUT,1000) '2 meter  R e l a t i v e   H u m i d i t y'
  write(  NOUT,1000) '2 meter  R e l a t i v e   H u m i d i t y'
else if (L_sst_analysis) then
  write(NULOUT,1000) 'S e a s u r f a c e  t e m p e r a t u r e'
  write(  NOUT,1000) 'S e a s u r f a c e  t e m p e r a t u r e'
endif

!**   Print memory usage at the beginning


call MEMORY_USAGE(NOUT,'@START',0,0)


!**   Initialize ODB (by default we use ECMASCR-database)

LL_use_odb = (L_snow_analysis .or. &
              L_t2m_analysis  .or. &
              L_rh2m_analysis)

if (LL_use_odb) then
  NUPTRA = -8888 ! Set to this value to indicate SSA-analysis in ODB-layer
   call util_cgetenv('ODB_CMA','ECMASCR',CLdbname,iret)
  if (L_feedback) then
    CALL OPENDB(CLdbname, 'OLD', INFO, 0)
  else
    CALL OPENDB(CLdbname, 'READONLY', INFO, 0)
  endif
endif

!**   Initialize surface analysis


ts = iusrcl()
if (L_snow_analysis) call INISNW
if (L_t2m_analysis)  call INIT2M
if (L_rh2m_analysis) call INIT2M
if (L_sst_analysis)  call INISST
te = iusrcl()
write(NOUT  ,9001) 'Input & initialization', timediff(ts,te)

!**   Perform surface analysis


ts = iusrcl()
if (L_snow_analysis) call SNOW_ANALYSIS
if (L_t2m_analysis)  call T2M_ANALYSIS
if (L_rh2m_analysis) call T2M_ANALYSIS
if (L_sst_analysis) then
  call ICE_ANALYSIS
  call SST_ANALYSIS
endif
te = iusrcl()
write(NOUT  ,9001) 'Analysis phase', timediff(ts,te)


!**   Create FDB-output


ts = iusrcl()
call FDB_OUTPUT
te = iusrcl()
write(NOUT  ,9001) 'Field DataBase output', timediff(ts,te)


!**   Print summary statistics


ts = iusrcl()
call PRINT_SUMMARY(NOUT)
te = iusrcl()
write(NOUT  ,9001) 'Summary statistics', timediff(ts,te)


!**   Create data for (rudimentary) plots on obs. and field(s)


ts = iusrcl()
call PLOTDATA
te = iusrcl()
write(NOUT  ,9001) 'Plot data creation', timediff(ts,te)


!**   Update CMA-information for feedback purposes


if(.not.L_sst_analysis) then
  ts = iusrcl()
  call FEEDBACK_ODB
  te = iusrcl()
  write(NOUT  ,9001) 'Obs. feedback-file creation', timediff(ts,te)
endif


!**   Close ODB

if (LL_use_odb) then
  CALL CLOSEDB(L_feedback)
endif


!**   Print memory usage at the end


call MEMORY_USAGE(NOUT,'@END',0,0)


!**   End timer


t2 = iusrcl()
write(NOUT  ,9000) timediff(t1,t2)

call flush(NOUT)

9000 format(//1x,'CONTROL_SSA: Total elapsed time = ',f10.4,' sec.')
9001 format(1x,'=== ',a,' : Time = ',f10.4,' sec.')


!**   Finish via OBSORT

close(ndevnull)

LL_close_logfile  = .TRUE.
LL_use_lib_option = .TRUE.
LL_parallel_proc  = .TRUE.

CALL finish_obsort(&
     &NOUT,&
     &LL_close_logfile, LL_use_lib_option, LL_parallel_proc,&
     &iret)

if (iret /= 0) then
  WRITE(nstderr,*)&
   &'CONTROL_SSA: Problems to close down the OBSORT-environment'
  call endrun
endif

END SUBROUTINE CONTROL_SSA
