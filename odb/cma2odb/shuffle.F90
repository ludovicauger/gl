SUBROUTINE shuffle(myproc, nproc, pid)

#include "tsmbkind.h"

USE yomdb
USE yomct0b, only : LECMWF
USE yomcma

!== This program will, depending on given parameters,
!   shuffle observations across processors to obtain
!   better load balance in subsequent obs. calculations
!
!   Works for ECMASCR  ==> ECMA (all obs.)
!             ECMA     ==> CCMA (only active obs.)
!             CCMA     ==> ECMA (matchup)
!
!  If -M (Mandalay) option given, then open input databases
!  here in READONLY mode

implicit none
INTEGER_M, intent(in) :: myproc, nproc, pid
INTEGER_M :: nproca, nprocb, log_io
character(len=20) inbase, outbase
character(len=10) cbasetime
character(len=4) cfintraj
INTEGER_M :: basedate, basetime
INTEGER_M :: lmargin, rmargin, numtsl
INTEGER_M :: iargc, numargs, j, rc, errflg
logical LLscreen, LLminim, LLmatchup, LLfintraj_ECMA, LLmandalay, LL_increm
logical LLinputdb_writable, LLall_obs, LL_internal_odb2ecma
logical LLswapout
character(len=256) :: env, arg
INTEGER_M :: info(1)

!-- Initialize

errflg = 0
nproca = nproc
nprocb = 1
inbase = 'none'
outbase = 'none'
cbasetime = '0000000000' ! Invalid basetime
lmargin = -180
rmargin = +180
numtsl = 7
cfintraj = 'ECMA'
LLmandalay=.FALSE.
LL_internal_odb2ecma = .FALSE.
basedate=0

numargs = iargc()
do j=1,numargs
  call getarg(j,arg)
  if (arg(1:2) == '-i') then
    inbase = arg(3:)
  else if (arg(1:2) == '-o') then
    outbase = arg(3:)

  else if (arg(1:2) == '-a') then
    read(arg(3:),*,err=99,end=99) nproca
  else if (arg(1:2) == '-b') then
    read(arg(3:),*,err=99,end=99) nprocb
  else if (arg(1:2) == '-B') then
    cbasetime = arg(2+1:2+10) ! Extract YYYYMMDDHH only
    read(cbasetime(1:8),*,err=99,end=99) basedate
    read(cbasetime(9:10),*,err=99,end=99) basetime
    basetime = 10000 * basetime  ! HH ==> HHmmss i.e. HH0000
  else if (arg(1:2) == '-L') then
    read(arg(3:),*,err=99,end=99) lmargin
  else if (arg(1:2) == '-R') then
    read(arg(3:),*,err=99,end=99) rmargin
  else if (arg(1:2) == '-T') then
    read(arg(3:),*,err=99,end=99) numtsl
  else if (arg(1:2) == '-F') then
    cfintraj = arg(3:)
  else if (arg(1:2) == '-M') then
    LLmandalay=.TRUE.
  else if (arg(1:2) == '-P') then
    LL_internal_odb2ecma=.TRUE.
  else
    errflg = errflg + 1
  endif
  cycle
99 continue
  errflg = errflg + 1
enddo

if (errflg > 0) then
  CALL abortdb('SHUFFLE','Usage: shuffle'//&
       ' -iinbase -oout_base -anprocA -bnprocB -M(for Mandalay)'//&
       ' -P(erform internal ECMA-file create)'//&
       ' -Bbasetime -Lleft_margin -Rright_margin -Tnum_tslots -F[ECMA|CCMA]',&
               errflg)
endif

LLfintraj_ECMA = (cfintraj=='ECMA') ! Final trajectory was performed with ECMA ?

L_swapout = .TRUE.
call getenv('TO_ODB_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')
LLswapout = L_swapout

L_canari = .false.
call getenv('TO_ODB_CANARI',env)
if (env /= ' ') L_canari = (trim(env) == '1')

L_reduc = .false.
call getenv('TO_ODB_REDUC',env)
if (env /= ' ') L_reduc = (trim(env) == '1')

L_canalt = .false.
call getenv('TO_ODB_CANALT',env)
if (env /= ' ') L_canalt = (trim(env) == '1')

LLscreen=.false.
LLminim=.false.
LLmatchup=.false.

LLscreen  = (inbase == 'ECMASCR' .and. outbase == 'ECMA')
LLminim   = (inbase == 'ECMA'    .and. outbase == 'CCMA')
LLmatchup = (inbase == 'CCMA'    .and. outbase == 'ECMA')

LLinputdb_writable = .TRUE.

if (myproc == 1) then
  log_io = 0
else
  log_io = 10
  open(log_io, file='/dev/null', status='unknown')
endif

if (myproc == 1) then
  write(log_io,*) 'inbase="'//trim(inbase)//'"'
  write(log_io,*) 'outbase="'//trim(outbase)//'"'
  write(log_io,*) 'No. of timeslots=',numtsl
  if (LLscreen .or. LLminim) then
    write(log_io,*) 'nprocA, nprocB=',nproca,nprocb
    write(log_io,'(1x,a,i8.8,2x,i6.6)') 'basedate, basetime=', basedate, basetime
    write(log_io,*) 'left and right margins=',lmargin,  rmargin
  else if (LLmatchup) then
    write(log_io,*) 'Final trajectory was performed with ECMA [True/False] ? ',&
                LLfintraj_ECMA
  endif
endif

LL_increm = .TRUE.
LTOVSOH  = .TRUE.
LTOPASS  = .TRUE.
LTO1DVA  = .TRUE.
LTO1DSL  = .TRUE.
LTO1DUL  = .TRUE.
LTOBICO  = .TRUE.
LSSMIOH  = .TRUE.
LSSPASS  = .TRUE.
LSS1DVA  = .TRUE.
LSS1DSL  = .TRUE.
LSS1DUL  = .TRUE.
LATOVOH  = .TRUE.
LATPASS  = .TRUE.
LAT1DVA  = .TRUE.
LAT1DSL  = .TRUE.
LAT1DUL  = .TRUE.
LATBICO  = .TRUE.
call SUCMA(LL_increm,.NOT.LECMWF, +abs(MDIDB))

if (LLminim) then
  if (myproc == 1) write(log_io,*) '== ECMA  ==> CCMA (i.e. only active obs.)'
  LLall_obs = .FALSE.
  CALL SHUFFLE_ODB(log_io, LLall_obs, LLinputdb_writable, LLswapout,&
                   basedate, basetime, &
                    lmargin,  rmargin, &
                     numtsl, &
                     nproca, nprocb)
else if (LLscreen) then
  if (myproc == 1) write(log_io,*) '== ECMASCR  ==> ECMA (L_reduc = ',L_reduc,' )'
  LLall_obs = .TRUE.
  if (LLmandalay) then
    info(1) = 0 ! The actual no. of pools upon return from OPENDB
    CALL OPENDB('ECMASCR', 'READONLY', info, 1)
    if (myproc == 1) write(log_io,*) &
      '== Mandalay execution: No. of pools upon input (ECMASCR) = ',info(1)
    LLinputdb_writable = .FALSE.
  endif
  CALL SHUFFLE_ODB(log_io, LLall_obs, LLinputdb_writable, LLswapout,&
                   basedate, basetime, &
                    lmargin,  rmargin, &
                     numtsl, &
                     nproca, nprocb)
  if (LLmandalay) then
    CALL setactivedb('ECMASCR')
    CALL CLOSEDB(.FALSE.)
  endif
else if (LLmatchup) then
  if (myproc == 1) then
     write(log_io,*) '== Matchup from CCMA ==> ECMA'
     if (LL_internal_odb2ecma) &
     write(log_io,*) '   Matchup follows internal ECMA-file create'
  endif
  CALL matchupdb(numtsl, LLfintraj_ECMA, LL_internal_odb2ecma)
else
  CALL abortdb('SHUFFLE','Invalid input and/or output database(s)',-1)
endif

write(0,*) myproc,': Finished.'

END SUBROUTINE SHUFFLE
