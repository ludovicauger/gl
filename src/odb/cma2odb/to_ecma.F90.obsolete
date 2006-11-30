SUBROUTINE to_ecma(myproc, nproc, pid, kpools, knmxupd)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE yomcmddr
USE yomcma
USE yomct0b, only : LECMWF
implicit none
INTERFACE
#include "getactivedb.h"
#include "abortdb.h"
#include "opendb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: myproc, nproc, pid, kpools, knmxupd
logical :: LLchunk_by_chunk = .FALSE.
character(len=20) :: dbname = 'ECMA'
character(len=256) :: cmafile, arg, env, cmafile_prefix
INTEGER(KIND=JPIM) :: npools, iret, poolno, nargs, ihandle
REAL(KIND=JPRB), allocatable :: ddrs(:), robsar(:)
INTEGER(KIND=JPIM) :: iargc, io, j, info(32), i, jsta, jend, ioff
INTEGER(KIND=JPIM) :: jrep, jrepchunk, jreplast
INTEGER(KIND=JPIM) :: lenddrs, numreps, maxreplen, lenrobsar
INTEGER(KIND=JPIM) :: ireps
logical :: LL_readnamelist
logical :: LL_increm
logical :: LL_internal_odb2ecma
INTEGER(KIND=JPIM) :: ITOVSOH, ITOPASS, ITO1DVA, ITO1DSL, ITO1DUL, ITOBICO, &
 & ISSMIOH, ISSPASS, ISS1DVA, ISS1DSL, ISS1DUL, IATOVOH, IATPASS, &
 & IAT1DVA, IAT1DSL, IAT1DUL, IATBICO 
REAL(KIND=JPRB) :: t1,t2,util_walltime
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TO_ECMA',0,ZHOOK_HANDLE)
L_swapout = .TRUE.
call codb_getenv('TO_ODB_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')

L_degrees = .FALSE.
call codb_getenv('TO_ODB_DEGREES',env)
if (env /= ' ') L_degrees = (trim(env) == '1')

call codb_getenv('TO_ODB_DEBUG', env)
L_debug = (trim(env) == '1')

call codb_getenv('ODB_CMA', env)
if (env == 'ECMASCR') dbname = 'ECMASCR'

call codb_getenv('TO_ODB_CHUNK', env)
jrepchunk = 0
if (env /= ' ') read(env,*,err=88,end=88) jrepchunk
88   continue
LLchunk_by_chunk = (jrepchunk >= 1)

LL_readnamelist = .FALSE.
LL_increm = .TRUE.

call SUNUMC(0, LL_readnamelist) 
call SETCOMCM(0)
call SUVNMB(0)
call SUCMOCTP(0)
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

LL_internal_odb2ecma = (kpools > 0)

if (LL_internal_odb2ecma) then
  call codb_getenv('ODB_ECMAFILE',cmafile_prefix)
  if (cmafile_prefix == ' ') cmafile_prefix = 'ecma'
  npools = kpools
  NMXUPD = knmxupd
else
  nargs = iargc()
  if (nargs == 1) then
    call getarg(1,cmafile_prefix)
  else
    if (myproc == 1) write(0,*) 'Usage: to_ecma ECMA-file_prefix'
    CALL abortdb('TO_ECMA','Invalid no. of args', nargs)
  endif

  info(1) = 0
  CALL opendb(dbname, 'READONLY', info, size(info))
  npools = info(1)
  NMXUPD = info(2)
endif

jsta = 1
jend = npools

do j=jsta,jend
  if (j > 1) L_debug = .FALSE.
  if (mod(j-1,nproc) + 1 /= myproc) cycle

  poolno = j
  write(0,*)myproc,': Processing pool#',poolno,' ...'

  CALL codb_pc_filter(trim(cmafile_prefix)//'.%d', cmafile, poolno, iret)
  write(0,*)myproc,': Creating ECMA-file "'//trim(cmafile)//'"'

  CALL odb2ecma_info(poolno, lenddrs, numreps, maxreplen, lenrobsar)

  allocate(ddrs(lenddrs))
  allocate(robsar(lenrobsar))

  CALL odb2ecma_rest(poolno, ddrs, lenddrs)

  NRESUPD  = ddrs(NCD1NPU)

  NO1DVSLV  = ddrs(NCD11DS)
  NO1DSLVS = ddrs(NCD11DSS)
  NO1DVSLVA = ddrs(NCD11DSA)

  NO1DVLV  = ddrs(NCD11DL)
  NO1DVLVS = ddrs(NCD11DLS)
  NO1DVLVA = ddrs(NCD11DLA)

  NO1DVVA  = ddrs(NCD11DV)
  NO1DVVAA = ddrs(NCD11DVS)
  NO1DVVAS = ddrs(NCD11DVA)

  ITOVSOH = IBITS(int(ddrs(NCD1SOH)), 0,1)
  ITOPASS = IBITS(int(ddrs(NCD1SOH)), 1,1)
  ITO1DVA = IBITS(int(ddrs(NCD1SOH)), 2,1)
  ITO1DSL = IBITS(int(ddrs(NCD1SOH)), 3,1)
  ITO1DUL = IBITS(int(ddrs(NCD1SOH)), 4,1)
  ITOBICO = IBITS(int(ddrs(NCD1SOH)), 5,1)
  ISSMIOH = IBITS(int(ddrs(NCD1SOH)),10,1)
  ISSPASS = IBITS(int(ddrs(NCD1SOH)),11,1)
  ISS1DVA = IBITS(int(ddrs(NCD1SOH)),12,1)
  ISS1DSL = IBITS(int(ddrs(NCD1SOH)),13,1)
  ISS1DUL = IBITS(int(ddrs(NCD1SOH)),14,1)

  IATOVOH = IBITS(int(ddrs(NCD1SOH)),20,1)
  IATPASS = IBITS(int(ddrs(NCD1SOH)),21,1)
  IAT1DVA = IBITS(int(ddrs(NCD1SOH)),22,1)
  IAT1DSL = IBITS(int(ddrs(NCD1SOH)),23,1)
  IAT1DUL = IBITS(int(ddrs(NCD1SOH)),24,1)
  IATBICO = IBITS(int(ddrs(NCD1SOH)),25,1)

  LTOVSOH = (ITOVSOH == 1)
  LTOPASS = (ITOPASS == 1)
  LTO1DVA = (ITO1DVA == 1)
  LTO1DSL = (ITO1DSL == 1)
  LTO1DUL = (ITO1DUL == 1)
  LTOBICO = (ITOBICO == 1)
  
  LSSMIOH = (ISSMIOH == 1)
  LSSPASS = (ISSPASS == 1)
  LSS1DVA = (ISS1DVA == 1)
  LSS1DSL = (ISS1DSL == 1)
  LSS1DUL = (ISS1DUL == 1)
  
  LATOVOH = (IATOVOH == 1)
  LATPASS = (IATPASS == 1)
  LAT1DVA = (IAT1DVA == 1)
  LAT1DSL = (IAT1DSL == 1)
  LAT1DUL = (IAT1DUL == 1)
  LATBICO = (IATBICO == 1)

  call SUCMA(LL_increm,.NOT.LECMWF, +abs(MDIDB))

  if (L_debug) then
    write(0,*)myproc,': NMXUPD, NRESUPD=',NMXUPD, NRESUPD
    write(0,*)myproc,&
     & ': NO1DVSLV, NO1DSLVS, NO1DVSLVA=',&
     & NO1DVSLV, NO1DSLVS, NO1DVSLVA 
    write(0,*)myproc,&
     & ': NO1DVLV, NO1DVLVS, NO1DVLVA=',&
     & NO1DVLV, NO1DVLVS, NO1DVLVA 
    write(0,*)myproc,&
     & ': NO1DVVA, NO1DVVAA, NO1DVVAS=',&
     & NO1DVVA, NO1DVVAA, NO1DVVAS 
    write(0,'(i3,a,2x,b32.32)')myproc,&
     & ': ddrs(NCD1SOH) =',int(ddrs(NCD1SOH)) 
  endif
  
  if (NRESUPD > NMXUPD) then
    write(0,*)myproc,': NMXUPD, NRESUPD=',NMXUPD, NRESUPD
    CALL abortdb('TO_ECMA','NRESUPD > NMXUPD', NRESUPD)
  endif
  
!-- Chunk-by-chunk
  if (LLchunk_by_chunk) then
    if (L_debug) t1 = util_walltime()
    ioff = 0
    jrep = 1
!    jrepchunk = 10000
    if (myproc == 1) write(0,*) '*** jrepchunk = ',jrepchunk
    do while (jrep <= numreps)
      jreplast = min(jrep + jrepchunk - 1, numreps)
      ireps = jreplast - jrep + 1
      CALL odb2ecma(poolno, jrep, jreplast, ireps, maxreplen, &
       & robsar(ioff+1), lenrobsar-ioff, iret) 
      if (L_debug .and. myproc == 1) write(0,*) jrep,numreps,ireps,ioff,lenrobsar,iret
      ioff = ioff + iret
      jrep = jreplast + 1
    enddo
    if (L_debug) then
      t2 = util_walltime()
      if (myproc == 1) write(0,*) 'Chunk-by-chunk : ',t2-t1,(t2-t1)/numreps
    endif
  
    if (L_debug) t1 = util_walltime()
    call cma_open(io, trim(cmafile), 'w', iret)
    call cma_write(io, ddrs, lenddrs, iret)
    call cma_write(io, robsar, lenrobsar, iret)
    call cma_close(io, iret)
    if (L_debug) then
      t2 = util_walltime()
      if (myproc == 1) write(0,*) 'Chunk-by-chunk (I/O): ',t2-t1
    endif

  else
!-- All in one go
    if (L_debug) t1 = util_walltime()
    CALL odb2ecma(poolno, -1, -1, numreps, maxreplen, &
     & robsar, lenrobsar, iret) 
    if (L_debug) then
      t2 = util_walltime()
      if (myproc == 1) write(0,*) 'All in one go : ',t2-t1,(t2-t1)/numreps
    endif

    if (L_debug) t1 = util_walltime()
    call cma_open(io, trim(cmafile), 'w', iret)
    call cma_write(io, ddrs, lenddrs, iret)
    call cma_write(io, robsar, lenrobsar, iret)
    call cma_close(io, iret)
    if (L_debug) then
      t2 = util_walltime()
      if (myproc == 1) write(0,*) 'All in one go (I/O): ',t2-t1
    endif
  endif

  deallocate(ddrs)
  deallocate(robsar)
  write(0,*)myproc,': Pool#',poolno,' done.'

  L_debug = .FALSE.
enddo                     ! do j=jsta,jend

if (.not.LL_internal_odb2ecma) CALL closedb(.FALSE.)

write(0,*)myproc,': Finished.'
IF (LHOOK) CALL DR_HOOK('TO_ECMA',1,ZHOOK_HANDLE)

END SUBROUTINE to_ecma
