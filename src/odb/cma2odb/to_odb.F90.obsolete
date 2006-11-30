SUBROUTINE to_odb(myproc, nproc, pid)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE yomcmddr
USE yomcma
USE yomglp, only : NANDAT, NANTIM
USE odbutil, only : ODB_analysis_datetime
USE yomct0b, only : LECMWF
USE yomcoctp, only : NEWPPCD
USE odbmp, only : ODBMP_global
implicit none
INTERFACE
#include "getactivedb.h"
#include "opendb.h"
#include "abortdb.h"
#include "shuffle_rest.h"
#include "swapoutdb.h"
#include "closedb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: myproc, nproc, pid
character(len=20) :: dbname = 'ECMA'
character(len=256) :: cmafile, arg, env
character(len=256), allocatable :: cfiles(:)
character(len=64) ::  cdname
INTEGER(KIND=JPIM) :: npools, iret, poolno, nargs, ihandle, ifiles
REAL(KIND=JPRB), allocatable :: ddrs(:), robsar(:)
INTEGER(KIND=JPIM), allocatable :: chunks(:,:)
INTEGER(KIND=JPIM) :: iargc, io, j, info(32), i, imax, jj, jsta, jend
INTEGER(KIND=JPIM) :: lenddrs, lenrobsar
logical :: LL_readnamelist
logical :: LL_increm
logical :: LL_catfile, LL_ngiven
logical :: LLtransform
INTEGER(KIND=JPIM) :: numtsl, stepsize, t, tslot, ioffset, numtsl_saved
INTEGER(KIND=JPIM), allocatable :: tsl(:,:) ! numtsl x 2
INTEGER(KIND=JPIM) :: ITOVSOH, ITOPASS, ITO1DVA, ITO1DSL, ITO1DUL, ITOBICO, &
 & ISSMIOH, ISSPASS, ISS1DVA, ISS1DSL, ISS1DUL, IATOVOH, IATPASS, &
 & IAT1DVA, IAT1DSL, IAT1DUL, IATBICO 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TO_ODB',0,ZHOOK_HANDLE)
L_swapout = .TRUE.
call codb_getenv('TO_ODB_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')

L_degrees = .FALSE.
call codb_getenv('TO_ODB_DEGREES',env)
if (env /= ' ') L_degrees = (trim(env) == '1')

call codb_getenv('TO_ODB_DEBUG', env)
L_debug = (trim(env) == '1')

call codb_getenv('ODB_CMA', env)
if (env /= ' ') dbname = trim(env)

LL_readnamelist = .FALSE.
LL_increm = .TRUE.

call SUNUMC(0, LL_readnamelist) 
call SETCOMCM(0)
call SUVNMB(0)
call SUCMOCTP(0)
if(.NOT.LECMWF) NEWPPCD=134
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

lenddrs = NLENCD1 + NLENCD2
allocate(ddrs(lenddrs))

LL_catfile = .FALSE.
LL_ngiven  = .FALSE.

nargs = iargc()
allocate(cfiles(nargs))
ifiles = 0
cmafile = '/dev/null'

do j=1,nargs
  call getarg(j,arg)
  if (arg(1:2) == '-c') then
    LL_catfile = .TRUE.
    if (len_trim(arg(3:)) > 0) cmafile = arg(3:)
  ELSEIF (arg(1:2) == '-n') then
    ifiles = 0
    LL_ngiven  = .FALSE.
    read(arg(3:),*,err=99,end=99) ifiles
    LL_ngiven  = (ifiles > 0)
    if (.not. LL_ngiven) ifiles = 0
  else
    if (LL_catfile) then
      cmafile = arg(1:)
    ELSEIF (LL_ngiven) then
      if (allocated(cfiles)) deallocate(cfiles)
      allocate(cfiles(ifiles))
      cmafile = arg(1:)
      do jj=1,ifiles
        CALL codb_pc_filter(trim(cmafile), cfiles(jj), jj, iret)
      enddo
    ELSEIF (.not. LL_ngiven) then
      ifiles = ifiles + 1
      cfiles(ifiles) = arg(1:)
    endif
  endif
  99   continue
enddo

if (.not.LL_catfile) then
  npools = ifiles 
  jsta = 1
  jend = ifiles
else
  jsta = 1
  jend = 1
  write(0,*)myproc,': Processing file "'//trim(cmafile)//'"'
  call cma_open(io, trim(cmafile), 'r', iret)
  call cma_rewind(io, iret)
  call cma_readi(io, info, 2, iret)
  npools = info(2)
endif

info(1) = npools
CALL opendb(dbname, 'NEW', info, size(info))
npools = info(1)
NMXUPD = info(2)

numtsl_saved = 0

do jj=jsta,jend
  j = jj - jsta + 1
  if (j > 1) L_debug = .FALSE.
  if (mod(j-1,nproc) + 1 /= myproc) cycle

  if (LL_catfile) then
    imax = npools
    allocate(chunks(2,npools))
    call cma_readi(io, chunks, size(chunks), iret)
  else
    cmafile = cfiles(jj)
    write(0,*)myproc,': Processing file "'//trim(cmafile)//'"'
    call cma_open(io, trim(cmafile), 'r', iret)
    imax = 1
  endif

  do i=1,imax
    call cma_read(io, ddrs, lenddrs, iret)
    lenrobsar = ddrs(NCD1AL)
    allocate(robsar(lenrobsar))
    call cma_read(io, robsar, lenrobsar, iret)
    if (i == imax) call cma_close(io, iret)

    NANDAT = ddrs(NCD1OD)
    NANTIM = ddrs(NCD1OT)
    if (L_debug) then
      write(0,'(i3,a,i8.8,2x,i6.6)')&
       & myproc,': Analysis date/time : ',NANDAT,NANTIM 
    endif
    ihandle = getactivedb()
    CALL ODB_analysis_datetime(ihandle, NANDAT, NANTIM)

    numtsl = ddrs(NCD1TSL_NUMSLOTS)
    numtsl = max(numtsl,numtsl_saved)
    if (numtsl == +abs(MDIDB)) numtsl = 0
    allocate(tsl(0:numtsl,2))
    tsl(:,:) = 0

    STEPSIZE = ddrs(NCD1TSL_WORDS)
    if (STEPSIZE == +abs(MDIDB)) STEPSIZE = NTSL_STEPSIZE

    tsl(0,1) = ddrs(NCD1TSL_INIT_DATE)
    tsl(0,2) = ddrs(NCD1TSL_INIT_TIME)

    do t=1,numtsl
      ioffset = (t-1)*STEPSIZE
      tslot = ddrs(NCD1TSL_TIMESLOT_NO + ioffset)
      tsl(tslot,1) = ddrs(NCD1TSL_END_DATE + ioffset)
      tsl(tslot,2) = ddrs(NCD1TSL_END_TIME + ioffset)
    enddo

    if (L_debug) then
      write(0,*)'No. of time slots =',numtsl
      write(0,*)'STEPSIZE=',STEPSIZE
      do t=0,numtsl
        write(0,'(i3,2x,i8.8,2x,i6.6)') t, tsl(t,:)
      enddo
    endif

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
      CALL abortdb('TO_ODB','NRESUPD > NMXUPD', NRESUPD)
    endif

    if (LL_catfile) then
      poolno = chunks(1,i)
    else
      poolno = j
    endif
    write(0,*)myproc,': Processing pool#',poolno,' ...'

    if (dbname == 'ECMA' .or. dbname == 'ECMASCR') then      
      CALL Ecma2odb(poolno, robsar, lenrobsar)
    ELSEIF (dbname == 'CCMA') then
      CALL Ccma2odb(poolno, robsar, lenrobsar)
    endif

    !-- Pass timeslot info to the @index-table
    CALL tslotindex(poolno,NANDAT,NANTIM,numtsl,tsl)

    !-- Do the rest
    LLtransform = .FALSE.
    CALL shuffle_rest(poolno,NANDAT,NANTIM,&
     & lenddrs,ddrs,LLtransform,numtsl,NRESUPD) 

    deallocate(robsar)
    deallocate(tsl)

    cdname = '*'
    CALL swapoutdb(cdname,poolno,.TRUE.)

    write(0,*)myproc,': Pool#',poolno,' done.'
    L_debug = .FALSE.
  enddo                  ! do i=1,imax
enddo                     ! do jj=jsta,jend
if (allocated(chunks)) deallocate(chunks)
deallocate(ddrs)

if (allocated(cfiles)) deallocate(cfiles)

!== Create poolmask
CALL gather4poolmask(L_swapout)

!== Make reproducible sequence number ?
CALL ODBMP_global('MAX', numtsl_saved)

ioffset = 0
if (numtsl_saved > 0) then
  do t=1,numtsl_saved
    CALL reprod_seqno(dbname, t, numtsl_saved, ioffset) ! Global access to @hdr-data
  enddo
else
  CALL reprod_seqno(dbname, -1, -1, ioffset) ! Global access to @hdr-data (all available timeslots)
endif

CALL closedb(.TRUE.)

write(0,*)myproc,': Finished.'
IF (LHOOK) CALL DR_HOOK('TO_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE to_odb
