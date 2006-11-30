SUBROUTINE BUFR2PRESCREEN(KPOOLNO,lcmsgs,KFILES)

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM

USE YOMDB
USE YOMVNMB , ONLY : NVNUMB
USE YOMNUMC
USE YOMCMHDR
USE YOMCMBDY
USE YOMCMA
USE YOMCOCTP
USE COMBUFR, ONLY : NPSUP, NPSEC0, NPSEC1, NPSEC2, NPSEC3, NPSEC4
USE COMSUP, ONLY : NSP005, NSP006, NSP007
USE COMSEC1, ONLY : NS1006, NS1007
USE COMBUFR, ONLY : NPELEM, NPVALS
USE str, only : sadjustl, sadjustr
USE odbmp, only : ODBMP_global
USE odbmp, only : ODBMP_myproc, ODBMP_nproc

IMPLICIT NONE
TYPE :: bufrmsgs_t
   INTEGER(KIND=JPIM) :: nmsgs, lenbufr
   INTEGER(KIND=JPIM), POINTER :: bufr(:)
   INTEGER(KIND=JPIM), POINTER :: bufrlen(:)
   INTEGER(KIND=JPIM), POINTER :: bufrptr(:)
   INTEGER(KIND=JPIM), POINTER :: msgno(:)
END TYPE bufrmsgs_t

INTEGER(KIND=JPIM) ndigits
INTEGER(KIND=JPIM), intent(in) :: KPOOLNO, KFILES
TYPE(bufrmsgs_t) :: lcmsgs(KFILES)

INTEGER(KIND=JPIM) X, Y
INTEGER(KIND=JPIM) :: info(32)
INTEGER(KIND=JPIM) :: ISUP(NPSUP)
INTEGER(KIND=JPIM) :: ISEC0(NPSEC0), ISEC1(NPSEC1), ISEC2(NPSEC2)
INTEGER(KIND=JPIM) :: ISEC3(NPSEC3), ISEC4(NPSEC4)
INTEGER(KIND=JPIM) :: IOFF, ILEN, jf, jmsg, jsou, jb, nmsgs, iret
INTEGER(KIND=JPIM) :: irdbtype, isubtype, nsoundings, imsgno
INTEGER(KIND=JPIM) :: ivals, ielem, isensor, maxsoundings
INTEGER(KIND=JPIM) :: IADDR, ihdrlen, ibodylen, jbody

INTEGER(KIND=JPIM) :: maxmsgno, ibufraddr, ibufrlen, ibufrlentot
INTEGER(KIND=JPIM) :: myproc, nproc

character(len=64) CLNAMES(NPELEM)
character(len=24) CLUNITS(NPELEM)
character(len=80) CLVALS(NPVALS)
REAL(KIND=JPRB) :: ZVALUES(NPVALS)
REAL(KIND=JPRM), allocatable :: brtemp(:)

INTEGER(KIND=JPIM), save :: exp_rdbtypes(3) = (/ 3,   3,  5/)
INTEGER(KIND=JPIM), save :: exp_subtypes(3) = (/ 55, 56, 54/)

INTEGER(KIND=JPIM), parameter :: ndimchan = 5
INTEGER(KIND=JPIM), save :: numchan(0:ndimchan) = (/19,  4,  3, 15,  5,  7/)
INTEGER(KIND=JPIM) ichan, maxchan

INTEGER(KIND=JPIM), parameter :: ip_year  = 16
INTEGER(KIND=JPIM), parameter :: ip_month = 17
INTEGER(KIND=JPIM), parameter :: ip_day   = 18
INTEGER(KIND=JPIM), parameter :: ip_hour  = 19
INTEGER(KIND=JPIM), parameter :: ip_min   = 20
INTEGER(KIND=JPIM), parameter :: ip_sec   = 21
INTEGER(KIND=JPIM), parameter :: ip_satid =  7
INTEGER(KIND=JPIM), parameter :: ip_lat   = 22
INTEGER(KIND=JPIM), parameter :: ip_lon   = 23
INTEGER(KIND=JPIM), parameter :: ip_sensor =  8
INTEGER(KIND=JPIM), parameter :: ip_orbit  =  9
INTEGER(KIND=JPIM), parameter :: ip_fov    = 12
INTEGER(KIND=JPIM), parameter :: ip_scanline = 11
INTEGER(KIND=JPIM), parameter :: ip_stalt  = 24
INTEGER(KIND=JPIM), parameter :: ip_zenith = 25
INTEGER(KIND=JPIM), parameter :: ip_brtemp_offset = 42
INTEGER(KIND=JPIM), parameter :: ip_brtemp_inc    =  6
!INTEGER_M, parameter :: ip_ =

LOGICAL :: LLokay

#include "openmp_obs.h"

myproc = ODBMP_myproc
nproc  = ODBMP_nproc
maxmsgno = 0
maxchan = maxval(numchan(:))
maxsoundings = 0

!-- Get data from BUFR-messages and pass it to database

!*** Stage #1 : Check validity of each BUFR-msg and 
!               calculate effective space needed for HDR-table

write(0,*) myproc,': Stage#1 ...'

ihdrlen = 0
ibodylen = 0
do jf=1,KFILES
  nmsgs = lcmsgs(jf)%nmsgs

  do jmsg=1,nmsgs
    imsgno = lcmsgs(jf)%msgno(jmsg)
    ILEN = lcmsgs(jf)%bufrlen(jmsg)
    IOFF = lcmsgs(jf)%bufrptr(jmsg)

    CALL BUS012(ILEN,lcmsgs(jf)%bufr(IOFF+1),ISUP,ISEC0,ISEC1,ISEC2,iret)
    irdbtype = ISEC1(NS1006)
    isubtype = ISEC1(NS1007)
    nsoundings = ISUP(NSP006)
    maxsoundings = max(maxsoundings, nsoundings)

    LLokay = (nsoundings > 0 .and. &
        ANY(exp_rdbtypes(:) /= irdbtype) .and. &
        ANY(exp_subtypes(:) /= isubtype))

    if (.not.LLokay) then
      write(0,'(a,5i8)') 'Skipping ', jf, imsgno, irdbtype, isubtype, nsoundings
      lcmsgs(jf)%msgno(jmsg) = -abs(lcmsgs(jf)%msgno(jmsg))
      CYCLE
    endif

    ihdrlen = ihdrlen + nsoundings
    ibodylen = ibodylen + nsoundings * maxchan
  enddo
enddo

write(0,*)myproc,': Stage#1 done : ihdrlen, ibodylen (max) =',ihdrlen, ibodylen

!== Resolve various factors for unique sequence number calculation
!   The unique sequence is made reproducible by formulae
!
!   seqno = jf * X + msgno * Y + jsou
!

maxmsgno = 0
do jf=1,KFILES
  maxmsgno = max(maxmsgno,maxval(lcmsgs(jf)%msgno(:)))
enddo
CALL ODBMP_global('MAX',maxmsgno)

write(0,*)myproc,': KFILES, maxmsgno, maxsoundings = ',&
                    KFILES, maxmsgno, maxsoundings

ndigits = log10(dble(maxmsgno)) + 1
Y = 10 ** ndigits

ndigits = ndigits + log10(dble(KFILES)) + 1
X = 10 ** ndigits

write(0,*)myproc,': Scaling factors X, Y = ',&
                                    X, Y

!*** Stage #2 : Expand all valid BUFR-messages and pass HDR-data

allocate(brtemp(ibodylen))

write(0,*)myproc,': Stage#2 : HDR ...'

INFO(1) = ihdrlen
INFO(2) = KPOOLNO
CALL GETATDB('@HDR', -1, INFO, 2)

ibufrlentot = 0
ibufraddr = 0
IADDR = 0
jbody = 0
do jf=1,KFILES
  nmsgs = lcmsgs(jf)%nmsgs

  do jmsg=1,nmsgs
    imsgno = lcmsgs(jf)%msgno(jmsg)
    if (imsgno <= 0) CYCLE

    ILEN = lcmsgs(jf)%bufrlen(jmsg)
    IOFF = lcmsgs(jf)%bufrptr(jmsg)

    CALL BUS012(ILEN,lcmsgs(jf)%bufr(IOFF+1),ISUP,ISEC0,ISEC1,ISEC2,iret)
    irdbtype = ISEC1(NS1006)
    isubtype = ISEC1(NS1007)
    nsoundings = ISUP(NSP006)

!    write(0,'(4i8)') jmsg, irdbtype, isubtype, nsoundings

!    ielem = NPELEM/nsoundings
    ielem = 156                ! Hardcoding .. sigh!!
    ivals = NPVALS

    CALL BUFREX(ILEN, lcmsgs(jf)%bufr(IOFF+1), &
                ISUP, ISEC0, ISEC1, ISEC2, ISEC3, ISEC4, &
                ielem, CLNAMES, CLUNITS,                 &
                ivals, ZVALUES, CLVALS,                  &
                iret)

    ibufrlen = ILEN
    do jsou = 1,nsoundings
      IADDR = IADDR + 1
      IOFF = (jsou - 1) * ielem
      isensor = ZVALUES(IOFF+ip_sensor)
      if (isensor >= 0 .and. isensor <= ndimchan) then
        ichan = numchan(isensor)
      else
        ichan = 0
      endif
      ROBHDR(IADDR, MDBONM) = jf * X + imsgno * Y + jsou
      ROBHDR(IADDR, MDBDAT) = INT(&
          ZVALUES(IOFF+ip_year) * 10000 + &
          ZVALUES(IOFF+ip_month)  * 100 + ZVALUES(IOFF+ip_day))
      ROBHDR(IADDR, MDBETM) = INT(&
          ZVALUES(IOFF+ip_hour) * 10000 + &
          ZVALUES(IOFF+ip_min)   *  100 + ZVALUES(IOFF+ip_sec))
      ROBHDR(IADDR, MDB_MSEC_AT_HDR) = mod(INT(ZVALUES(IOFF+ip_sec) * 1000), 1000)
      ROBHDR(IADDR, MDBLAT) = ZVALUES(IOFF+ip_lat)
      ROBHDR(IADDR, MDBLON) = ZVALUES(IOFF+ip_lon)
      ROBHDR(IADDR, MDBALT) = ZVALUES(IOFF+ip_stalt)
      ROBHDR(IADDR, MDB_SATID_AT_HDR)    = ZVALUES(IOFF+ip_satid)
      ROBHDR(IADDR, MDBSSIA)   = ZVALUES(IOFF+ip_sensor)
      ROBHDR(IADDR, MDB_ORBIT_AT_HDR)    = ZVALUES(IOFF+ip_orbit)
      ROBHDR(IADDR, MDB_FOV_AT_HDR)      = ZVALUES(IOFF+ip_fov)
      ROBHDR(IADDR, MDB_SCANLINE_AT_HDR) = ZVALUES(IOFF+ip_scanline)
      ROBHDR(IADDR, MDB_ZENITH_AT_HDR) = ZVALUES(IOFF+ip_zenith)
      ROBHDR(IADDR,MLNK_HDR2BODY(2)) =  ichan
      ROBHDR(IADDR,MLNK_HDR2BUFR(1)) =  ibufraddr ! Note: Refers to the same MULTI-subset !!
      ROBHDR(IADDR,MLNK_HDR2BUFR(2)) =  ibufrlen
    enddo
    ibufraddr = ibufraddr + ibufrlen
    ibufrlentot = ibufrlentot + ibufrlen

    do jsou = 1,nsoundings
      IOFF = (jsou - 1) * ielem
      isensor = ZVALUES(IOFF+ip_sensor)
      if (isensor >= 0 .and. isensor <= ndimchan) then
        ichan = numchan(isensor)
      else
        ichan = 0
      endif
      do jb=1,ichan
        IOFF = (jsou - 1) * ielem + ip_brtemp_offset + (jb-1)*ip_brtemp_inc
        brtemp(jbody+jb) = ZVALUES(IOFF+1)
      enddo
      jbody = jbody + ichan
    enddo
  enddo
enddo

INFO(1) = IADDR
CALL PUTATDB('@HDR', -1, INFO, 2)

write(0,*)myproc,': Stage#2 done : ibodylen (effective) = ',jbody,&
                 ', (max) = ',ibodylen

!*** Stage #3 : Pass BUFR-data to database

write(0,*)myproc,': Stage#3 : BUFR ...'
INFO(1) = ibufrlentot
INFO(2) = KPOOLNO
CALL GETATDB('@BUFR', -1, INFO, 2)
IADDR = 0
do jf=1,KFILES
  nmsgs = lcmsgs(jf)%nmsgs

  do jmsg=1,nmsgs
    imsgno = lcmsgs(jf)%msgno(jmsg)
    if (imsgno <= 0) CYCLE
    ILEN = lcmsgs(jf)%bufrlen(jmsg)
    IOFF = lcmsgs(jf)%bufrptr(jmsg)
    MOBHDR(IADDR+1:IADDR+ILEN,MDB_MSG_AT_BUFR) = &
             lcmsgs(jf)%bufr(IOFF+1:IOFF+ILEN)
    IADDR = IADDR + ILEN
  enddo

  deallocate(lcmsgs(jf)%bufr)
  deallocate(lcmsgs(jf)%bufrlen)
  deallocate(lcmsgs(jf)%bufrptr)
  deallocate(lcmsgs(jf)%msgno)
  lcmsgs(jf)%nmsgs = -1
enddo
CALL PUTATDB('@BUFR', -1, INFO, 2)
write(0,*)myproc,': Stage#3 done.'

!*** Stage #4 : Pass previously saved brightness temps to BODY-data

write(0,*)myproc,': Stage#4 : BODY ...'
INFO(1) = jbody
INFO(2) = KPOOLNO
CALL GETATDB('@BODY', -1, INFO, 2)
do jb=1,jbody
  ROBODY(jb,MDBVNM) = NVNUMB(50) ! Brightness temperature
  ROBODY(jb,MDBVAR) = brtemp(jb)
enddo
deallocate(brtemp)
INFO(1) = jbody
CALL PUTATDB('@BODY', -1, INFO, 2)
write(0,*)myproc,': Stage#4 done.'

!*** Stage#5 : Perform duplicate checkings based on GLOBAL HDR-data

write(0,*)myproc,': Stage#5 : Duplicate checking ...'
CALL duplchk_ps()
write(0,*)myproc,': Stage#5 done.'

END SUBROUTINE BUFR2PRESCREEN
