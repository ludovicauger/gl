SUBROUTINE MPOBSEQAD(&
   &KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBNUMA,&
   &PSLU    ,PSLV    ,PSLT    ,PSLQ    ,PSLO3 ,&
   &PSLCLW  ,PSLCIW  ,PSLCC   ,&
   &PSLSP   ,&
   &PSLDL   ,PSLDM   ,&
   &PSLTS   ,PSLWS   ,PSLSN   ,PSLZ0   ,PSLWL)


!**** *MPOBSEQAD* Message passing of obs.eq.

!     Purpose : Exchange GOM arrays
!     ---------

!     Interface : CALL MPOBSEQAD(..)
!     -----------

!     Explicit arguments : KPROMB = number of observations processed in SLINT
!     -------------------- KPROMBMP = number of obs. on my processor
!                          PSLU etc. - interpolated obs eq.

!     Implicit arguments : 
!     ------------------

!     Externals :   MPL_RECV - recieve message
!     ---------     MPL_SEND - send message

!     Author : Mats Hamrud *ECMWF*
!     ------

!     Modifications :
!     -------------
!     95-12-08 M.Hamrud    : Original
!     96-12-01 M.Hamrud    : 4-D var
!     97-11-17 E.Andersson : Introduce CIW and O3, Flexible GOM-arrays.
!     99-07-08 M.Siroka    : debug ALADIN 3DVAR (treat PSLDL, PSLDM for 1 proc.)
!     00-09-01 D.Dent      : MPE to MPL conversion
!     02-08-01 Deborah Salmond  LIMP_NOOLAP Option for non-overlapping
!                            message passing and buffer packing
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
USE YOMGLOBS , ONLY : MAXSENDOBSAD,MAXRECVOBSAD,NSTAGLOBS,&
            &NTYPEOBS ,NOBSRECVAD,NSTARECVAD,NTYPRECVAD,NOBSSENDAD,&
            &NSTASENDAD,NLOCSENDAD,NGLOBKEYAD
USE YOMECTAB , ONLY : NTSLOTNO
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NCOMBFLEN    ,LIMP_NOOLAP
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGOBSEQAD
USE YOMMVO   , ONLY :&
            &GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,&
            &GOMCLW   ,GOMCIW   ,GOMCC    ,&
            &GOSP     ,GOSTS    ,GOSWS    ,&
            &GOSSN    ,GOSZ0    ,GOSWL    ,&
            &GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,&
            &GSMCLW   ,GSMCIW   ,GSMCC    ,&
            &GSSP     ,GSSTS    ,GSSWS    ,&
            &GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,&
            &GSCU     ,GSCV     ,GSCT     ,GSCQ     ,&
            &GSCPS    ,GSCTS    ,GSCZ0    ,&
            &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,&
            &LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
            &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,&
            &LGSMCLW  ,LGSMCIW  ,LGSMCC

USE YOMCTOBS , ONLY : ECDL     ,ECDM
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROMB
INTEGER_M :: KPROMBMP
INTEGER_M, INTENT(IN) ::  KOBTYP  (KPROMBMP)
INTEGER_M, INTENT(IN) ::  KOBNUM  (KPROMBMP)
INTEGER_M, INTENT(IN) ::  KOBNUMA (KPROMBMP)

REAL_B, INTENT(OUT) :: PSLU    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLV    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLT    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLQ    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLO3   (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLCIW  (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLCC   (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLSP   (KPROMB)
REAL_B, INTENT(OUT) :: PSLTS   (KPROMB)
REAL_B, INTENT(OUT) :: PSLWS   (KPROMB)
REAL_B, INTENT(OUT) :: PSLSN   (KPROMB)
REAL_B, INTENT(OUT) :: PSLZ0   (KPROMB)
REAL_B, INTENT(OUT) :: PSLWL   (KPROMB)
REAL_B, INTENT(OUT) :: PSLDL   (KPROMB)
REAL_B, INTENT(OUT) :: PSLDM   (KPROMB)

REAL_B,ALLOCATABLE :: ZBUFS(:) ! Send buffer
REAL_B,ALLOCATABLE :: ZBUFR(:) ! Receive buffer
REAL_B ZSIGN(1)       

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBP, IBUFLENR, IBUFLENS, IERR, ILEN, ILREC,&
             &IOBS, IOBSL, IOCC, IOCIW, IOCLW, IOFF, IOFFG, &
             &IOFFR, IOFFS, ION, IOO3, IOQ, IOT, IOU, IOV, &
             &IRECV, ISCC, ISCIW, ISCLW, ISEND, &
             &ISN, ISO3, ISQ, IST, ISU, ISV, ITAG, ITS, &
             &ITYP, J, JOBS, JROC, IOBSSEND, IOBSRECV, ITAGSIGN, &
             &IBUFLENP, ISS, IMAXSLEN, ISTS, IEND,INUM,INUMA,ISTR
INTEGER_M :: ISENDREQ(NPROC-1), ILRECV(NPROC)


!    LOCAL LOGICAL SCALARS
LOGICAL LLWAIT, LLEXIST, LLALLRECV

!    LOCAL REAL SCALARS

LOGICAL LLRECV(NPROC),LLSEND(NPROC)
INTEGER_M, DIMENSION(NPROC) :: ISTARTS,IENDS
INTEGER_M, DIMENSION(NPROC) :: ISTARTR,IENDR

!    -------------------------------------------------------------------
!*       0.  ZERO OBS EQ.
!            ------------

IF(.NOT.LIMP_NOOLAP)THEN
  PSLU    (:,:) = _ZERO_
  PSLV    (:,:) = _ZERO_
  PSLT    (:,:) = _ZERO_
  PSLQ    (:,:) = _ZERO_
  PSLO3   (:,:) = _ZERO_
  PSLSP   (:)   = _ZERO_
  PSLCLW  (:,:) = _ZERO_
  PSLCIW  (:,:) = _ZERO_
  PSLCC   (:,:) = _ZERO_
  PSLTS   (:)   = _ZERO_
  PSLWS   (:)   = _ZERO_
  PSLSN   (:)   = _ZERO_
  PSLZ0   (:)   = _ZERO_
  PSLWL   (:)   = _ZERO_
  PSLDL   (:)   = _ZERO_
  PSLDM   (:)   = _ZERO_

  ISTARTS(:)=0
  ISTARTR(:)=0
  IENDS(:)=0
  IENDR(:)=0
ENDIF

IOU  =0
IOV  =IOU
IF(LGOMU)   IOV  =IOU+NFLEVG
IOT  =IOV
IF(LGOMV)   IOT  =IOV+NFLEVG
IOQ  =IOT
IF(LGOMT)   IOQ  =IOT+NFLEVG
IOO3 =IOQ
IF(LGOMQ)   IOO3 =IOQ+NFLEVG
IOCLW=IOO3
IF(LGOMO3)  IOCLW=IOO3+NFLEVG
IOCIW=IOCLW
IF(LGOMCLW) IOCIW=IOCLW+NFLEVG
IOCC =IOCIW
IF(LGOMCIW) IOCC =IOCIW+NFLEVG
ION  =IOCC
IF(LGOMCC)  ION  =IOCC+NFLEVG

ISU  =0
ISV  =ISU
IF(LGSMU)   ISV  =ISU+NFLEVG
IST  =ISV
IF(LGSMV)   IST  =ISV+NFLEVG
ISQ  =IST
IF(LGSMT)   ISQ  =IST+NFLEVG
ISO3 =ISQ
IF(LGSMQ)   ISO3 =ISQ+NFLEVG
ISCLW=ISO3
IF(LGSMO3)  ISCLW=ISO3+NFLEVG
ISCIW=ISCLW
IF(LGSMCLW) ISCIW=ISCLW+NFLEVG
ISCC =ISCIW
IF(LGSMCIW) ISCC =ISCIW+NFLEVG
ISN  =ISCC
IF(LGSMCC)  ISN  =ISCC+NFLEVG

ITS = NTSLOTNO
IOBSSEND = SUM(NOBSSENDAD(:,ITS))-NOBSSENDAD(MYPROC,ITS)
IOBSRECV = SUM(NOBSRECVAD(:,ITS))-NOBSRECVAD(MYPROC,ITS)
IF(.NOT.LIMP_NOOLAP) THEN
  LLRECV(:) = NOBSRECVAD(:,ITS) > 0
  LLRECV(MYPROC) = .FALSE.
  LLSEND(:) = NOBSSENDAD(:,ITS) > 0
  LLSEND(MYPROC) = .FALSE.
  IENDS(:) = 0
  ITAGSIGN  = MTAGOBSEQAD+2
ENDIF

ITAG  = MTAGOBSEQAD

IBUFLENP = MAX(ISN,ION)+8+2

ISS = 1
DO JROC=1,NPROC
  IF(JROC /= MYPROC) THEN
    ISTARTR(JROC) = ISS
    ISS = ISS+NOBSRECVAD(JROC,ITS)*IBUFLENP
  ENDIF
ENDDO
IENDR(:) = ISTARTR(:)

IF(LIMP_NOOLAP)THEN
  ISS = 1
  DO JROC=1,NPROC
    IF(JROC /= MYPROC) THEN
      ISTARTS(JROC) = ISS
      ISS = ISS+NOBSSENDAD(JROC,ITS)*IBUFLENP
    ENDIF
  ENDDO
ENDIF


IBUFLENS = IBUFLENP*IOBSSEND
ALLOCATE(ZBUFS(IBUFLENS))
IBUFLENR = IBUFLENP*IOBSRECV
ALLOCATE(ZBUFR(IBUFLENR))
IMAXSLEN = NCOMBFLEN/MAX(NPROC-1,1)

!    ----------------------------------------------------------------------
!*       1.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            ---------------------------------------

IF(LIMP_NOOLAP)THEN

!    ----------------------------------------------------------------------
!*           PACK SEND BUFFER
!           ------------------
  CALL GSTATS(1075,0)
!$OMP PARALLEL DO PRIVATE(JROC,IBP,ISEND,IOFF,IOFFG,JOBS,IOBS,ITYP,INUM,INUMA,J)
  DO JROC=1,NPROC-1

    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSENDAD(ISEND,ITS) > 0) THEN
      IBP = ISTARTS(ISEND)-1

      IOFF = NSTASENDAD(ISEND,ITS)  ! Offset within send ar.
      IOFFG = NSTAGLOBS(MYPROC,ITS) ! Offset in global arrays
      DO JOBS = 1,NOBSSENDAD(ISEND,ITS)
        IOBS = NLOCSENDAD(IOFF+JOBS)
        ITYP = NTYPEOBS(IOFFG+IOBS)
        INUM = KOBNUM(IOBS)
        INUMA = KOBNUMA(IOBS)


        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          DO J=1,NFLEVG
            IF(LGSMU)   ZBUFS(IBP+ISU+J)   = GSMU  (J,INUM)
            IF(LGSMV)   ZBUFS(IBP+ISV+J)   = GSMV  (J,INUM)
            IF(LGSMT)   ZBUFS(IBP+IST+J)   = GSMT  (J,INUM)
            IF(LGSMQ)   ZBUFS(IBP+ISQ+J)   = GSMQ  (J,INUM)
            IF(LGSMO3)  ZBUFS(IBP+ISO3+J)  = GSMO3 (J,INUM)
            IF(LGSMCLW) ZBUFS(IBP+ISCLW+J) = GSMCLW(J,INUM)
            IF(LGSMCIW) ZBUFS(IBP+ISCIW+J) = GSMCIW(J,INUM)
            IF(LGSMCC)  ZBUFS(IBP+ISCC+J)  = GSMCC (J,INUM)
          ENDDO
          IBP = IBP+ISN
          IF(.NOT.LGSMU) ZBUFS(IBP+1) = GSSUL(INUM)
          IF(.NOT.LGSMV) ZBUFS(IBP+2) = GSSVL(INUM)
          ZBUFS(IBP+3) = GSSP (INUM)
          ZBUFS(IBP+4) = GSSTS(INUM)
          ZBUFS(IBP+5) = GSSWS(INUM)
          ZBUFS(IBP+6) = GSSSN(INUM)
          ZBUFS(IBP+7) = GSSZ0(INUM)
          ZBUFS(IBP+8) = GSSWL(INUM)
          IBP = IBP+8

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          ZBUFS(IBP+1) = GSCU (INUM)
          ZBUFS(IBP+2) = GSCV (INUM)
          ZBUFS(IBP+3) = GSCT (INUM)
          ZBUFS(IBP+4) = GSCQ (INUM)
          ZBUFS(IBP+5) = GSCPS(INUM)
          ZBUFS(IBP+6) = GSCTS(INUM)
          ZBUFS(IBP+7) = GSCZ0(INUM)
          IBP = IBP+7
        ELSEIF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
         &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
         &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
         &ITYP == NPAOB  ) THEN
!            Copy model variables for conventional obs operators
          DO J=1,NFLEVG
            IF(LGOMU)   ZBUFS(IBP+IOU+J)   = GOMU  (J,INUM)
            IF(LGOMV)   ZBUFS(IBP+IOV+J)   = GOMV  (J,INUM)
            IF(LGOMT)   ZBUFS(IBP+IOT+J)   = GOMT  (J,INUM)
            IF(LGOMQ)   ZBUFS(IBP+IOQ+J)   = GOMQ  (J,INUM)
            IF(LGOMO3)  ZBUFS(IBP+IOO3+J)  = GOMO3 (J,INUM)
            IF(LGOMCLW) ZBUFS(IBP+IOCLW+J) = GOMCLW(J,INUM)
            IF(LGOMCIW) ZBUFS(IBP+IOCIW+J) = GOMCIW(J,INUM)
            IF(LGOMCC)  ZBUFS(IBP+IOCC+J)  = GOMCC (J,INUM)
          ENDDO
          IBP = IBP+ION
          ZBUFS(IBP+1) = GOSP (INUM) 
          ZBUFS(IBP+2) = GOSTS(INUM)
          ZBUFS(IBP+3) = GOSWS(INUM)
          ZBUFS(IBP+4) = GOSSN(INUM)
          ZBUFS(IBP+5) = GOSZ0(INUM)
          ZBUFS(IBP+6) = GOSWL(INUM)
          IBP = IBP+6
        ELSE
          CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
        ENDIF
        ZBUFS(IBP+1) = ECDL  (INUMA)
        ZBUFS(IBP+2) = ECDM  (INUMA)
        IBP = IBP+2
      ENDDO
      IF (IBP > IBUFLENS) THEN
        WRITE(NULERR,*) ' MPOBSEQAD:',MYPROC,ISEND,IBP,IBUFLENS
        CALL ABOR1(' MPOBSEQAD: SEND BUFFER TOO SMALL')
      ENDIF
      IENDS(ISEND)=IBP
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1075,1)

! ------------------------------------------------------------------
!
!       SEND/RECEIVE MESSAGES
!       ---------------------

  CALL GSTATS(514,0)
  CALL MPL_BARRIER(CDSTRING='MPOBSEQAD:')

  DO JROC=1,NPROC-1
    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSENDAD(ISEND,ITS) > 0) THEN
      CALL MPL_SEND(ZBUFS(ISTARTS(ISEND):IENDS(ISEND)),&
       & KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
       & CDSTRING='MPOBSEQAD:')
    ENDIF
  ENDDO

  DO JROC=1,NPROC-1
    IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
    IF(NOBSRECVAD(IRECV,ITS) > 0) THEN
      ISTR=ISTARTR(IRECV)
      IEND=ISTARTR(IRECV)+NOBSRECVAD(IRECV,ITS)*IBUFLENP-1
      CALL MPL_RECV(ZBUFR(ISTR:IEND), KSOURCE=NPRCIDS(IRECV), &
               & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
               & KOUNT=ILRECV(IRECV),CDSTRING='MPOBSEQAD:')
    ENDIF
  ENDDO

  DO JROC=1,NPROC-1
    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSENDAD(ISEND,ITS) > 0) THEN
      CALL MPL_WAIT(ZBUFS, KREQUEST=ISENDREQ(JROC), &
           CDSTRING='MPOBSEQAD: WAIT FOR SEND' )
    ENDIF
  ENDDO
  CALL GSTATS(514,1)

! ------------------------------------------------------------------
!
!      UNPACK RECEIVE BUFFER
!      ---------------------

  CALL GSTATS(1076,0)
!$OMP PARALLEL DO PRIVATE(J)
  DO J=1,NFLEVG
    PSLU    (:,J) = _ZERO_
    PSLV    (:,J) = _ZERO_
    PSLT    (:,J) = _ZERO_
    PSLQ    (:,J) = _ZERO_
    PSLO3   (:,J) = _ZERO_
    PSLCLW  (:,J) = _ZERO_
    PSLCIW  (:,J) = _ZERO_
    PSLCC   (:,J) = _ZERO_
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1076,1)
  PSLTS   (:)   = _ZERO_
  PSLWS   (:)   = _ZERO_
  PSLSN   (:)   = _ZERO_
  PSLZ0   (:)   = _ZERO_
  PSLWL   (:)   = _ZERO_
  PSLSP   (:)   = _ZERO_

  CALL GSTATS(1077,0)
!$OMP PARALLEL DO PRIVATE(JROC,IRECV,IBP,IOFF,JOBS,IOBS,ITYP)
  DO JROC=1,NPROC-1
    IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
    IF(NOBSRECVAD(IRECV,ITS) > 0) THEN

      IBP = ISTARTR(IRECV)-1
      IOFF = NSTARECVAD(IRECV,ITS)
      DO JOBS = 1,NOBSRECVAD(IRECV,ITS)
        IOBS = NGLOBKEYAD(IOFF+JOBS)
        ITYP = NTYPRECVAD(IOFF+JOBS)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          IF(LGSMU)   PSLU  (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISU+1:IBP+ISU+NFLEVG)
          IF(LGSMV)   PSLV  (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISV+1:IBP+ISV+NFLEVG)
          IF(LGSMT)   PSLT  (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+IST+1:IBP+IST+NFLEVG)
          IF(LGSMQ)   PSLQ  (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISQ+1:IBP+ISQ+NFLEVG)
          IF(LGSMO3)  PSLO3 (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISO3+1:IBP+ISO3+NFLEVG)
          IF(LGSMCLW) PSLCLW(IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISCLW+1:IBP+ISCLW+NFLEVG)
          IF(LGSMCIW) PSLCIW(IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISCIW+1:IBP+ISCIW+NFLEVG)
          IF(LGSMCC)  PSLCC (IOBS,1:NFLEVG)=&
           & ZBUFR(IBP+ISCC+1:IBP+ISCC+NFLEVG)

          IBP = IBP+ISN
          IF(.NOT.LGSMU) PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
          IF(.NOT.LGSMV) PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
          PSLSP(IOBS)        = ZBUFR(IBP+3)
          PSLTS(IOBS)        = ZBUFR(IBP+4)
          PSLWS(IOBS)        = ZBUFR(IBP+5)
          PSLSN(IOBS)        = ZBUFR(IBP+6)
          PSLZ0(IOBS)        = ZBUFR(IBP+7)
          PSLWL(IOBS)        = ZBUFR(IBP+8)
          IBP = IBP+8

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
          PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
          PSLT (IOBS,NFLEVG) = ZBUFR(IBP+3)
          PSLQ (IOBS,NFLEVG) = ZBUFR(IBP+4)
          PSLSP(IOBS)        = ZBUFR(IBP+5)
          PSLTS(IOBS)        = ZBUFR(IBP+6)
          PSLZ0(IOBS)        = ZBUFR(IBP+7)
          IBP = IBP+7
        ELSEIF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
         &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
         &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
         &ITYP == NPAOB  ) THEN
!            Copy model variables for conventional obs operators
          DO J=1,NFLEVG
            IF(LGOMU)   PSLU  (IOBS,J)=ZBUFR(IBP+IOU+J)
            IF(LGOMV)   PSLV  (IOBS,J)=ZBUFR(IBP+IOV+J)
            IF(LGOMT)   PSLT  (IOBS,J)=ZBUFR(IBP+IOT+J)
            IF(LGOMQ)   PSLQ  (IOBS,J)=ZBUFR(IBP+IOQ+J)
            IF(LGOMO3)  PSLO3 (IOBS,J)=ZBUFR(IBP+IOO3+J)
            IF(LGOMCLW) PSLCLW(IOBS,J)=ZBUFR(IBP+IOCLW+J)
            IF(LGOMCIW) PSLCIW(IOBS,J)=ZBUFR(IBP+IOCIW+J)
            IF(LGOMCC)  PSLCC (IOBS,J)=ZBUFR(IBP+IOCC+J)
          ENDDO
          IBP = IBP+ION
          PSLSP(IOBS) = ZBUFR(IBP+1)
          PSLTS(IOBS) = ZBUFR(IBP+2)
          PSLWS(IOBS) = ZBUFR(IBP+3)
          PSLSN(IOBS) = ZBUFR(IBP+4)
          PSLZ0(IOBS) = ZBUFR(IBP+5)
          PSLWL(IOBS) = ZBUFR(IBP+6)
          IBP = IBP+6

        ELSE
          WRITE(NULERR,'(A,3I8)') ' MPOBSEQAD:UNKNOWN OBS TYPE',&
           &JOBS,IOBS,ITYP
          CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
        ENDIF
        PSLDL(IOBS) = ZBUFR(IBP+1)
        PSLDM(IOBS) = ZBUFR(IBP+2)
        IBP = IBP+2

      ENDDO

      IF(IBP-ISTARTR(IRECV)+1 /= ILRECV(IRECV)) THEN
        WRITE(NULERR,*)'MYPROC,IRECV,IBP,ILRECV(IRECV),ISTARTR(IRECV) ',&
         &MYPROC,IRECV,IBP,ILRECV(IRECV),ISTARTR(IRECV)
        CALL ABOR1(' MPOBSEQAD: IBP /= ILRECV ')
      ENDIF

    ENDIF

  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1077,1)

!    ------------------------------------------------------------------
ELSE ! .NOT.LIMP_NOOLAP
!    ------------------------------------------------------------------

  IBP = 0
  DO JROC=1,NPROC-1

!*             SEND

    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSENDAD(ISEND,ITS) > 0) THEN
      ISTARTS(ISEND) = IBP+1

!*              PACK SEND BUFFER

      IOFF = NSTASENDAD(ISEND,ITS)  ! Offset within send ar.
      IOFFG = NSTAGLOBS(MYPROC,ITS) ! Offset in global arrays
!$OMP PARALLEL DO PRIVATE(JOBS,IOBS,ITYP,INUM,INUMA,J)
      DO JOBS = 1,NOBSSENDAD(ISEND,ITS)
        IOBS = NLOCSENDAD(IOFF+JOBS)
        ITYP = NTYPEOBS(IOFFG+IOBS)
        INUM = KOBNUM(IOBS)
        INUMA = KOBNUMA(IOBS)

        IF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
         &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
         &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
         &ITYP == NPAOB  ) THEN
!            Copy model variables for conventional obs operators
!OCL NOVREC
          DO J=1,NFLEVG
            IF(LGOMU)   ZBUFS(IBP+IOU+J)   = GOMU  (J,INUM)
            IF(LGOMV)   ZBUFS(IBP+IOV+J)   = GOMV  (J,INUM)
            IF(LGOMT)   ZBUFS(IBP+IOT+J)   = GOMT  (J,INUM)
            IF(LGOMQ)   ZBUFS(IBP+IOQ+J)   = GOMQ  (J,INUM)
            IF(LGOMO3)  ZBUFS(IBP+IOO3+J)  = GOMO3 (J,INUM)
            IF(LGOMCLW) ZBUFS(IBP+IOCLW+J) = GOMCLW(J,INUM)
            IF(LGOMCIW) ZBUFS(IBP+IOCIW+J) = GOMCIW(J,INUM)
            IF(LGOMCC)  ZBUFS(IBP+IOCC+J)  = GOMCC (J,INUM)
          ENDDO
          IBP = IBP+ION
          ZBUFS(IBP+1) = GOSP (INUM)
          ZBUFS(IBP+2) = GOSTS(INUM)
          ZBUFS(IBP+3) = GOSWS(INUM)
          ZBUFS(IBP+4) = GOSSN(INUM)
          ZBUFS(IBP+5) = GOSZ0(INUM)
          ZBUFS(IBP+6) = GOSWL(INUM)
          IBP = IBP+6

        ELSEIF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
!OCL NOVREC
          DO J=1,NFLEVG
            IF(LGSMU)   ZBUFS(IBP+ISU+J)   = GSMU  (J,INUM)
            IF(LGSMV)   ZBUFS(IBP+ISV+J)   = GSMV  (J,INUM)
            IF(LGSMT)   ZBUFS(IBP+IST+J)   = GSMT  (J,INUM)
            IF(LGSMQ)   ZBUFS(IBP+ISQ+J)   = GSMQ  (J,INUM)
            IF(LGSMO3)  ZBUFS(IBP+ISO3+J)  = GSMO3 (J,INUM)
            IF(LGSMCLW) ZBUFS(IBP+ISCLW+J) = GSMCLW(J,INUM)
            IF(LGSMCIW) ZBUFS(IBP+ISCIW+J) = GSMCIW(J,INUM)
            IF(LGSMCC)  ZBUFS(IBP+ISCC+J)  = GSMCC (J,INUM)
          ENDDO
          IBP = IBP+ISN
          IF(.NOT.LGSMU) ZBUFS(IBP+1) = GSSUL(INUM)
          IF(.NOT.LGSMV) ZBUFS(IBP+2) = GSSVL(INUM)
          ZBUFS(IBP+3) = GSSP (INUM)
          ZBUFS(IBP+4) = GSSTS(INUM)
          ZBUFS(IBP+5) = GSSWS(INUM)
          ZBUFS(IBP+6) = GSSSN(INUM)
          ZBUFS(IBP+7) = GSSZ0(INUM)
          ZBUFS(IBP+8) = GSSWL(INUM)
          IBP = IBP+8

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          ZBUFS(IBP+1) = GSCU (INUM)
          ZBUFS(IBP+2) = GSCV (INUM)
          ZBUFS(IBP+3) = GSCT (INUM)
          ZBUFS(IBP+4) = GSCQ (INUM)
          ZBUFS(IBP+5) = GSCPS(INUM)
          ZBUFS(IBP+6) = GSCTS(INUM)
          ZBUFS(IBP+7) = GSCZ0(INUM)
          IBP = IBP+7
        ELSE
          CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
        ENDIF
        ZBUFS(IBP+1) = ECDL  (INUMA)
        ZBUFS(IBP+2) = ECDM  (INUMA)
        IBP = IBP+2
      ENDDO
!$OMP END PARALLEL DO

!*              SEND MESSAGE

      IF (IBP > IBUFLENS) THEN
        WRITE(NULERR,*) ' MPOBSEQAD:',MYPROC,ISEND,IBP,IBUFLENS
        CALL ABOR1(' MPOBSEQAD: SEND BUFFER TOO SMALL')
      ENDIF

      ISTS = ISTARTS(ISEND)
      IF( IBP-ISTS+1 < IMAXSLEN ) THEN
        LLSEND(ISEND) = .FALSE.
        IEND = IBP
      ELSE
        ISTARTS(ISEND) = ISTARTS(ISEND)+IMAXSLEN
        IENDS(ISEND) = IBP
        IEND = ISTS+IMAXSLEN-1
      ENDIF
      CALL MPL_SEND(ZBUFS(ISTS:IEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
               &   CDSTRING='MPOBSEQAD:')

    ENDIF
  ENDDO


!*             RECEIVE MESSAGES AND SEND REMAINDERS
!              ------------------------------------

  DO

    IF (.NOT.(ANY(LLSEND(:)).OR.ANY(LLRECV(:)))) EXIT

!          3.1 SEND POSSIBLE REMAINDERS

    DO JROC=1,NPROC-1
      ISEND = MOD(MYPROC+JROC-1,NPROC)+1
      IF (LLSEND(ISEND)) THEN
        LLWAIT = .FALSE.
        CALL MPL_PROBE(KSOURCE=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
          & LDWAIT=LLWAIT,LDFLAG=LLEXIST,CDSTRING='MPOBSEQAD:')
        IF (LLEXIST) THEN
          CALL MPL_RECV(ZSIGN(1:1),KSOURCE=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
           & CDSTRING='MPOBSEQAD:')
          IBP = IENDS(ISEND)
          ISTS = ISTARTS(ISEND)
          IF( IBP-ISTS+1 < IMAXSLEN ) THEN
            LLSEND(ISEND) = .FALSE.
            IEND=IBP
          ELSE
            ISTARTS(ISEND) = ISTARTS(ISEND)+IMAXSLEN
            IEND = ISTS+IMAXSLEN-1
          ENDIF
          CALL MPL_SEND(ZBUFS(ISTS:IEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
               &   CDSTRING='MPOBSEQAD:')
        ENDIF
      ENDIF
    ENDDO


!*              RECEIVE MESSAGE

    LLEXIST = .FALSE.
    LLALLRECV = .FALSE.
    DO JROC=1,NPROC-1
      IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
      IF(LLRECV(IRECV)) THEN
        LLWAIT = .FALSE.
        CALL MPL_PROBE(KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
          & LDWAIT=LLWAIT,LDFLAG=LLEXIST,CDSTRING='MPOBSEQAD:')
        IF (LLEXIST) EXIT
      ENDIF
    ENDDO
    IF(LLEXIST) THEN
      CALL MPL_RECV(ZBUFR(IENDR(IRECV):IENDR(IRECV)+IBUFLENR-1), &
       & KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,KOUNT=ILRECV(1),CDSTRING='MPOBSEQAD:')

      IENDR(IRECV) = IENDR(IRECV)+ILRECV(1)
      IF (ILRECV(1) == IMAXSLEN) THEN
        ISEND = IRECV
        CALL MPL_SEND(ZSIGN(1:1),KDEST=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
               &   CDSTRING='MPOBSEQAD:')
      ELSE
        LLRECV(IRECV) = .FALSE.
        LLALLRECV = .TRUE.
      ENDIF
    ENDIF

!*             UNPACK RECEIVE BUFFER

    IF (LLALLRECV) THEN
      IBP = ISTARTR(IRECV)-1
      IOFF = NSTARECVAD(IRECV,ITS)
!$OMP PARALLEL DO PRIVATE(JOBS,IOBS,ITYP,J)
      DO JOBS = 1,NOBSRECVAD(IRECV,ITS)
        IOBS = NGLOBKEYAD(IOFF+JOBS)
        ITYP = NTYPRECVAD(IOFF+JOBS)

        IF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
         &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
         &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
         &ITYP == NPAOB  ) THEN
!            Copy model variables for conventional obs operators
          DO J=1,NFLEVG
            IF(LGOMU)   PSLU  (IOBS,J)=ZBUFR(IBP+IOU+J)
            IF(LGOMV)   PSLV  (IOBS,J)=ZBUFR(IBP+IOV+J)
            IF(LGOMT)   PSLT  (IOBS,J)=ZBUFR(IBP+IOT+J)
            IF(LGOMQ)   PSLQ  (IOBS,J)=ZBUFR(IBP+IOQ+J)
            IF(LGOMO3)  PSLO3 (IOBS,J)=ZBUFR(IBP+IOO3+J)
            IF(LGOMCLW) PSLCLW(IOBS,J)=ZBUFR(IBP+IOCLW+J)
            IF(LGOMCIW) PSLCIW(IOBS,J)=ZBUFR(IBP+IOCIW+J)
            IF(LGOMCC)  PSLCC (IOBS,J)=ZBUFR(IBP+IOCC+J)
          ENDDO
          IBP = IBP+ION
          PSLSP(IOBS) = ZBUFR(IBP+1)
          PSLTS(IOBS) = ZBUFR(IBP+2)
          PSLWS(IOBS) = ZBUFR(IBP+3)
          PSLSN(IOBS) = ZBUFR(IBP+4)
          PSLZ0(IOBS) = ZBUFR(IBP+5)
          PSLWL(IOBS) = ZBUFR(IBP+6)
          IBP = IBP+6

        ELSEIF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          DO J=1,NFLEVG
            IF(LGSMU)   PSLU  (IOBS,J)=ZBUFR(IBP+ISU+J)
            IF(LGSMV)   PSLV  (IOBS,J)=ZBUFR(IBP+ISV+J)
            IF(LGSMT)   PSLT  (IOBS,J)=ZBUFR(IBP+IST+J)
            IF(LGSMQ)   PSLQ  (IOBS,J)=ZBUFR(IBP+ISQ+J)
            IF(LGSMO3)  PSLO3 (IOBS,J)=ZBUFR(IBP+ISO3+J)
            IF(LGSMCLW) PSLCLW(IOBS,J)=ZBUFR(IBP+ISCLW+J)
            IF(LGSMCIW) PSLCIW(IOBS,J)=ZBUFR(IBP+ISCIW+J)
            IF(LGSMCC)  PSLCC (IOBS,J)=ZBUFR(IBP+ISCC+J)
          ENDDO
          IBP = IBP+ISN
          IF(.NOT.LGSMU) PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
          IF(.NOT.LGSMV) PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
          PSLSP(IOBS)        = ZBUFR(IBP+3)
          PSLTS(IOBS)        = ZBUFR(IBP+4)
          PSLWS(IOBS)        = ZBUFR(IBP+5)
          PSLSN(IOBS)        = ZBUFR(IBP+6)
          PSLZ0(IOBS)        = ZBUFR(IBP+7)
          PSLWL(IOBS)        = ZBUFR(IBP+8)
          IBP = IBP+8

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
          PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
          PSLT (IOBS,NFLEVG) = ZBUFR(IBP+3)
          PSLQ (IOBS,NFLEVG) = ZBUFR(IBP+4)
          PSLSP(IOBS)        = ZBUFR(IBP+5)
          PSLTS(IOBS)        = ZBUFR(IBP+6)
          PSLZ0(IOBS)        = ZBUFR(IBP+7)
          IBP = IBP+7
        ELSE
          WRITE(NULERR,'(A,3I8)') ' MPOBSEQAD:UNKNOWN OBS TYPE',&
           &JOBS,IOBS,ITYP
          CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
        ENDIF
        PSLDL(IOBS) = ZBUFR(IBP+1)
        PSLDM(IOBS) = ZBUFR(IBP+2)
        IBP = IBP+2

      ENDDO
!$OMP END PARALLEL DO


      IF(IBP /= IENDR(IRECV)-1) THEN
        WRITE(NULERR,*)'MYPROC,IRECV,IBP,IENDR(IRECV) ',&
         &MYPROC,IRECV,IBP,IENDR(IRECV)
        CALL ABOR1(' MPOBSEQAD: IBP /= IENDR(IRECV)-1 ')
      ENDIF

    ENDIF

  ENDDO

  CALL MPL_BARRIER(CDSTRING='MPOBSEQAD:')
ENDIF ! LIMP_NOOLAP

!    ------------------------------------------------------------------
!*       2.  COPY YOUR OWN OBS.EQ. TO RECEIVE ARRAYS
!            ---------------------------------------

IOFFS = NSTASENDAD(MYPROC,ITS)
IOFFR = NSTARECVAD(MYPROC,ITS)
CALL GSTATS(1078,0)
!$OMP PARALLEL DO PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUM,J)
DO JOBS=1,NOBSSENDAD(MYPROC,ITS)
  IOBSL = NGLOBKEYAD(IOFFR+JOBS)
  IOBS  = NLOCSENDAD(IOFFS+JOBS)
  ITYP = KOBTYP(IOBS)
  INUM = KOBNUM(IOBS)
  IF (ITYP == NSATEM) THEN
    DO J=1,NFLEVG
      IF(LGSMU  ) PSLU  (IOBSL,J) = GSMU  (J,INUM)
      IF(LGSMV  ) PSLV  (IOBSL,J) = GSMV  (J,INUM) 
      IF(LGSMT  ) PSLT  (IOBSL,J) = GSMT  (J,INUM)
      IF(LGSMQ  ) PSLQ  (IOBSL,J) = GSMQ  (J,INUM)
      IF(LGSMO3 ) PSLO3 (IOBSL,J) = GSMO3 (J,INUM)
      IF(LGSMCLW) PSLCLW(IOBSL,J) = GSMCLW(J,INUM)
      IF(LGSMCIW) PSLCIW(IOBSL,J) = GSMCIW(J,INUM)
      IF(LGSMCC ) PSLCC (IOBSL,J) = GSMCC (J,INUM)
    ENDDO
  ELSEIF(ITYP /= NSCATT) THEN
    DO J=1,NFLEVG
      IF(LGOMU  ) PSLU  (IOBSL,J) = GOMU  (J,INUM)
      IF(LGOMV  ) PSLV  (IOBSL,J) = GOMV  (J,INUM)
      IF(LGOMT  ) PSLT  (IOBSL,J) = GOMT  (J,INUM)
      IF(LGOMQ  ) PSLQ  (IOBSL,J) = GOMQ  (J,INUM)
      IF(LGOMO3 ) PSLO3 (IOBSL,J) = GOMO3 (J,INUM)
      IF(LGOMCLW) PSLCLW(IOBSL,J) = GOMCLW(J,INUM)
      IF(LGOMCIW) PSLCIW(IOBSL,J) = GOMCIW(J,INUM)
      IF(LGOMCC ) PSLCC (IOBSL,J) = GOMCC (J,INUM)
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
!OCL NOVREC
!$OMP PARALLEL DO PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUM,INUMA)
DO JOBS=1,NOBSSENDAD(MYPROC,ITS)
  IOBSL = NGLOBKEYAD(IOFFR+JOBS)
  IOBS  = NLOCSENDAD(IOFFS+JOBS)
  ITYP = KOBTYP(IOBS)
  INUM = KOBNUM(IOBS)
  INUMA = KOBNUMA(IOBS)
  IF (ITYP == NSATEM) THEN
    IF(.NOT.LGSMU) PSLU (IOBSL,NFLEVG) = GSSUL(INUM)
    IF(.NOT.LGSMV) PSLV (IOBSL,NFLEVG) = GSSVL(INUM)
    PSLSP(IOBSL) = GSSP (INUM)
    PSLTS(IOBSL) = GSSTS(INUM)
    PSLWS(IOBSL) = GSSWS(INUM)
    PSLSN(IOBSL) = GSSSN(INUM)
    PSLZ0(IOBSL) = GSSZ0(INUM)
    PSLWL(IOBSL) = GSSWL(INUM)
  ELSEIF (ITYP == NSCATT) THEN
    PSLU (IOBSL,NFLEVG) = GSCU (INUM)
    PSLV (IOBSL,NFLEVG) = GSCV (INUM)
    PSLT (IOBSL,NFLEVG) = GSCT (INUM)
    PSLQ (IOBSL,NFLEVG) = GSCQ (INUM)
    PSLSP(IOBSL) = GSCPS(INUM)
    PSLTS(IOBSL) = GSCTS(INUM)
    PSLZ0(IOBSL) = GSCZ0(INUM)
  ELSE
    PSLSP(IOBSL) = GOSP (INUM)
    PSLTS(IOBSL) = GOSTS(INUM)
    PSLWS(IOBSL) = GOSWS(INUM)
    PSLSN(IOBSL) = GOSSN(INUM)
    PSLZ0(IOBSL) = GOSZ0(INUM)
    PSLWL(IOBSL) = GOSWL(INUM)
  ENDIF
  PSLDL(IOBSL) = ECDL  (INUMA)
  PSLDM(IOBSL) = ECDM  (INUMA)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1078,1)

!    ------------------------------------------------------------------

DEALLOCATE(ZBUFS)
DEALLOCATE(ZBUFR)


!    -------------------------------------------------------------------
RETURN
END SUBROUTINE MPOBSEQAD
