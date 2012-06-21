SUBROUTINE MPOBSEQ(&
  &KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBNUMA,LDMVO5,&
  &PSLU     ,PSLV     ,PSLT     ,PSLQ     ,PSLO3 ,&
  &PSLCLW   ,PSLCIW   ,PSLCC    ,PSLEZ    ,PSLEH ,&
  &PSLSP    ,PSLEST   ,&
  &PSLTS    ,PSLWS    ,PSLSN    ,PSLZ0    ,PSLWL ,&
  &PSLCORI  ,PSLALBE  ,PSLEMIS  ,PSLLSMA  ,&
  &PSLVEGE  ,&
  &PSLCI    ,PSLCVH   ,PSLCVL   ,PSLTVH   ,PSLTVL,&
  &PSLPRWA  ,PSLPRSN  ,PSLARG   ,PSLSAB   ,&
  &PSLHV    ,PSLZ0H   ,PSLOROG  ,PSLDL    ,PSLDM ,&
  &PSLXTS   ,PSLXWS   ,PSLXWP   ,PSLXSN   ,PSLXTP,&
  &PSLESN   ,PSLET2   ,PSLEH2   ,PSLEV1   ,PSLSST )

!**** *MPOBSEQ* Message passing of obs.eq.

!     Purpose :  Exchange GOM arrays
!     -------

!     Interface : CALL MPOBSEQ(..)
!     ---------

!       Explicit arguments : KPROMB = number of observations processed in SLINT
!       ------------------   KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMBMP) = obs types
!                            PSLU etc. - interpolated obs eq.

!       Implicit arguments : 
!       ------------------

!     Externals :   MPL_RECV - receive message
!     ---------     MPL_SEND - send message

!     Author : Mats Hamrud *ECMWF*
!     ------

!     Modifications :
!     -------------
!     95-12-08 M.Hamrud    Original
!     96-12-01 M.Hamrud    : 4-D var
!     97-02-22 B. Urban    : Added PSLXTS,PSLXWS,PSLXWP,PSLXSN,PSLXTP
!                            (surface climatology for Canari)
!     97-06-02 F.Taillefer : Add DL and DM arrays
!     97-11-17 E.Andersson : Introduce CIW and O3, Flexinle GOM-arrays.
!     97-10-10 F.Taillefer : Add model errors arrays (for Canari)
!     98-07-10 F.Taillefer : Adapt to CANARI (cycle 19 changes)
!     99-08-06 P.Moll      : Pb LOBSTL pour les champs constants 
!     99-09-01 P.Viterbo   : Surface tiles
!     00-09-01 D.Dent      : MPE to MPL conversion
!     02-05-22 F.Taillefer : Add SST array (possible land/sea obs)
!     02-08-01 D. Salmond  : LIMP_NOOLAP Option for non-overlapping
!                            message passing and buffer packing
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : NPROC    ,LCANARI  ,LCASIG
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMPHY   , ONLY : LSOLV
USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
USE YOMGLOBS , ONLY : MAXSENDOBS,MAXRECVOBS,NOBSSEND ,NSTASEND ,&
                     &NTYPSEND ,NOBSRECV ,NSTARECV ,NLOCRECV
USE YOMECTAB , ONLY : NTSLOTNO
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NCOMBFLEN,LIMP_NOOLAP
USE YOMMPI   , ONLY : MREALT
USE YOMVRTL  , ONLY : LOBSTL
USE YOMTAG   , ONLY : MTAGOBSEQ
USE QARBUR   , ONLY : EMMH     ,EMMZ     ,EMMST    ,&
                     &EMMSN    ,EMMT2    ,EMMH2    ,EMMV1
USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,&
                     &GOMCLW   ,GOMCIW   ,GOMCC    ,&
                     &GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,GOMO35   ,&
                     &GOMCLW5  ,GOMCIW5  ,GOMCC5   ,&
                     &GOSP     ,GOSTS    ,GOSST    ,&
                     &GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,&
                     &GOSP5    ,GOSTS5   ,&
                     &GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,&
                     &GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,&
                     &GSMCLW   ,GSMCIW   ,GSMCC    ,&
                     &GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,GSMO35   ,&
                     &GSMCLW5  ,GSMCIW5  ,GSMCC5   ,&
                     &GSSP     ,GSSTS    ,GSSWS    ,&
                     &GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,&
                     &GSSP5    ,GSSTS5   ,GSSWS5   ,&
                     &GSSSN5   ,GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,&
                     &GSCU     ,GSCV     ,GSCT     ,GSCQ     ,&
                     &GSCPS    ,GSCTS    ,GSCZ0    ,&
                     &GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,&
                     &GSCPS5   ,GSCTS5   ,GSCZ05   ,&
                     &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,&
                     &LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
                     &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,&
                     &LGSMCLW  ,LGSMCIW  ,LGSMCC

USE YOMCTOBS , ONLY : ECALBE   ,ECCORI   ,ECEMIS   ,ECLSMA   ,&
                     &ECOROG   ,ECVEGE   ,&
                     &ECCI     ,ECCVH    ,ECCVL    ,ECTVH    ,ECTVL    ,&
                     &ECPRWA   ,ECPRSN   ,ECARG    ,&
                     &ECSAB    ,ECHV     ,ECZ0H    ,ECDL     ,ECDM     ,&
                     &ECCLITS  ,ECCLITP  ,ECCLIWS  ,ECCLIWP  ,ECCLISN
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

INTEGER_M :: KPROMB,KPROMBMP

INTEGER_M, INTENT(IN) :: KOBTYP  (KPROMBMP)
INTEGER_M, INTENT(IN) :: KOBNUM  (KPROMBMP)
INTEGER_M, INTENT(IN) :: KOBNUMA (KPROMBMP)
LOGICAL, INTENT(IN) :: LDMVO5

REAL_B, INTENT(IN) :: PSLU   (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLV   (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLT   (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLQ   (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLO3  (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLCLW (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLCIW (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLCC  (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLEZ  (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLEH  (KPROMB,NFLEVG)
REAL_B, INTENT(IN) :: PSLEST (KPROMB)
REAL_B, INTENT(IN) :: PSLSP  (KPROMB)
REAL_B, INTENT(IN) :: PSLTS  (KPROMB)
REAL_B, INTENT(IN) :: PSLWS  (KPROMB)
REAL_B, INTENT(IN) :: PSLSN  (KPROMB)
REAL_B, INTENT(IN) :: PSLZ0  (KPROMB)
REAL_B, INTENT(IN) :: PSLWL  (KPROMB)
REAL_B, INTENT(IN) :: PSLDL  (KPROMB)
REAL_B, INTENT(IN) :: PSLDM  (KPROMB)
REAL_B, INTENT(IN) :: PSLOROG(KPROMB)
REAL_B, INTENT(IN) :: PSLCORI(KPROMB)
REAL_B, INTENT(IN) :: PSLALBE(KPROMB)
REAL_B, INTENT(IN) :: PSLEMIS(KPROMB)
REAL_B, INTENT(IN) :: PSLLSMA(KPROMB)
REAL_B, INTENT(IN) :: PSLVEGE(KPROMB)
REAL_B, INTENT(IN) :: PSLCI  (KPROMB)
REAL_B, INTENT(IN) :: PSLCVH (KPROMB)
REAL_B, INTENT(IN) :: PSLCVL (KPROMB)
REAL_B, INTENT(IN) :: PSLTVH (KPROMB)
REAL_B, INTENT(IN) :: PSLTVL (KPROMB)
REAL_B, INTENT(IN) :: PSLPRWA(KPROMB)
REAL_B, INTENT(IN) :: PSLPRSN(KPROMB)
REAL_B, INTENT(IN) :: PSLARG (KPROMB)
REAL_B, INTENT(IN) :: PSLSAB (KPROMB)
REAL_B, INTENT(IN) :: PSLHV  (KPROMB)
REAL_B, INTENT(IN) :: PSLZ0H (KPROMB)
REAL_B, INTENT(IN) :: PSLXTS (KPROMB)
REAL_B, INTENT(IN) :: PSLXWS (KPROMB)
REAL_B, INTENT(IN) :: PSLXWP (KPROMB)
REAL_B, INTENT(IN) :: PSLXSN (KPROMB)
REAL_B, INTENT(IN) :: PSLXTP (KPROMB)
REAL_B, INTENT(IN) :: PSLESN (KPROMB)
REAL_B, INTENT(IN) :: PSLET2 (KPROMB)
REAL_B, INTENT(IN) :: PSLEH2 (KPROMB)
REAL_B, INTENT(IN) :: PSLEV1 (KPROMB)
REAL_B, INTENT(IN) :: PSLSST (KPROMB)

REAL_B,ALLOCATABLE :: ZBUFS(:) ! Send buffer
REAL_B,ALLOCATABLE :: ZBUFR(:) ! Receive buffer
REAL_B ZSIGN(1)

INTEGER_M :: IBP, IBUFLENR, IBUFLENS, &
            &INUM, INUMA, IOBS, IOBSL, IOCC, IOCIW, IOCLW, &
            &IOFF, IOFFR, IOFFS, IOFFTS, ION, IOO3, IOQ, &
            &IOT, IOU, IOV, IRECV, ISCC, ISCIW, &
            &ISCLW, ISEND, ISN, ISO3, ISQ, IST, ISU, ISV, &
            &ITAG, ITS, ITYP, J, JLEV, JOBS, JROC, IOBSSEND, &
            &IOBSRECV, ITAGSIGN, IBUFLENP, ISS, IMAXSLEN, &
            &ISTS, ILRECV(NPROC), IEND,ISTR
             
INTEGER_M, DIMENSION(NPROC) :: ISTARTS,IENDS
INTEGER_M, DIMENSION(NPROC) :: ISTARTR,IENDR

INTEGER_M :: ISENDREQ(NPROC-1)
LOGICAL LLWAIT, LLEXIST, LLALLRECV

LOGICAL  LLRECV(NPROC),LLSEND(NPROC)

!    -------------------------------------------------------------------
!*       1.  SETUPS.
!            ------

IF(.NOT.LIMP_NOOLAP)THEN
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

IF (.NOT.LCANARI.AND.LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL).AND.NSTEP.EQ.0) THEN
  IF(ALLOCATED(ECARG)) ECARG(:) = _ZERO_
  IF(ALLOCATED(ECSAB)) ECSAB(:) = _ZERO_
  IF(ALLOCATED(ECHV )) ECHV(:)  = _ZERO_
  IF(ALLOCATED(ECZ0H)) ECZ0H(:) = _ZERO_
ENDIF

!    -------------------------------------------------------------------
!*       2.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            --------------------------------------

ITS = NTSLOTNO
IOBSSEND = SUM(NOBSSEND(:,ITS))-NOBSSEND(MYPROC,ITS)
IOBSRECV = SUM(NOBSRECV(:,ITS))-NOBSRECV(MYPROC,ITS)
IF(.NOT.LIMP_NOOLAP)THEN
  LLRECV(:) = NOBSRECV(:,ITS) > 0
  LLRECV(MYPROC) = .FALSE.
  LLSEND(:) = NOBSSEND(:,ITS) > 0
  LLSEND(MYPROC) = .FALSE.
  IENDS(:) = 0
  ITAGSIGN  = MTAGOBSEQ+2
ENDIF

ITAG  = MTAGOBSEQ

IBUFLENP = MAX(ISN,ION)+8
IF (LECMWF) IBUFLENP = IBUFLENP+4
IF (LDMVO5.OR..NOT.LOBSTL) IBUFLENP=IBUFLENP+8
IF (LCANARI.AND.LCASIG) IBUFLENP=IBUFLENP+2*NFLEVG+5
IF (LCANARI) IBUFLENP=IBUFLENP+4
IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) IBUFLENP=IBUFLENP+4
        
ISS = 1
DO JROC = 1,NPROC
  IF (JROC /= MYPROC) THEN
    ISTARTR(JROC) = ISS
    ISS = ISS+NOBSRECV(JROC,ITS)*IBUFLENP
  ENDIF
ENDDO
IENDR(:) = ISTARTR(:)

IF(LIMP_NOOLAP)THEN
  ISS = 1
  DO JROC = 1,NPROC
    IF(JROC /= MYPROC) THEN
      ISTARTS(JROC) = ISS
      ISS = ISS+NOBSSEND(JROC,ITS)*IBUFLENP
    ENDIF
  ENDDO
ENDIF

IBUFLENS = IBUFLENP*IOBSSEND
ALLOCATE(ZBUFS(IBUFLENS))
IBUFLENR = IBUFLENP*IOBSRECV
ALLOCATE(ZBUFR(IBUFLENR))
IMAXSLEN = NCOMBFLEN/MAX(NPROC-1,1)


IF(LIMP_NOOLAP)THEN

!*           PACK SEND BUFFER
!            ----------------

  CALL GSTATS(1070,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JROC,ISEND,IOFF,IOFFTS,JOBS,IOBS,ITYP,JLEV,IBP)
  DO JROC = 1,NPROC-1

    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSEND(ISEND,ITS) > 0) THEN
      IBP = ISTARTS(ISEND)-1

      IOFF = NSTASEND(ISEND,ITS)                   ! Offset within send ar.
      IOFFTS = NSTASEND(ISEND,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLU,LGSMU,LGOMU,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLV,LGSMV,LGOMV,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLT,LGSMT,LGOMT,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLQ,LGSMQ,LGOMQ,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLO3,LGSMO3,LGOMO3,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLCLW,LGSMCLW,LGOMCLW,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLCIW,LGSMCIW,LGOMCIW,IBP,ZBUFS)
      CALL MPOBSEQ_PCK2(KPROMB,IBUFLENS,ISEND,ITS,IOFF,IOFFTS,&
                       &PSLCC,LGSMCC,LGOMCC,IBP,ZBUFS)

      DO JOBS = 1,NOBSSEND(ISEND,ITS)
        IOBS = IOFFTS+JOBS
        ITYP = MOD(NTYPSEND(IOFF+JOBS),100)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          ZBUFS(IBP+1) = PSLU (IOBS,NFLEVG)
          ZBUFS(IBP+2) = PSLV (IOBS,NFLEVG)
          ZBUFS(IBP+3) = PSLSP(IOBS)
          ZBUFS(IBP+4) = PSLTS(IOBS)
          ZBUFS(IBP+5) = PSLWS(IOBS)
          ZBUFS(IBP+6) = PSLSN(IOBS)
          ZBUFS(IBP+7) = PSLZ0(IOBS)
          ZBUFS(IBP+8) = PSLWL(IOBS)
        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          ZBUFS(IBP+1) = PSLU (IOBS,NFLEVG)
          ZBUFS(IBP+2) = PSLV (IOBS,NFLEVG)
          ZBUFS(IBP+3) = PSLT (IOBS,NFLEVG)
          ZBUFS(IBP+4) = PSLQ (IOBS,NFLEVG)
          ZBUFS(IBP+5) = PSLSP(IOBS)
          ZBUFS(IBP+6) = PSLTS(IOBS)
          ZBUFS(IBP+7) = PSLZ0(IOBS)
        ELSE
          ZBUFS(IBP+1) = PSLSP(IOBS)
          ZBUFS(IBP+2) = PSLTS(IOBS)
          ZBUFS(IBP+3) = PSLWS(IOBS)
          ZBUFS(IBP+4) = PSLSN(IOBS)
          ZBUFS(IBP+5) = PSLZ0(IOBS)
          ZBUFS(IBP+6) = PSLWL(IOBS)
          ZBUFS(IBP+7) = PSLSST(IOBS)
        ENDIF
        IBP=IBP+8
        IF(LDMVO5.OR..NOT.LOBSTL) THEN
          ZBUFS(IBP+1) = PSLOROG(IOBS)
          ZBUFS(IBP+2) = PSLCORI(IOBS)
          ZBUFS(IBP+3) = PSLALBE(IOBS)
          ZBUFS(IBP+4) = PSLEMIS(IOBS)
          ZBUFS(IBP+5) = PSLLSMA(IOBS)
          IF (LECMWF) THEN
            ZBUFS(IBP+6) = PSLCI(IOBS)
            ZBUFS(IBP+7) = PSLCVH(IOBS)
            ZBUFS(IBP+8) = PSLCVL(IOBS)
            ZBUFS(IBP+9) = PSLTVH(IOBS)
            ZBUFS(IBP+10) = PSLTVL(IOBS)
            ZBUFS(IBP+11) = PSLDL (IOBS)
            ZBUFS(IBP+12) = PSLDM (IOBS)
            IBP = IBP+12
          ELSE
            ZBUFS(IBP+6) = PSLVEGE(IOBS)
            ZBUFS(IBP+7) = PSLDL  (IOBS)
            ZBUFS(IBP+8) = PSLDM  (IOBS)
            IBP = IBP+8
          ENDIF
        ENDIF
      ENDDO

!          Copy model error if asked in Canari
      DO JOBS = 1,NOBSSEND(ISEND,ITS)
        IOBS = IOFFTS+JOBS
        ITYP = MOD(NTYPSEND(IOFF+JOBS),100)
        IF (LCANARI.AND.LCASIG) THEN
!          Copy model error if asked in Canari
          DO JLEV = 1,NFLEVG
            ZBUFS(IBP+0*NFLEVG+JLEV) = PSLEZ(IOBS,JLEV)
            ZBUFS(IBP+1*NFLEVG+JLEV) = PSLEH(IOBS,JLEV)
          ENDDO
          IBP = IBP+2*NFLEVG
!          model errors for sst
          ZBUFS(IBP+1) =  PSLEST(IOBS)
          IBP=IBP+1
!          model errors for Snow, T2m, Hu2m, V10m
          ZBUFS(IBP+1) = PSLESN(IOBS)
          ZBUFS(IBP+2) = PSLET2(IOBS)             
          ZBUFS(IBP+3) = PSLEH2(IOBS)             
          ZBUFS(IBP+4) = PSLEV1(IOBS)             
          IBP=IBP+4
        ENDIF
        IF (LCANARI) THEN
!          Precipitations and surface climatology for Canari
          ZBUFS(IBP+1) = PSLPRWA(IOBS)
          ZBUFS(IBP+2) = PSLPRSN(IOBS)
          ZBUFS(IBP+3) = PSLXTS(IOBS)
          ZBUFS(IBP+4) = PSLXSN(IOBS)
          IBP = IBP+4
        ENDIF
        IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) THEN
          ZBUFS(IBP+1) = PSLARG(IOBS)
          ZBUFS(IBP+2) = PSLSAB(IOBS)
          ZBUFS(IBP+3) = PSLHV (IOBS)
          ZBUFS(IBP+4) = PSLZ0H(IOBS)
          IBP = IBP+4
        ENDIF
      ENDDO
      IF (IBP > IBUFLENS) THEN
        WRITE(NULERR,*) ' MPOBSEQ:',MYPROC,ISEND,IBP,IBUFLENS
        CALL ABOR1(' MPOBSEQ: SEND BUFFER TOO SMALL')
      ENDIF
    ENDIF
    IENDS(ISEND)=IBP
  ENDDO 
!$OMP END PARALLEL DO
  CALL GSTATS(1070,1)

!    -------------------------------------------------------------------
!*           SEND AND RECEIVE MESSAGES
!            -------------------------

  IF (.NOT.LSYNCSTATS) CALL GSTATS(709,0)
  CALL MPL_BARRIER(CDSTRING='MPOBSEQ:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(709,1)
  CALL GSTATS(513,0)
  DO JROC = 1,NPROC-1
    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSEND(ISEND,ITS) > 0) THEN
      CALL MPL_SEND(ZBUFS(ISTARTS(ISEND):IENDS(ISEND)),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
                  & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
                  & CDSTRING='MPOBSEQ:')
    ENDIF
  ENDDO

  DO JROC = 1,NPROC-1
    IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
    IF(NOBSRECV(IRECV,ITS) > 0) THEN
      ISTR=ISTARTR(IRECV)
      IEND=ISTARTR(IRECV)+NOBSRECV(IRECV,ITS)*IBUFLENP-1
      CALL MPL_RECV(ZBUFR(ISTR:IEND), KSOURCE=NPRCIDS(IRECV), &
                  & KMP_TYPE=JP_BLOCKING_STANDARD,KTAG=ITAG,&
                  & KOUNT=ILRECV(IRECV),CDSTRING='MPOBSEQ:')
    ENDIF
  ENDDO

  DO JROC = 1,NPROC-1
    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSEND(ISEND,ITS) > 0) THEN
      CALL MPL_WAIT(ZBUFS, KREQUEST=ISENDREQ(JROC), &
                  & CDSTRING='MPOBSEQ: WAIT FOR SEND' )
    ENDIF
  ENDDO 
  CALL GSTATS(513,1)

!    ------------------------------------------------------------------
!*             UNPACK RECEIVE BUFFER.
!              ---------------------

  CALL GSTATS(1071,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JROC,IRECV,IOFF,JOBS,IOBS,ITYP,INUM,INUMA,JLEV,IBP)
  DO JROC = 1,NPROC-1
    IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
    IF(NOBSRECV(IRECV,ITS) > 0) THEN
      IBP = ISTARTR(IRECV)-1
      IOFF = NSTARECV(IRECV,ITS)
      IF(LDMVO5) THEN
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMU5,GOMU5,LGSMU,LGOMU,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMV5,GOMV5,LGSMV,LGOMV,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMT5,GOMT5,LGSMT,LGOMT,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMQ5,GOMQ5,LGSMQ,LGOMQ,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMO35,GOMO35,LGSMO3,LGOMO3,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCLW5,GOMCLW5,LGSMCLW,LGOMCLW,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCIW5,GOMCIW5,LGSMCIW,LGOMCIW,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCC5,GOMCC5,LGSMCC,LGOMCC,IBP,ZBUFR)
      ELSE
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMU,GOMU,LGSMU,LGOMU,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMV,GOMV,LGSMV,LGOMV,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMT,GOMT,LGSMT,LGOMT,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMQ,GOMQ,LGSMQ,LGOMQ,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMO3,GOMO3,LGSMO3,LGOMO3,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCLW,GOMCLW,LGSMCLW,LGOMCLW,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCIW,GOMCIW,LGSMCIW,LGOMCIW,IBP,ZBUFR)
        CALL MPOBSEQ_UNPCK2(IBUFLENR,IRECV,ITS,IOFF,KOBTYP,KPROMBMP,KOBNUM,&
                           &GSMCC,GOMCC,LGSMCC,LGOMCC,IBP,ZBUFR)
      ENDIF

      DO JOBS = 1,NOBSRECV(IRECV,ITS)
        IOBS = NLOCRECV(IOFF+JOBS)
        ITYP = KOBTYP(IOBS)
        INUM = KOBNUM(IOBS)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          IF(LDMVO5) THEN
            IF(.NOT.LGSMU) GSSUL5(INUM) = ZBUFR(IBP+1)
            IF(.NOT.LGSMV) GSSVL5(INUM) = ZBUFR(IBP+2)
            GSSP5 (INUM) = ZBUFR(IBP+3)
            GSSTS5(INUM) = ZBUFR(IBP+4)
            GSSWS5(INUM) = ZBUFR(IBP+5)
            GSSSN5(INUM) = ZBUFR(IBP+6)
            GSSZ05(INUM) = ZBUFR(IBP+7)
            GSSWL5(INUM) = ZBUFR(IBP+8)
          ELSE
            IF(.NOT.LGSMU) GSSUL(INUM) = ZBUFR(IBP+1)
            IF(.NOT.LGSMV) GSSVL(INUM) = ZBUFR(IBP+2)
            GSSP (INUM) = ZBUFR(IBP+3)
            GSSTS(INUM) = ZBUFR(IBP+4)
            GSSWS(INUM) = ZBUFR(IBP+5)
            GSSSN(INUM) = ZBUFR(IBP+6)
            GSSZ0(INUM) = ZBUFR(IBP+7)
            GSSWL(INUM) = ZBUFR(IBP+8)
          ENDIF

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          IF(LDMVO5) THEN
            GSCU5 (INUM) = ZBUFR(IBP+1)
            GSCV5 (INUM) = ZBUFR(IBP+2)
            GSCT5 (INUM) = ZBUFR(IBP+3)
            GSCQ5 (INUM) = ZBUFR(IBP+4)
            GSCPS5(INUM) = ZBUFR(IBP+5)
            GSCTS5(INUM) = ZBUFR(IBP+6)
            GSCZ05(INUM) = ZBUFR(IBP+7)
          ELSE
            GSCU (INUM) = ZBUFR(IBP+1)
            GSCV (INUM) = ZBUFR(IBP+2)
            GSCT (INUM) = ZBUFR(IBP+3)
            GSCQ (INUM) = ZBUFR(IBP+4)
            GSCPS(INUM) = ZBUFR(IBP+5)
            GSCTS(INUM) = ZBUFR(IBP+6)
            GSCZ0(INUM) = ZBUFR(IBP+7)
          ENDIF

        ELSE
!            Copy model variables for conventional obs operators
          IF(LDMVO5) THEN
            GOSP5 (INUM) = ZBUFR(IBP+1)
            GOSTS5(INUM) = ZBUFR(IBP+2)
            GOSWS5(INUM) = ZBUFR(IBP+3)
            GOSSN5(INUM) = ZBUFR(IBP+4)
            GOSZ05(INUM) = ZBUFR(IBP+5)
            GOSWL5(INUM) = ZBUFR(IBP+6)
          ELSE
            GOSP (INUM) = ZBUFR(IBP+1)
            GOSTS(INUM) = ZBUFR(IBP+2)
            GOSWS(INUM) = ZBUFR(IBP+3)
            GOSSN(INUM) = ZBUFR(IBP+4)
            GOSZ0(INUM) = ZBUFR(IBP+5)
            GOSWL(INUM) = ZBUFR(IBP+6)
            GOSST(INUM) = ZBUFR(IBP+7)
          ENDIF
        ENDIF
        IBP=IBP+8
        INUMA = KOBNUMA(IOBS)
        IF(LDMVO5.OR..NOT.LOBSTL) THEN
          ECOROG(INUMA) = ZBUFR(IBP+1)
          ECCORI(INUMA) = ZBUFR(IBP+2)
          ECALBE(INUMA) = ZBUFR(IBP+3)
          ECEMIS(INUMA) = ZBUFR(IBP+4)
          ECLSMA(INUMA) = ZBUFR(IBP+5)
          IF (LECMWF) THEN
            ECCI  (INUMA) = ZBUFR(IBP+6)
            ECCVH (INUMA) = ZBUFR(IBP+7)
            ECCVL (INUMA) = ZBUFR(IBP+8)
            ECTVH (INUMA) = ZBUFR(IBP+9)
            ECTVL (INUMA) = ZBUFR(IBP+10)
            ECDL  (INUMA) = ZBUFR(IBP+11)
            ECDM  (INUMA) = ZBUFR(IBP+12)
            IBP = IBP+12
          ELSE
            ECVEGE(INUMA) = ZBUFR(IBP+6)
            ECDL  (INUMA) = ZBUFR(IBP+7)
            ECDM  (INUMA) = ZBUFR(IBP+8)
            IBP = IBP+8
          ENDIF
        ENDIF
      ENDDO

      DO JOBS = 1,NOBSRECV(IRECV,ITS)
        IOBS = NLOCRECV(IOFF+JOBS)
        ITYP = KOBTYP(IOBS)
        INUMA = KOBNUMA(IOBS)
        IF (LCANARI.AND.LCASIG) THEN
          DO JLEV = 1,NFLEVG
            EMMZ(JLEV,INUMA) = ZBUFR(IBP+JLEV)
            EMMH(JLEV,INUMA) = ZBUFR(IBP+NFLEVG+JLEV)
          ENDDO
          IBP = IBP+2*NFLEVG
          EMMST(INUMA) = ZBUFR(IBP+1)
          IBP=IBP+1
          EMMSN(INUMA) = ZBUFR(IBP+1)
          EMMT2(INUMA) = ZBUFR(IBP+2)
          EMMH2(INUMA) = ZBUFR(IBP+3)
          EMMV1(INUMA) = ZBUFR(IBP+4)
          IBP=IBP+4
        ENDIF
        IF (LCANARI) THEN
          ECPRWA(INUMA)  = ZBUFR(IBP+1)
          ECPRSN(INUMA)  = ZBUFR(IBP+2)
          ECCLITS(INUMA) = ZBUFR(IBP+3)
          ECCLISN(INUMA) = ZBUFR(IBP+4)
          IBP = IBP+4
        ENDIF
        IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) THEN
          ECARG (INUMA) = ZBUFR(IBP+1)
          ECSAB (INUMA) = ZBUFR(IBP+2)
          ECHV  (INUMA) = ZBUFR(IBP+3)
          ECZ0H (INUMA) = ZBUFR(IBP+4)
          IBP = IBP+4
        ENDIF

      ENDDO

      IF(IBP-ISTARTR(IRECV)+1 /= ILRECV(IRECV)) THEN
        WRITE(NULERR,*)'MYPROC,IRECV,IBP,ILRECV(JROC),ISTARTR(JROC) ',&
                       &MYPROC,IRECV,IBP,ILRECV(IRECV),ISTARTR(IRECV)
!      CALL ABOR1(' MPOBSEQ: IBP /= ILRECV(IRECV) ')
      ENDIF

    ENDIF

  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1071,1)

ELSE ! LIMP_NOOLAP=.FALSE. (for VPP5000)

  IBP = 0
  DO JROC = 1,NPROC-1

!*             SEND

    ISEND = MOD(MYPROC+JROC-1,NPROC)+1
    IF(NOBSSEND(ISEND,ITS) > 0) THEN
      ISTARTS(ISEND) = IBP+1

!*              PACK SEND BUFFER

      IOFF = NSTASEND(ISEND,ITS)                   ! Offset within send ar.
      IOFFTS = NSTASEND(ISEND,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
      DO JOBS = 1,NOBSSEND(ISEND,ITS)
        IOBS = IOFFTS+JOBS
        ITYP = MOD(NTYPSEND(IOFF+JOBS),100)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
!OCL NOVREC
          DO J = 1,NFLEVG
            IF(LGSMU)   ZBUFS(IBP+ISU+J)   = PSLU  (IOBS,J)
            IF(LGSMV)   ZBUFS(IBP+ISV+J)   = PSLV  (IOBS,J)
            IF(LGSMT)   ZBUFS(IBP+IST+J)   = PSLT  (IOBS,J)
            IF(LGSMQ)   ZBUFS(IBP+ISQ+J)   = PSLQ  (IOBS,J)
            IF(LGSMO3)  ZBUFS(IBP+ISO3+J)  = PSLO3 (IOBS,J)
            IF(LGSMCLW) ZBUFS(IBP+ISCLW+J) = PSLCLW(IOBS,J)
            IF(LGSMCIW) ZBUFS(IBP+ISCIW+J) = PSLCIW(IOBS,J)
            IF(LGSMCC)  ZBUFS(IBP+ISCC+J)  = PSLCC (IOBS,J)
          ENDDO
          IBP = IBP+ISN

        ELSEIF (ITYP /= NSCATT) THEN
!            Copy model variables for conventional obs operators
!OCL NOVREC
          DO J = 1,NFLEVG
            IF(LGOMU)   ZBUFS(IBP+IOU+J)   = PSLU  (IOBS,J)
            IF(LGOMV)   ZBUFS(IBP+IOV+J)   = PSLV  (IOBS,J)
            IF(LGOMT)   ZBUFS(IBP+IOT+J)   = PSLT  (IOBS,J)
            IF(LGOMQ)   ZBUFS(IBP+IOQ+J)   = PSLQ  (IOBS,J)
            IF(LGOMO3)  ZBUFS(IBP+IOO3+J)  = PSLO3 (IOBS,J)
            IF(LGOMCLW) ZBUFS(IBP+IOCLW+J) = PSLCLW(IOBS,J)
            IF(LGOMCIW) ZBUFS(IBP+IOCIW+J) = PSLCIW(IOBS,J)
            IF(LGOMCC)  ZBUFS(IBP+IOCC+J)  = PSLCC (IOBS,J)
          ENDDO
          IBP = IBP+ION
        ENDIF
      ENDDO
!OCL NOVREC
      DO JOBS = 1,NOBSSEND(ISEND,ITS)
        IOBS = IOFFTS+JOBS
        ITYP = MOD(NTYPSEND(IOFF+JOBS),100)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          ZBUFS(IBP+1) = PSLU (IOBS,NFLEVG)
          ZBUFS(IBP+2) = PSLV (IOBS,NFLEVG)
          ZBUFS(IBP+3) = PSLSP(IOBS)
          ZBUFS(IBP+4) = PSLTS(IOBS)
          ZBUFS(IBP+5) = PSLWS(IOBS)
          ZBUFS(IBP+6) = PSLSN(IOBS)
          ZBUFS(IBP+7) = PSLZ0(IOBS)
          ZBUFS(IBP+8) = PSLWL(IOBS)
        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          ZBUFS(IBP+1) = PSLU (IOBS,NFLEVG)
          ZBUFS(IBP+2) = PSLV (IOBS,NFLEVG)
          ZBUFS(IBP+3) = PSLT (IOBS,NFLEVG)
          ZBUFS(IBP+4) = PSLQ (IOBS,NFLEVG)
          ZBUFS(IBP+5) = PSLSP(IOBS)
          ZBUFS(IBP+6) = PSLTS(IOBS)
          ZBUFS(IBP+7) = PSLZ0(IOBS)
        ELSE
          ZBUFS(IBP+1) = PSLSP(IOBS)
          ZBUFS(IBP+2) = PSLTS(IOBS)
          ZBUFS(IBP+3) = PSLWS(IOBS)
          ZBUFS(IBP+4) = PSLSN(IOBS)
          ZBUFS(IBP+5) = PSLZ0(IOBS)
          ZBUFS(IBP+6) = PSLWL(IOBS)
          ZBUFS(IBP+7) = PSLSST(IOBS)
        ENDIF
        IBP=IBP+8
        IF(LDMVO5.OR..NOT.LOBSTL) THEN
          ZBUFS(IBP+1) = PSLOROG(IOBS)
          ZBUFS(IBP+2) = PSLCORI(IOBS)
          ZBUFS(IBP+3) = PSLALBE(IOBS)
          ZBUFS(IBP+4) = PSLEMIS(IOBS)
          ZBUFS(IBP+5) = PSLLSMA(IOBS)
          IF (LECMWF) THEN
            ZBUFS(IBP+6) = PSLCI (IOBS)
            ZBUFS(IBP+7) = PSLCVH(IOBS)
            ZBUFS(IBP+8) = PSLCVL(IOBS)
            ZBUFS(IBP+9) = PSLTVH(IOBS)
            ZBUFS(IBP+10)= PSLTVL(IOBS)
            ZBUFS(IBP+11)= PSLDL (IOBS)
            ZBUFS(IBP+12)= PSLDM (IOBS)
            IBP = IBP+12
          ELSE
            ZBUFS(IBP+6) = PSLVEGE(IOBS)
            ZBUFS(IBP+7) = PSLDL  (IOBS)
            ZBUFS(IBP+8) = PSLDM  (IOBS)
            IBP = IBP+8
          ENDIF
        ENDIF
      ENDDO

!          Copy model error if asked in Canari
      DO JOBS = 1,NOBSSEND(ISEND,ITS)
        IOBS = IOFFTS+JOBS
        ITYP = MOD(NTYPSEND(IOFF+JOBS),100)
        IF (LCANARI.AND.LCASIG) THEN
!          Copy model error if asked in Canari
          DO JLEV = 1,NFLEVG
            ZBUFS(IBP+0*NFLEVG+JLEV) = PSLEZ(IOBS,JLEV)
            ZBUFS(IBP+1*NFLEVG+JLEV) = PSLEH(IOBS,JLEV)
          ENDDO
          IBP = IBP+2*NFLEVG
!          model errors for sst
          ZBUFS(IBP+1) =  PSLEST(IOBS)
          IBP=IBP+1
!          model errors for Snow, T2m, Hu2m, V10m
          ZBUFS(IBP+1) = PSLESN(IOBS)
          ZBUFS(IBP+2) = PSLET2(IOBS)             
          ZBUFS(IBP+3) = PSLEH2(IOBS)             
          ZBUFS(IBP+4) = PSLEV1(IOBS)             
          IBP=IBP+4
        ENDIF
        IF (LCANARI) THEN
!          Precipitations and surface climatology for Canari
          ZBUFS(IBP+1) = PSLPRWA(IOBS)
          ZBUFS(IBP+2) = PSLPRSN(IOBS)
          ZBUFS(IBP+3) = PSLXTS(IOBS)
          ZBUFS(IBP+4) = PSLXSN(IOBS)
          IBP = IBP+4
        ENDIF
        IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) THEN
          ZBUFS(IBP+1) = PSLARG(IOBS)
          ZBUFS(IBP+2) = PSLSAB(IOBS)
          ZBUFS(IBP+3) = PSLHV (IOBS)
          ZBUFS(IBP+4) = PSLZ0H(IOBS)
          IBP = IBP+4
        ENDIF
      ENDDO

!*              SEND MESSAGE

      IF (IBP > IBUFLENS) THEN
        WRITE(NULERR,*) ' MPOBSEQ:',MYPROC,ISEND,IBP,IBUFLENS
        CALL ABOR1(' MPOBSEQ: SEND BUFFER TOO SMALL')
      ENDIF

      ISTS = ISTARTS(ISEND)
      IF( IBP-ISTS+1 < IMAXSLEN ) THEN
        IEND = IBP
        LLSEND(ISEND) = .FALSE.
      ELSE
        ISTARTS(ISEND) = ISTARTS(ISEND)+IMAXSLEN
        IENDS(ISEND) = IBP
        IEND = ISTS+IMAXSLEN-1
      ENDIF
      CALL MPL_SEND(ZBUFS(ISTS:IEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
                  & CDSTRING='MPOBSEQ:')

    ENDIF
  ENDDO 

!*             RECEIVE MESSAGES AND SEND REMAINDERS
!              ------------------------------------

  DO 

    IF (.NOT.(ANY(LLSEND(:)).OR.ANY(LLRECV(:)))) EXIT

!              SEND POSSIBLE REMAINDERS

    DO JROC = 1,NPROC-1
      ISEND = MOD(MYPROC+JROC-1,NPROC)+1
      IF (LLSEND(ISEND)) THEN
        LLWAIT = .FALSE.
        CALL MPL_PROBE(KSOURCE=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
                     & LDWAIT=LLWAIT,LDFLAG=LLEXIST,CDSTRING='MPOBSEQ:')
        IF (LLEXIST) THEN
          CALL MPL_RECV(ZSIGN(1:1),KSOURCE=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
                      & CDSTRING='MPOBSEQ:')
          IBP = IENDS(ISEND)
          ISTS = ISTARTS(ISEND)
          IF( IBP-ISTS+1 < IMAXSLEN ) THEN
            LLSEND(ISEND) = .FALSE.
            IEND=IBP
          ELSE
            ISTARTS(ISEND) = ISTARTS(ISEND)+IMAXSLEN
            IEND=ISTS+IMAXSLEN-1
          ENDIF
          CALL MPL_SEND(ZBUFS(ISTS:IEND),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
                      & CDSTRING='MPOBSEQ:')
        ENDIF
      ENDIF
    ENDDO

!*              RECEIVE MESSAGE

    LLEXIST = .FALSE.
    LLALLRECV = .FALSE.
    DO JROC = 1,NPROC-1
      IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
      IF(LLRECV(IRECV)) THEN
        LLWAIT = .FALSE.
        CALL MPL_PROBE(KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
                     & LDWAIT=LLWAIT,LDFLAG=LLEXIST,CDSTRING='MPOBSEQ:')
        IF (LLEXIST) EXIT
      ENDIF
    ENDDO
    IF(LLEXIST) THEN
      CALL MPL_RECV(ZBUFR(IENDR(IRECV):IENDR(IRECV)+IBUFLENR-1), &
                  & KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,KOUNT=ILRECV(1), &
                  & CDSTRING='MPOBSEQ:')

      IENDR(IRECV) = IENDR(IRECV)+ILRECV(1)
      IF (ILRECV(1) == IMAXSLEN) THEN
        ISEND = IRECV
        CALL MPL_SEND(ZSIGN(1:1),KDEST=NPRCIDS(ISEND),KTAG=ITAGSIGN, &
                    & CDSTRING='MPOBSEQ:')
      ELSE
        LLRECV(IRECV) = .FALSE.
        LLALLRECV = .TRUE.
      ENDIF
    ENDIF

!*             UNPACK RECEIVE BUFFER

    IF (LLALLRECV) THEN
      IBP = ISTARTR(IRECV)-1
      IOFF = NSTARECV(IRECV,ITS)
      CALL GSTATS(1072,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBS,ITYP,INUM,J)
      DO JOBS = 1,NOBSRECV(IRECV,ITS)
        IOBS = NLOCRECV(IOFF+JOBS)
        ITYP = KOBTYP(IOBS)
        INUM = KOBNUM(IOBS)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          DO J = 1,NFLEVG
            IF(LDMVO5) THEN
              IF(LGSMU)  GSMU5  (J,INUM) = ZBUFR(IBP+ISU+J)
              IF(LGSMV)  GSMV5  (J,INUM) = ZBUFR(IBP+ISV+J)
              IF(LGSMT)  GSMT5  (J,INUM) = ZBUFR(IBP+IST+J)
              IF(LGSMQ)  GSMQ5  (J,INUM) = ZBUFR(IBP+ISQ+J)
              IF(LGSMO3) GSMO35 (J,INUM) = ZBUFR(IBP+ISO3+J)
              IF(LGSMCLW)GSMCLW5(J,INUM) = ZBUFR(IBP+ISCLW+J)
              IF(LGSMCIW)GSMCIW5(J,INUM) = ZBUFR(IBP+ISCIW+J)
              IF(LGSMCC) GSMCC5 (J,INUM) = ZBUFR(IBP+ISCC+J)
            ELSE
              IF(LGSMU)  GSMU  (J,INUM) = ZBUFR(IBP+ISU+J)
              IF(LGSMV)  GSMV  (J,INUM) = ZBUFR(IBP+ISV+J)
              IF(LGSMT)  GSMT  (J,INUM) = ZBUFR(IBP+IST+J)
              IF(LGSMQ)  GSMQ  (J,INUM) = ZBUFR(IBP+ISQ+J)
              IF(LGSMO3) GSMO3 (J,INUM) = ZBUFR(IBP+ISO3+J)
              IF(LGSMCLW)GSMCLW(J,INUM) = ZBUFR(IBP+ISCLW+J)
              IF(LGSMCIW)GSMCIW(J,INUM) = ZBUFR(IBP+ISCIW+J)
              IF(LGSMCC) GSMCC (J,INUM) = ZBUFR(IBP+ISCC+J)
            ENDIF
          ENDDO
          IBP = IBP+ISN

        ELSEIF (ITYP /= NSCATT) THEN
!            Copy model variables for conventional obs operators
          DO J = 1,NFLEVG
            IF(LDMVO5) THEN
              IF(LGOMU)  GOMU5  (J,INUM) = ZBUFR(IBP+IOU+J)
              IF(LGOMV)  GOMV5  (J,INUM) = ZBUFR(IBP+IOV+J)
              IF(LGOMT)  GOMT5  (J,INUM) = ZBUFR(IBP+IOT+J)
              IF(LGOMQ)  GOMQ5  (J,INUM) = ZBUFR(IBP+IOQ+J)
              IF(LGOMO3) GOMO35 (J,INUM) = ZBUFR(IBP+IOO3+J)
              IF(LGOMCLW)GOMCLW5(J,INUM) = ZBUFR(IBP+IOCLW+J)
              IF(LGOMCIW)GOMCIW5(J,INUM) = ZBUFR(IBP+IOCIW+J)
              IF(LGOMCC) GOMCC5 (J,INUM) = ZBUFR(IBP+IOCC+J)
            ELSE
              IF(LGOMU)  GOMU  (J,INUM) = ZBUFR(IBP+IOU+J)
              IF(LGOMV)  GOMV  (J,INUM) = ZBUFR(IBP+IOV+J)
              IF(LGOMT)  GOMT  (J,INUM) = ZBUFR(IBP+IOT+J)
              IF(LGOMQ)  GOMQ  (J,INUM) = ZBUFR(IBP+IOQ+J)
              IF(LGOMO3) GOMO3 (J,INUM) = ZBUFR(IBP+IOO3+J)
              IF(LGOMCLW)GOMCLW(J,INUM) = ZBUFR(IBP+IOCLW+J)
              IF(LGOMCIW)GOMCIW(J,INUM) = ZBUFR(IBP+IOCIW+J)
              IF(LGOMCC) GOMCC (J,INUM) = ZBUFR(IBP+IOCC+J)
            ENDIF
          ENDDO
          IBP = IBP+ION
        ENDIF
      ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBS,ITYP,INUM,INUMA)
      DO JOBS = 1,NOBSRECV(IRECV,ITS)
        IOBS = NLOCRECV(IOFF+JOBS)
        ITYP = KOBTYP(IOBS)
        INUM = KOBNUM(IOBS)

        IF (ITYP == NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
          IF(LDMVO5) THEN
            IF(.NOT.LGSMU) GSSUL5(INUM) = ZBUFR(IBP+1)
            IF(.NOT.LGSMV) GSSVL5(INUM) = ZBUFR(IBP+2)
            GSSP5 (INUM) = ZBUFR(IBP+3)
            GSSTS5(INUM) = ZBUFR(IBP+4)
            GSSWS5(INUM) = ZBUFR(IBP+5)
            GSSSN5(INUM) = ZBUFR(IBP+6)
            GSSZ05(INUM) = ZBUFR(IBP+7)
            GSSWL5(INUM) = ZBUFR(IBP+8)
          ELSE
            IF(.NOT.LGSMU) GSSUL(INUM) = ZBUFR(IBP+1)
            IF(.NOT.LGSMV) GSSVL(INUM) = ZBUFR(IBP+2)
            GSSP (INUM) = ZBUFR(IBP+3)
            GSSTS(INUM) = ZBUFR(IBP+4)
            GSSWS(INUM) = ZBUFR(IBP+5)
            GSSSN(INUM) = ZBUFR(IBP+6)
            GSSZ0(INUM) = ZBUFR(IBP+7)
            GSSWL(INUM) = ZBUFR(IBP+8)
          ENDIF

        ELSEIF (ITYP == NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
          IF(LDMVO5) THEN
            GSCU5 (INUM) = ZBUFR(IBP+1)
            GSCV5 (INUM) = ZBUFR(IBP+2)
            GSCT5 (INUM) = ZBUFR(IBP+3)
            GSCQ5 (INUM) = ZBUFR(IBP+4)
            GSCPS5(INUM) = ZBUFR(IBP+5)
            GSCTS5(INUM) = ZBUFR(IBP+6)
            GSCZ05(INUM) = ZBUFR(IBP+7)
          ELSE
            GSCU (INUM) = ZBUFR(IBP+1)
            GSCV (INUM) = ZBUFR(IBP+2)
            GSCT (INUM) = ZBUFR(IBP+3)
            GSCQ (INUM) = ZBUFR(IBP+4)
            GSCPS(INUM) = ZBUFR(IBP+5)
            GSCTS(INUM) = ZBUFR(IBP+6)
            GSCZ0(INUM) = ZBUFR(IBP+7)
          ENDIF

        ELSE
!            Copy model variables for conventional obs operators
          IF(LDMVO5) THEN
            GOSP5 (INUM) = ZBUFR(IBP+1)
            GOSTS5(INUM) = ZBUFR(IBP+2)
            GOSWS5(INUM) = ZBUFR(IBP+3)
            GOSSN5(INUM) = ZBUFR(IBP+4)
            GOSZ05(INUM) = ZBUFR(IBP+5)
            GOSWL5(INUM) = ZBUFR(IBP+6)
          ELSE
            GOSP (INUM) = ZBUFR(IBP+1)
            GOSTS(INUM) = ZBUFR(IBP+2)
            GOSWS(INUM) = ZBUFR(IBP+3)
            GOSSN(INUM) = ZBUFR(IBP+4)
            GOSZ0(INUM) = ZBUFR(IBP+5)
            GOSWL(INUM) = ZBUFR(IBP+6)
            GOSST(INUM) = ZBUFR(IBP+7)
          ENDIF
        ENDIF
        IBP=IBP+8
        INUMA = KOBNUMA(IOBS)
        IF(LDMVO5.OR..NOT.LOBSTL) THEN
          ECOROG(INUMA) = ZBUFR(IBP+1)
          ECCORI(INUMA) = ZBUFR(IBP+2)
          ECALBE(INUMA) = ZBUFR(IBP+3)
          ECEMIS(INUMA) = ZBUFR(IBP+4)
          ECLSMA(INUMA) = ZBUFR(IBP+5)
          IF (LECMWF) THEN
            ECCI  (INUMA) = ZBUFR(IBP+6)
            ECCVH (INUMA) = ZBUFR(IBP+7)
            ECCVL (INUMA) = ZBUFR(IBP+8)
            ECTVH (INUMA) = ZBUFR(IBP+9)
            ECTVL (INUMA) = ZBUFR(IBP+10)
            ECDL  (INUMA) = ZBUFR(IBP+11)
            ECDM  (INUMA) = ZBUFR(IBP+12)
            IBP = IBP+12
          ELSE
            ECVEGE(INUMA) = ZBUFR(IBP+6)
            ECDL  (INUMA) = ZBUFR(IBP+7)
            ECDM  (INUMA) = ZBUFR(IBP+8)
            IBP = IBP+8
          ENDIF
        ENDIF
      ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBS,ITYP,INUMA,JLEV)
      DO JOBS = 1,NOBSRECV(IRECV,ITS)
        IOBS = NLOCRECV(IOFF+JOBS)
        ITYP = KOBTYP(IOBS)
        INUMA = KOBNUMA(IOBS)
        IF (LCANARI.AND.LCASIG) THEN
          DO JLEV = 1,NFLEVG
            EMMZ(JLEV,INUMA) = ZBUFR(IBP+JLEV)
            EMMH(JLEV,INUMA) = ZBUFR(IBP+NFLEVG+JLEV)
          ENDDO
          IBP = IBP+2*NFLEVG
          EMMST(INUMA) = ZBUFR(IBP+1)
          IBP=IBP+1
          EMMSN(INUMA) = ZBUFR(IBP+1)
          EMMT2(INUMA) = ZBUFR(IBP+2)
          EMMH2(INUMA) = ZBUFR(IBP+3)
          EMMV1(INUMA) = ZBUFR(IBP+4)
          IBP=IBP+4
        ENDIF
        IF (LCANARI) THEN
          ECPRWA(INUMA)  = ZBUFR(IBP+1)
          ECPRSN(INUMA)  = ZBUFR(IBP+2)
          ECCLITS(INUMA) = ZBUFR(IBP+3)
          ECCLISN(INUMA) = ZBUFR(IBP+4)
          IBP = IBP+4
        ENDIF
        IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) THEN
          ECARG (INUMA) = ZBUFR(IBP+1)
          ECSAB (INUMA) = ZBUFR(IBP+2)
          ECHV  (INUMA) = ZBUFR(IBP+3)
          ECZ0H (INUMA) = ZBUFR(IBP+4)
          IBP = IBP+4
        ENDIF

      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1072,1)

      IF(IBP /= IENDR(IRECV)-1) THEN
        WRITE(NULERR,*)'MYPROC,IRECV,IBP,IENDR(IRECV) ',&
                       &MYPROC,IRECV,IBP,IENDR(IRECV) 
!      CALL ABOR1(' MPOBSEQ: IBP /= IENDR(IRECV)-1 ')
      ENDIF

    ENDIF

  ENDDO

  IF (.NOT.LSYNCSTATS) CALL GSTATS(709,0)
  CALL MPL_BARRIER(CDSTRING='MPOBSEQ:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(709,1)

ENDIF ! LIMP_NOOLAP

!    ------------------------------------------------------------------
!*       3.  COPY YOUR OWN OBS.EQ. TO RECEIVE ARRAYS
!            ---------------------------------------

IOFFS = NSTASEND(MYPROC,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
IOFFR = NSTARECV(MYPROC,ITS)                 ! Global offset
CALL GSTATS(1073,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUM,J)
DO JOBS = 1,NOBSSEND(MYPROC,ITS)
  IOBSL = IOFFS+JOBS
  IOBS = NLOCRECV(IOFFR+JOBS)
  ITYP = KOBTYP(IOBS)
  INUM = KOBNUM(IOBS)
  IF (ITYP == NSATEM) THEN
    DO J = 1,NFLEVG
      IF (LDMVO5) THEN
        IF(LGSMU  ) GSMU5  (J,INUM) = PSLU  (IOBSL,J)
        IF(LGSMV  ) GSMV5  (J,INUM) = PSLV  (IOBSL,J)
        IF(LGSMT  ) GSMT5  (J,INUM) = PSLT  (IOBSL,J)
        IF(LGSMQ  ) GSMQ5  (J,INUM) = PSLQ  (IOBSL,J)
        IF(LGSMO3 ) GSMO35 (J,INUM) = PSLO3 (IOBSL,J)
        IF(LGSMCLW) GSMCLW5(J,INUM) = PSLCLW(IOBSL,J)
        IF(LGSMCIW) GSMCIW5(J,INUM) = PSLCIW(IOBSL,J)
        IF(LGSMCC ) GSMCC5 (J,INUM) = PSLCC (IOBSL,J)
      ELSE
        IF(LGSMU  ) GSMU  (J,INUM) = PSLU  (IOBSL,J)
        IF(LGSMV  ) GSMV  (J,INUM) = PSLV  (IOBSL,J)
        IF(LGSMT  ) GSMT  (J,INUM) = PSLT  (IOBSL,J)
        IF(LGSMQ  ) GSMQ  (J,INUM) = PSLQ  (IOBSL,J)
        IF(LGSMO3 ) GSMO3 (J,INUM) = PSLO3 (IOBSL,J)
        IF(LGSMCLW) GSMCLW(J,INUM) = PSLCLW(IOBSL,J)
        IF(LGSMCIW) GSMCIW(J,INUM) = PSLCIW(IOBSL,J)
        IF(LGSMCC ) GSMCC (J,INUM) = PSLCC (IOBSL,J)
      ENDIF
    ENDDO
  ELSEIF (ITYP /= NSCATT) THEN
    DO J = 1,NFLEVG
      IF (LDMVO5) THEN
        IF(LGOMU  ) GOMU5  (J,INUM) = PSLU  (IOBSL,J)
        IF(LGOMV  ) GOMV5  (J,INUM) = PSLV  (IOBSL,J)
        IF(LGOMT  ) GOMT5  (J,INUM) = PSLT  (IOBSL,J)
        IF(LGOMQ  ) GOMQ5  (J,INUM) = PSLQ  (IOBSL,J)
        IF(LGOMO3 ) GOMO35 (J,INUM) = PSLO3 (IOBSL,J)
        IF(LGOMCLW) GOMCLW5(J,INUM) = PSLCLW(IOBSL,J)
        IF(LGOMCIW) GOMCIW5(J,INUM) = PSLCIW(IOBSL,J)
        IF(LGOMCC ) GOMCC5 (J,INUM) = PSLCC (IOBSL,J)
      ELSE
        IF(LGOMU  ) GOMU  (J,INUM) = PSLU  (IOBSL,J)
        IF(LGOMV  ) GOMV  (J,INUM) = PSLV  (IOBSL,J)
        IF(LGOMT  ) GOMT  (J,INUM) = PSLT  (IOBSL,J)
        IF(LGOMQ  ) GOMQ  (J,INUM) = PSLQ  (IOBSL,J)
        IF(LGOMO3 ) GOMO3 (J,INUM) = PSLO3 (IOBSL,J)
        IF(LGOMCLW) GOMCLW(J,INUM) = PSLCLW(IOBSL,J)
        IF(LGOMCIW) GOMCIW(J,INUM) = PSLCIW(IOBSL,J)
        IF(LGOMCC ) GOMCC (J,INUM) = PSLCC (IOBSL,J)
      ENDIF
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO


!OCL NOVREC
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUM)
DO JOBS = 1,NOBSSEND(MYPROC,ITS)
  IOBSL = IOFFS+JOBS
  IOBS = NLOCRECV(IOFFR+JOBS)
  ITYP = KOBTYP(IOBS)
  INUM = KOBNUM(IOBS)

!*             Copy model surface variables

  IF (ITYP == NSATEM) THEN
    IF (LDMVO5) THEN
      IF(.NOT.LGSMU) GSSUL5(INUM) = PSLU (IOBSL,NFLEVG)
      IF(.NOT.LGSMV) GSSVL5(INUM) = PSLV (IOBSL,NFLEVG)
      GSSP5 (INUM) = PSLSP(IOBSL)
      GSSTS5(INUM) = PSLTS(IOBSL)
      GSSWS5(INUM) = PSLWS(IOBSL)
      GSSSN5(INUM) = PSLSN(IOBSL)
      GSSZ05(INUM) = PSLZ0(IOBSL)
      GSSWL5(INUM) = PSLWL(IOBSL)
    ELSE  
      IF(.NOT.LGSMU) GSSUL(INUM) = PSLU (IOBSL,NFLEVG)
      IF(.NOT.LGSMV) GSSVL(INUM) = PSLV (IOBSL,NFLEVG)
      GSSP (INUM) = PSLSP(IOBSL)
      GSSTS(INUM) = PSLTS(IOBSL)
      GSSWS(INUM) = PSLWS(IOBSL)
      GSSSN(INUM) = PSLSN(IOBSL)
      GSSZ0(INUM) = PSLZ0(IOBSL)
      GSSWL(INUM) = PSLWL(IOBSL)
    ENDIF  
  ELSEIF (ITYP == NSCATT) THEN
    IF (LDMVO5) THEN
      GSCU5 (INUM) = PSLU (IOBSL,NFLEVG)
      GSCV5 (INUM) = PSLV (IOBSL,NFLEVG)
      GSCT5 (INUM) = PSLT (IOBSL,NFLEVG)
      GSCQ5 (INUM) = PSLQ (IOBSL,NFLEVG)
      GSCPS5(INUM) = PSLSP(IOBSL)
      GSCTS5(INUM) = PSLTS(IOBSL)
      GSCZ05(INUM) = PSLZ0(IOBSL)
    ELSE  
      GSCU (INUM) = PSLU (IOBSL,NFLEVG)
      GSCV (INUM) = PSLV (IOBSL,NFLEVG)
      GSCT (INUM) = PSLT (IOBSL,NFLEVG)
      GSCQ (INUM) = PSLQ (IOBSL,NFLEVG)
      GSCPS(INUM) = PSLSP(IOBSL)
      GSCTS(INUM) = PSLTS(IOBSL)
      GSCZ0(INUM) = PSLZ0(IOBSL)
    ENDIF  
  ELSE
    IF (LDMVO5) THEN
      GOSP5 (INUM) = PSLSP(IOBSL)
      GOSTS5(INUM) = PSLTS(IOBSL)
      GOSWS5(INUM) = PSLWS(IOBSL)
      GOSSN5(INUM) = PSLSN(IOBSL)
      GOSZ05(INUM) = PSLZ0(IOBSL)
      GOSWL5(INUM) = PSLWL(IOBSL)
    ELSE  
      GOSP (INUM) = PSLSP(IOBSL)
      GOSTS(INUM) = PSLTS(IOBSL)
      GOSWS(INUM) = PSLWS(IOBSL)
      GOSSN(INUM) = PSLSN(IOBSL)
      GOSZ0(INUM) = PSLZ0(IOBSL)
      GOSWL(INUM) = PSLWL(IOBSL)
      GOSST(INUM) = PSLSST(IOBSL)
    ENDIF  
  ENDIF

ENDDO
!$OMP END PARALLEL DO

IF (LDMVO5.OR..NOT.LOBSTL) THEN
!OCL NOVREC
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUMA)
  DO JOBS = 1,NOBSSEND(MYPROC,ITS)
    IOBSL = IOFFS+JOBS
    IOBS = NLOCRECV(IOFFR+JOBS)
    ITYP = KOBTYP(IOBS)
    INUMA = KOBNUMA(IOBS)

    ECOROG(INUMA) = PSLOROG(IOBSL)
    ECCORI(INUMA) = PSLCORI(IOBSL)
    ECALBE(INUMA) = PSLALBE(IOBSL)
    ECEMIS(INUMA) = PSLEMIS(IOBSL)
    ECLSMA(INUMA) = PSLLSMA(IOBSL)
    IF (LECMWF) THEN
      ECCI(INUMA)   = PSLCI  (IOBSL)
      ECCVH(INUMA)  = PSLCVH (IOBSL)
      ECCVL(INUMA)  = PSLCVL (IOBSL)
      ECTVH(INUMA)  = PSLTVH (IOBSL)
      ECTVL(INUMA)  = PSLTVL (IOBSL)
    ELSE
      ECVEGE(INUMA) = PSLVEGE(IOBSL)
    ENDIF
    ECDL(INUMA) = PSLDL(IOBSL)
    ECDM(INUMA) = PSLDM(IOBSL)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JOBS,IOBSL,IOBS,ITYP,INUMA,JLEV)
DO JOBS = 1,NOBSSEND(MYPROC,ITS)
  IOBSL = IOFFS+JOBS
  IOBS = NLOCRECV(IOFFR+JOBS)
  ITYP = KOBTYP(IOBS)
  INUMA = KOBNUMA(IOBS)
  IF (LCANARI.AND.LCASIG) THEN
!      Model errors for Canari
    DO JLEV = 1,NFLEVG
      EMMZ(JLEV,INUMA) = PSLEZ(IOBSL,JLEV)
      EMMH(JLEV,INUMA) = PSLEH(IOBSL,JLEV)
    ENDDO
!      Model errors for SST, snow, T2m, Hu2m and V10m
    EMMST(INUMA) = PSLEST(IOBSL)
    EMMSN(INUMA) = PSLESN(IOBSL)
    EMMT2(INUMA) = PSLET2(IOBSL)
    EMMH2(INUMA) = PSLEH2(IOBSL)
    EMMV1(INUMA) = PSLEV1(IOBSL)
  ENDIF
  IF (LCANARI) THEN
!      Precipitations and surface climatology for Canari
    ECPRWA(INUMA)  = PSLPRWA(IOBSL)
    ECPRSN(INUMA)  = PSLPRSN(IOBSL)
    ECCLITS(INUMA) = PSLXTS(IOBSL)
    ECCLISN(INUMA) = PSLXSN(IOBSL)
  ENDIF
  IF (LSOLV.AND.(LDMVO5.OR..NOT.LOBSTL)) THEN
    ECARG(INUMA) = PSLARG (IOBSL)
    ECSAB(INUMA) = PSLSAB (IOBSL)
    ECHV (INUMA) = PSLHV  (IOBSL)
    ECZ0H(INUMA) = PSLZ0H (IOBSL)
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1073,1)
!    ------------------------------------------------------------------

DEALLOCATE(ZBUFS)
DEALLOCATE(ZBUFR)

!    -------------------------------------------------------------------
END SUBROUTINE MPOBSEQ
