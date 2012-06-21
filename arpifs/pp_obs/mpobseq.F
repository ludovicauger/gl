      SUBROUTINE MPOBSEQ(
     &  KPROMB,KPROMBMP,KOBTYP,KOBNUM,KOBNUMA,LDMVO5,
     &  PSLU     ,PSLV     ,PSLT     ,PSLQ     ,PSLO3 ,
     &  PSLCLW   ,PSLCIW   ,PSLCC    ,PSLEZ    ,PSLEH ,
     &  PSLSP    ,PSLEST   ,
     &  PSLTS    ,PSLWS    ,PSLSN    ,PSLZ0    ,PSLWL ,
     &  PSLCORI  ,PSLALBE  ,PSLEMIS  ,PSLLSMA  ,
     &  PSLVEGE  ,PSLPRWA  ,PSLPRSN  ,PSLARG   ,PSLSAB,
     &  PSLHV    ,PSLZ0H   ,PSLOROG  ,PSLDL    ,PSLDM ,
     &  PSLXTS   ,PSLXWS   ,PSLXWP   ,PSLXSN   ,PSLXTP)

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

!     Externals :   MPE_RECV - receive message
!     ---------     MPE_SEND - send message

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
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCT0   , ONLY : NPROC    ,LCANARI  ,LCASIG
      USE YOMLUN   , ONLY : NULERR
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
      USE YOMGLOBS , ONLY : MAXSENDOBS,MAXRECVOBS,NOBSSEND ,NSTASEND ,
     &            NTYPSEND ,NOBSRECV ,NSTARECV ,NLOCRECV
      USE YOMGLOBS2, ONLY : NSELOBS
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGOBSEQ
      USE QARBUR   , ONLY : EMMH     ,EMMZ     ,EMMST
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,
     &            GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,GOMO35   ,
     &            GOMCLW5  ,GOMCIW5  ,GOMCC5   ,
     &            GOSP     ,GOSTS    ,
     &            GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,
     &            GOSP5    ,GOSTS5   ,
     &            GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,GSMO35   ,
     &            GSMCLW5  ,GSMCIW5  ,GSMCC5   ,
     &            GSSP     ,GSSTS    ,GSSWS    ,
     &            GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,
     &            GSSP5    ,GSSTS5   ,GSSWS5   ,
     &            GSSSN5   ,GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,
     &            GSCPS    ,GSCTS    ,GSCZ0    ,
     &            GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,
     &            GSCPS5   ,GSCTS5   ,GSCZ05   ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC

      USE YOMCTOBS , ONLY : ECALBE   ,ECCORI   ,ECEMIS   ,ECLSMA   ,
     &            ECOROG   ,ECVEGE   ,ECPRWA   ,ECPRSN   ,ECARG    ,
     &            ECSAB    ,ECHV     ,ECZ0H    ,ECDL     ,ECDM     ,
     &            ECCLITS  ,ECCLITP  ,ECCLIWS  ,ECCLIWP  ,ECCLISN

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) ::  KOBTYP  (KPROMBMP)
      INTEGER, INTENT(IN) ::  KOBNUM  (KPROMBMP)
      INTEGER, INTENT(IN) ::  KOBNUMA (KPROMBMP)
      LOGICAL, INTENT(IN) ::  LDMVO5

      REAL, INTENT(IN) :: PSLU    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLV    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLT    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLQ    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLO3   (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLCLW  (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLCIW  (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLCC   (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLEZ   (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLEH   (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLEST  (KPROMB)
      REAL, INTENT(IN) :: PSLSP   (KPROMB)
      REAL, INTENT(IN) :: PSLTS   (KPROMB)
      REAL, INTENT(IN) :: PSLWS   (KPROMB)
      REAL, INTENT(IN) :: PSLSN   (KPROMB)
      REAL, INTENT(IN) :: PSLZ0   (KPROMB)
      REAL, INTENT(IN) :: PSLWL   (KPROMB)
      REAL, INTENT(IN) :: PSLDL   (KPROMB)
      REAL, INTENT(IN) :: PSLDM   (KPROMB)
      REAL, INTENT(IN) :: PSLOROG (KPROMB)
      REAL, INTENT(IN) :: PSLCORI (KPROMB)
      REAL, INTENT(IN) :: PSLALBE (KPROMB)
      REAL, INTENT(IN) :: PSLEMIS (KPROMB)
      REAL, INTENT(IN) :: PSLLSMA (KPROMB)
      REAL, INTENT(IN) :: PSLVEGE (KPROMB)
      REAL, INTENT(IN) :: PSLPRWA (KPROMB)
      REAL, INTENT(IN) :: PSLPRSN (KPROMB)
      REAL, INTENT(IN) :: PSLARG  (KPROMB)
      REAL, INTENT(IN) :: PSLSAB  (KPROMB)
      REAL, INTENT(IN) :: PSLHV   (KPROMB)
      REAL, INTENT(IN) :: PSLZ0H  (KPROMB)
      REAL, INTENT(IN) :: PSLXTS  (KPROMB)
      REAL, INTENT(IN) :: PSLXWS  (KPROMB)
      REAL, INTENT(IN) :: PSLXWP  (KPROMB)
      REAL, INTENT(IN) :: PSLXSN  (KPROMB)
      REAL, INTENT(IN) :: PSLXTP  (KPROMB)

      REAL ZBUFS(MAXSENDOBS*(10*NFLEVG+7+15+4)) ! Send buffer
      REAL ZBUFR(MAXRECVOBS*(10*NFLEVG+7+15+4)) ! Receive buffer

!    -------------------------------------------------------------------
!*       0.  BUFFER LENGTHS.
!            --------------

      IBUFLENS = SIZE(ZBUFS)
      IBUFLENR = SIZE(ZBUFR)

      ITS = NTSLOTNO

                  IOU  =0
                  IOV  =IOU
      IF(LGOMU)   IOV  =IOU+1
                  IOT  =IOV
      IF(LGOMV)   IOT  =IOV+1
                  IOQ  =IOT
      IF(LGOMT)   IOQ  =IOT+1
                  IOO3 =IOQ
      IF(LGOMQ)   IOO3 =IOQ+1
                  IOCLW=IOO3
      IF(LGOMO3)  IOCLW=IOO3+1
                  IOCIW=IOCLW
      IF(LGOMCLW) IOCIW=IOCLW+1
                  IOCC =IOCIW
      IF(LGOMCIW) IOCC =IOCIW+1
                  ION  =IOCC
      IF(LGOMCC)  ION  =IOCC+1

                  ISU  =0
                  ISV  =ISU
      IF(LGSMU)   ISV  =ISU+1
                  IST  =ISV
      IF(LGSMV)   IST  =ISV+1
                  ISQ  =IST
      IF(LGSMT)   ISQ  =IST+1
                  ISO3 =ISQ
      IF(LGSMQ)   ISO3 =ISQ+1
                  ISCLW=ISO3
      IF(LGSMO3)  ISCLW=ISO3+1
                  ISCIW=ISCLW
      IF(LGSMCLW) ISCIW=ISCLW+1
                  ISCC =ISCIW
      IF(LGSMCIW) ISCC =ISCIW+1
                  ISN  =ISCC
      IF(LGSMCC)  ISN  =ISCC+1

!    -------------------------------------------------------------------
!*       1.  CANARI RESIZING.
!            ---------------

! We have to resize arrays in QARBUR and in YOMCTOBS to take into account
! the obs of the halo which have been added after the first allocation
! of these arrays.

      IF ( LCANARI .AND. NPROC.GT.1 ) THEN
        DEALLOCATE(ECOROG)
        ALLOCATE(ECOROG(NOBTOT))
        ECOROG(:) = 0.
        DEALLOCATE(ECCORI)
        ALLOCATE(ECCORI(NOBTOT))
        ECCORI(:) = 0.
        DEALLOCATE(ECALBE)
        ALLOCATE(ECALBE(NOBTOT))
        ECALBE(:) = 0.
        DEALLOCATE(ECEMIS)
        ALLOCATE(ECEMIS(NOBTOT))
        ECEMIS(:) = 0.
        DEALLOCATE(ECLSMA)
        ALLOCATE(ECLSMA(NOBTOT))
        ECLSMA(:) = 0.
        DEALLOCATE(ECVEGE)
        ALLOCATE(ECVEGE(NOBTOT))
        ECVEGE(:) = 0.
        DEALLOCATE(ECDL)
        ALLOCATE(ECDL(NOBTOT))
        ECDL(:) = 0.
        DEALLOCATE(ECDM)
        ALLOCATE(ECDM(NOBTOT))
        ECDM(:) = 0.
        IF (LCASIG) THEN
          DEALLOCATE(EMMZ)
          ALLOCATE(EMMZ(NFLEVG,NOBTOT))
          EMMZ(:,:) = 0.
          DEALLOCATE(EMMH)
          ALLOCATE(EMMH(NFLEVG,NOBTOT))
          EMMH(:,:) = 0.
          DEALLOCATE(EMMST)
          ALLOCATE(EMMST(NOBTOT))
          EMMST(:) = 0.
        ENDIF
        DEALLOCATE(ECPRWA)
        ALLOCATE(ECPRWA(NOBTOT))
        ECPRWA(:) = 0.
        DEALLOCATE(ECPRSN)
        ALLOCATE(ECPRSN(NOBTOT))
        ECPRSN(:) = 0.
        DEALLOCATE(ECCLITS)
        ALLOCATE(ECCLITS(NOBTOT))
        ECCLITS(:) = 0.
        DEALLOCATE(ECCLIWS)
        ALLOCATE(ECCLIWS(NOBTOT))
        ECCLIWS(:) = 0.
        DEALLOCATE(ECCLIWP)
        ALLOCATE(ECCLIWP(NOBTOT))
        ECCLIWP(:) = 0.
        DEALLOCATE(ECCLISN)
        ALLOCATE(ECCLISN(NOBTOT))
        ECCLISN(:) = 0.
        DEALLOCATE(ECCLITP)
        ALLOCATE(ECCLITP(NOBTOT))
        ECCLITP(:) = 0.
        IF (LSOLV) THEN
          DEALLOCATE(ECARG)
          ALLOCATE(ECARG(NOBTOT))
          ECARG(:) = 0.
          DEALLOCATE(ECSAB)
          ALLOCATE(ECSAB(NOBTOT))
          ECSAB(:) = 0.
          DEALLOCATE(ECHV)
          ALLOCATE(ECHV(NOBTOT))
          ECHV(:) = 0.
          DEALLOCATE(ECZ0H)
          ALLOCATE(ECZ0H(NOBTOT))
          ECZ0H(:) = 0.
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       2.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            --------------------------------------

      PROCESSOR_LOOP: DO JROC = 1 , NPROC-1

!*        2.1  SEND

        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        IF(NOBSSEND(ISEND,ITS).GT.0) THEN

!*        2.1.1 PACK SEND BUFFER

          IBP = 0
          IOFF = NSTASEND(ISEND,ITS)                   ! Offset within send ar.
          IOFFTS = NSTASEND(ISEND,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
          DO JOBS = 1,NOBSSEND(ISEND,ITS)
            IOBS = IOFFTS+JOBS
            ITYP = NTYPSEND(IOFF+JOBS)

            IF (ITYP.EQ.NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
!OCL NOVREC
              DO J = 1,NFLEVG
                IF(LGSMU)   ZBUFS(IBP+ISU*NFLEVG+J)   = PSLU  (IOBS,J)
                IF(LGSMV)   ZBUFS(IBP+ISV*NFLEVG+J)   = PSLV  (IOBS,J)
                IF(LGSMT)   ZBUFS(IBP+IST*NFLEVG+J)   = PSLT  (IOBS,J)
                IF(LGSMQ)   ZBUFS(IBP+ISQ*NFLEVG+J)   = PSLQ  (IOBS,J)
                IF(LGSMO3)  ZBUFS(IBP+ISO3*NFLEVG+J)  = PSLO3 (IOBS,J)
                IF(LGSMCLW) ZBUFS(IBP+ISCLW*NFLEVG+J) = PSLCLW(IOBS,J)
                IF(LGSMCIW) ZBUFS(IBP+ISCIW*NFLEVG+J) = PSLCIW(IOBS,J)
                IF(LGSMCC)  ZBUFS(IBP+ISCC*NFLEVG+J)  = PSLCC (IOBS,J)
              ENDDO
              IBP = IBP+ISN*NFLEVG
              ZBUFS(IBP+1) =  PSLU (IOBS,NFLEVG)
              ZBUFS(IBP+2) =  PSLV (IOBS,NFLEVG)
              ZBUFS(IBP+3) =  PSLSP(IOBS)
              ZBUFS(IBP+4) =  PSLTS(IOBS)
              ZBUFS(IBP+5) =  PSLWS(IOBS)
              ZBUFS(IBP+6) =  PSLSN(IOBS)
              ZBUFS(IBP+7) =  PSLZ0(IOBS)
              ZBUFS(IBP+8) =  PSLWL(IOBS)
              IBP = IBP+8

            ELSEIF (ITYP.EQ.NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
              ZBUFS(IBP+1) =  PSLU (IOBS,NFLEVG)
              ZBUFS(IBP+2) =  PSLV (IOBS,NFLEVG)
              ZBUFS(IBP+3) =  PSLT (IOBS,NFLEVG)
              ZBUFS(IBP+4) =  PSLQ (IOBS,NFLEVG)
              ZBUFS(IBP+5) =  PSLSP(IOBS)
              ZBUFS(IBP+6) =  PSLTS(IOBS)
              ZBUFS(IBP+7) =  PSLZ0(IOBS)
              IBP = IBP+7

            ELSE
!            Copy model variables for conventional obs operators
!OCL NOVREC
              DO J = 1,NFLEVG
                IF(LGOMU)   ZBUFS(IBP+IOU*NFLEVG+J)   = PSLU  (IOBS,J)
                IF(LGOMV)   ZBUFS(IBP+IOV*NFLEVG+J)   = PSLV  (IOBS,J)
                IF(LGOMT)   ZBUFS(IBP+IOT*NFLEVG+J)   = PSLT  (IOBS,J)
                IF(LGOMQ)   ZBUFS(IBP+IOQ*NFLEVG+J)   = PSLQ  (IOBS,J)
                IF(LGOMO3)  ZBUFS(IBP+IOO3*NFLEVG+J)  = PSLO3 (IOBS,J)
                IF(LGOMCLW) ZBUFS(IBP+IOCLW*NFLEVG+J) = PSLCLW(IOBS,J)
                IF(LGOMCIW) ZBUFS(IBP+IOCIW*NFLEVG+J) = PSLCIW(IOBS,J)
                IF(LGOMCC)  ZBUFS(IBP+IOCC*NFLEVG+J)  = PSLCC (IOBS,J)
              ENDDO
              IBP = IBP+ION*NFLEVG
              ZBUFS(IBP+1) =  PSLSP(IOBS)
              ZBUFS(IBP+2) =  PSLTS(IOBS)
              ZBUFS(IBP+3) =  PSLWS(IOBS)
              ZBUFS(IBP+4) =  PSLSN(IOBS)
              ZBUFS(IBP+5) =  PSLZ0(IOBS)
              ZBUFS(IBP+6) =  PSLWL(IOBS)
              IBP = IBP+6
            ENDIF

            ZBUFS(IBP+1) = PSLOROG(IOBS)
            ZBUFS(IBP+2) = PSLCORI(IOBS)
            ZBUFS(IBP+3) = PSLALBE(IOBS)
            ZBUFS(IBP+4) = PSLEMIS(IOBS)
            ZBUFS(IBP+5) = PSLLSMA(IOBS)
            ZBUFS(IBP+6) = PSLVEGE(IOBS)
            ZBUFS(IBP+7) = PSLDL  (IOBS)
            ZBUFS(IBP+8) = PSLDM  (IOBS)
            IBP = IBP+8

            IF (LCANARI.AND.LCASIG) THEN
!            Copy model error if asked in Canari
              DO JLEV = 1,NFLEVG
                ZBUFS(IBP+0*NFLEVG+JLEV) = PSLEZ(IOBS,JLEV)
                ZBUFS(IBP+1*NFLEVG+JLEV) = PSLEH(IOBS,JLEV)
              ENDDO
              IBP = IBP+2*NFLEVG
              ZBUFS(IBP+1) =  PSLEST(IOBS)
              IBP=IBP+1
            ENDIF
            IF (LCANARI) THEN
!            Precipitations and surface climatology for Canari
              ZBUFS(IBP+1) = PSLPRWA(IOBS)
              ZBUFS(IBP+2) = PSLPRSN(IOBS)
              ZBUFS(IBP+3) = PSLXTS(IOBS)
              ZBUFS(IBP+4) = PSLXWS(IOBS)
              ZBUFS(IBP+5) = PSLXWP(IOBS)
              ZBUFS(IBP+6) = PSLXSN(IOBS)
              ZBUFS(IBP+7) = PSLXTP(IOBS)
              IBP = IBP+7
            ENDIF
            IF (LCANARI .AND. LSOLV) THEN
              ZBUFS(IBP+1) = PSLARG(IOBS)
              ZBUFS(IBP+2) = PSLSAB(IOBS)
              ZBUFS(IBP+3) = PSLHV (IOBS)
              ZBUFS(IBP+4) = PSLZ0H(IOBS)
              IBP = IBP+4
            ENDIF
          ENDDO

!*        2.1.2 SEND MESSAGE

          ITAG  = MTAGOBSEQ
          ILEN  = IBP
          IF (ILEN.GT.IBUFLENS) THEN
            WRITE(NULERR,'(A)') ' MPOBSEQ: SEND BUFFER TOO SMALL'
            CALL ABOR1(' MPOBSEQ: SEND BUFFER TOO SMALL')
          ENDIF
          CALL MPE_SEND(ZBUFS,ILEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &                  IERR)
          IF (IERR.LT.0) CALL ABOR1(' MPOBSEQ: ERROR IN MPE_SEND')

        ENDIF

!*        2.2  RECEIVE

        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        IF (NOBSRECV(IRECV,ITS).GT.0) THEN

!*        2.2.1 RECEIVE MESSAGE

          ITAG  = MTAGOBSEQ
          CALL MPE_RECV(ZBUFR,IBUFLENR,MREALT,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' MPOBSEQ: ERROR IN MPE_RECV')

!*        2.2.2  UNPACK RECEIVE BUFFER

          IBP = 0
          IOFF = NSTARECV(IRECV,ITS)
          DO JOBS = 1,NOBSRECV(IRECV,ITS)
            IOBS = NLOCRECV(IOFF+JOBS)
            ITYP = KOBTYP(IOBS)

! test suivant indispensable dans le cas ou une selection a ete faite sur les obs
!  (Aladin notamment)
            IF (ITYP.GT.99) THEN
              ITYP=ITYP-100
              IF (ITYP.EQ.NSATEM) THEN
                IBP = IBP+ISN*NFLEVG
                IBP = IBP+8
              ELSEIF (ITYP.EQ.NSCATT) THEN
                IBP = IBP+7
              ELSE
                IBP = IBP+ION*NFLEVG
                IBP = IBP+6
              ENDIF
              IBP = IBP+8
              IF (LCANARI.AND.LCASIG) IBP = IBP+2*NFLEVG+1
              IF (LCANARI) IBP = IBP+7
              IF (LCANARI.AND.LSOLV) IBP = IBP+4

            ELSE
              INUM = KOBNUM(IOBS)

              IF (ITYP.EQ.NSATEM) THEN
!              Copy model variables for SATEM/TOVS obs operators
                DO J = 1,NFLEVG
                  IF(LDMVO5) THEN
                    IF(LGSMU)  GSMU5  (J,INUM)=ZBUFR(IBP+ISU*NFLEVG+J)
                    IF(LGSMV)  GSMV5  (J,INUM)=ZBUFR(IBP+ISV*NFLEVG+J)
                    IF(LGSMT)  GSMT5  (J,INUM)=ZBUFR(IBP+IST*NFLEVG+J)
                    IF(LGSMQ)  GSMQ5  (J,INUM)=ZBUFR(IBP+ISQ*NFLEVG+J)
                    IF(LGSMO3) GSMO35 (J,INUM)=ZBUFR(IBP+ISO3*NFLEVG+J)
                    IF(LGSMCLW)GSMCLW5(J,INUM)=ZBUFR(IBP+ISCLW*NFLEVG+J)
                    IF(LGSMCIW)GSMCIW5(J,INUM)=ZBUFR(IBP+ISCIW*NFLEVG+J)
                    IF(LGSMCC) GSMCC5 (J,INUM)=ZBUFR(IBP+ISCC*NFLEVG+J)
                  ELSE
                    IF(LGSMU)  GSMU  (J,INUM)=ZBUFR(IBP+ISU*NFLEVG+J)
                    IF(LGSMV)  GSMV  (J,INUM)=ZBUFR(IBP+ISV*NFLEVG+J)
                    IF(LGSMT)  GSMT  (J,INUM)=ZBUFR(IBP+IST*NFLEVG+J)
                    IF(LGSMQ)  GSMQ  (J,INUM)=ZBUFR(IBP+ISQ*NFLEVG+J)
                    IF(LGSMO3) GSMO3 (J,INUM)=ZBUFR(IBP+ISO3*NFLEVG+J)
                    IF(LGSMCLW)GSMCLW(J,INUM)=ZBUFR(IBP+ISCLW*NFLEVG+J)
                    IF(LGSMCIW)GSMCIW(J,INUM)=ZBUFR(IBP+ISCIW*NFLEVG+J)
                    IF(LGSMCC) GSMCC (J,INUM)=ZBUFR(IBP+ISCC*NFLEVG+J)
                  ENDIF
                ENDDO
                IBP = IBP+ISN*NFLEVG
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
                IBP = IBP+8

              ELSEIF (ITYP.EQ.NSCATT) THEN
!              Copy model variables for Scatterometer obs operators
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
                IBP = IBP+7

              ELSE
!              Copy model variables for conventional obs operators
                DO J = 1,NFLEVG
                  IF(LDMVO5) THEN
                    IF(LGOMU)  GOMU5  (J,INUM)=ZBUFR(IBP+IOU*NFLEVG+J)
                    IF(LGOMV)  GOMV5  (J,INUM)=ZBUFR(IBP+IOV*NFLEVG+J)
                    IF(LGOMT)  GOMT5  (J,INUM)=ZBUFR(IBP+IOT*NFLEVG+J)
                    IF(LGOMQ)  GOMQ5  (J,INUM)=ZBUFR(IBP+IOQ*NFLEVG+J)
                    IF(LGOMO3) GOMO35 (J,INUM)=ZBUFR(IBP+IOO3*NFLEVG+J)
                    IF(LGOMCLW)GOMCLW5(J,INUM)=ZBUFR(IBP+IOCLW*NFLEVG+J)
                    IF(LGOMCIW)GOMCIW5(J,INUM)=ZBUFR(IBP+IOCIW*NFLEVG+J)
                    IF(LGOMCC) GOMCC5 (J,INUM)=ZBUFR(IBP+IOCC*NFLEVG+J)
                  ELSE
                    IF(LGOMU)  GOMU  (J,INUM)=ZBUFR(IBP+IOU*NFLEVG+J)
                    IF(LGOMV)  GOMV  (J,INUM)=ZBUFR(IBP+IOV*NFLEVG+J)
                    IF(LGOMT)  GOMT  (J,INUM)=ZBUFR(IBP+IOT*NFLEVG+J)
                    IF(LGOMQ)  GOMQ  (J,INUM)=ZBUFR(IBP+IOQ*NFLEVG+J)
                    IF(LGOMO3) GOMO3 (J,INUM)=ZBUFR(IBP+IOO3*NFLEVG+J)
                    IF(LGOMCLW)GOMCLW(J,INUM)=ZBUFR(IBP+IOCLW*NFLEVG+J)
                    IF(LGOMCIW)GOMCIW(J,INUM)=ZBUFR(IBP+IOCIW*NFLEVG+J)
                    IF(LGOMCC) GOMCC (J,INUM)=ZBUFR(IBP+IOCC*NFLEVG+J)
                  ENDIF
                ENDDO
                IBP = IBP+ION*NFLEVG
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
                ENDIF
                IBP = IBP+6
              ENDIF
              INUMA = KOBNUMA(IOBS)
              ECOROG(INUMA) = ZBUFR(IBP+1)
              ECCORI(INUMA) = ZBUFR(IBP+2)
              ECALBE(INUMA) = ZBUFR(IBP+3)
              ECEMIS(INUMA) = ZBUFR(IBP+4)
              ECLSMA(INUMA) = ZBUFR(IBP+5)
              ECVEGE(INUMA) = ZBUFR(IBP+6)
              ECDL  (INUMA) = ZBUFR(IBP+7)
              ECDM  (INUMA) = ZBUFR(IBP+8)
              IBP = IBP+8

              IF (LCANARI.AND.LCASIG) THEN
                DO JLEV = 1,NFLEVG
                  EMMZ(JLEV,INUMA) = ZBUFR(IBP+JLEV)
                  EMMH(JLEV,INUMA) = ZBUFR(IBP+NFLEVG+JLEV)
                ENDDO
                IBP = IBP+2*NFLEVG
                EMMST(INUMA) = ZBUFR(IBP+1)
                IBP=IBP+1
              ENDIF
              IF (LCANARI) THEN
                ECPRWA(INUMA)  = ZBUFR(IBP+1)
                ECPRSN(INUMA)  = ZBUFR(IBP+2)
                ECCLITS(INUMA) = ZBUFR(IBP+3)
                ECCLIWS(INUMA) = ZBUFR(IBP+4)
                ECCLIWP(INUMA) = ZBUFR(IBP+5)
                ECCLISN(INUMA) = ZBUFR(IBP+6)
                ECCLITP(INUMA) = ZBUFR(IBP+7)
                IBP = IBP+7
              ENDIF  
              IF (LCANARI.AND.LSOLV) THEN
                ECARG (INUMA) = ZBUFR(IBP+1)
                ECSAB (INUMA) = ZBUFR(IBP+2)
                ECHV  (INUMA) = ZBUFR(IBP+3)
                ECZ0H (INUMA) = ZBUFR(IBP+4)
                IBP = IBP+4
              ENDIF
            ENDIF

          ENDDO
        ENDIF
      ENDDO PROCESSOR_LOOP

!    ------------------------------------------------------------------
!*       3.  COPY YOUR OWN OBS.EQ. TO RECEIVE ARRAYS.
!            ---------------------------------------

      IOFFS = NSTASEND(MYPROC,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
      IOFFR = NSTARECV(MYPROC,ITS)                 ! Global offset
      DO JOBS = 1,NOBSSEND(MYPROC,ITS)
        IOBSL = IOFFS+JOBS
        IOBS  = NLOCRECV(IOFFR+JOBS)
        ITYP = KOBTYP(IOBS)
! test suivant indispensable dans le cas ou une selection a ete faite sur les obs
!  (Aladin notamment)
        IF (ITYP.GT.99) CYCLE

        INUM = KOBNUM(IOBS)
        IF (ITYP.EQ.NSATEM) THEN
          DO J=1,NFLEVG
            IF(LDMVO5) THEN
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
        ELSEIF(ITYP.NE.NSCATT) THEN
          DO J=1,NFLEVG
            IF(LDMVO5) THEN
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

!OCL NOVREC
      DO JOBS = 1,NOBSSEND(MYPROC,ITS)
        IOBSL = IOFFS+JOBS
        IOBS  = NLOCRECV(IOFFR+JOBS)
        ITYP = KOBTYP(IOBS)

! test suivant indispensable dans le cas ou une selection a ete faite sur les obs
!  (Aladin notamment)
        IF (ITYP.GT.99) CYCLE

        INUM = KOBNUM(IOBS)

!*          2. Copy model surface variables

        IF (ITYP.EQ.NSATEM) THEN
          IF(LDMVO5) THEN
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
        ELSEIF (ITYP.EQ.NSCATT) THEN
          IF(LDMVO5) THEN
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
          IF(LDMVO5) THEN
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
          ENDIF  
        ENDIF

      ENDDO

!OCL NOVREC
      DO JOBS = 1,NOBSSEND(MYPROC,ITS)
        IOBSL = IOFFS+JOBS
        IOBS  = NLOCRECV(IOFFR+JOBS)
        ITYP = KOBTYP(IOBS)

! test suivant indispensable dans le cas ou une selection a ete faite sur les obs
!  (Aladin notamment)
        IF (ITYP.GT.99) CYCLE

        INUMA = KOBNUMA(IOBS)

        ECOROG(INUMA) = PSLOROG(IOBSL)
        ECCORI(INUMA) = PSLCORI(IOBSL)
        ECALBE(INUMA) = PSLALBE(IOBSL)
        ECEMIS(INUMA) = PSLEMIS(IOBSL)
        ECLSMA(INUMA) = PSLLSMA(IOBSL)
        ECVEGE(INUMA) = PSLVEGE(IOBSL)
        ECDL  (INUMA) = PSLDL  (IOBSL)
        ECDM  (INUMA) = PSLDM  (IOBSL)

        IF (LCANARI.AND.LCASIG) THEN
!        Model errors for Canari
          DO JLEV = 1,NFLEVG
            EMMZ(JLEV,INUMA) = PSLEZ(IOBSL,JLEV)
            EMMH(JLEV,INUMA) = PSLEH(IOBSL,JLEV)
          ENDDO
          EMMST(INUMA) = PSLEST(IOBSL)
        ENDIF
        IF (LCANARI) THEN
!        Precipitations and surface climatology for Canari
          ECPRWA(INUMA) = PSLPRWA(IOBSL)
          ECPRSN(INUMA) = PSLPRSN(IOBSL)
          ECCLITS(INUMA) = PSLXTS(IOBSL)
          ECCLIWS(INUMA) = PSLXWS(IOBSL)
          ECCLIWP(INUMA) = PSLXWP(IOBSL)
          ECCLISN(INUMA) = PSLXSN(IOBSL)
          ECCLITP(INUMA) = PSLXTP(IOBSL)
        ENDIF  
        IF (LCANARI .AND. LSOLV) THEN
          ECARG (INUMA) = PSLARG (IOBSL)
          ECSAB (INUMA) = PSLSAB (IOBSL)
          ECHV  (INUMA) = PSLHV  (IOBSL)
          ECZ0H (INUMA) = PSLZ0H (IOBSL)
        ENDIF
      ENDDO

!    ------------------------------------------------------------------
      RETURN
      END SUBROUTINE MPOBSEQ
