      SUBROUTINE MPOBSEQ(
     &  KPROMB,KPROMBMP,KOBTYP,
     &  PSLU     ,PSLV     ,PSLT     ,PSLQ     ,
     &  PSLCLW   ,PSLCC    ,PSLEZ    ,PSLEH    ,
     &  PSLSP    ,PSLEST   ,
     &  PSLTS    ,PSLWS    ,PSLSN    ,PSLZ0    ,PSLWL ,
     &  PSLCORI  ,PSLALBE  ,PSLEMIS  ,PSLLSMA  ,
     &  PSLVEGE  ,PSLPRWA  ,PSLPRSN  ,PSLARG   ,PSLSAB,
     &  PSLHV    ,PSLZ0H   ,PSLOROG  ,PSLDL    ,PSLDM ,
     &  PSLXTS   ,PSLXWS   ,PSLXWP   ,PSLXSN   ,PSLXTP, 
     &  PSLUMP   ,PSLVMP   ,PSLTMP   ,PSLQMP   ,
     &  PSLCLWMP ,PSLCCMP  ,PSLEZMP  ,PSLEHMP  ,
     &  PSLSPMP  ,PSLESTMP ,
     &  PSLTSMP  ,PSLWSMP  ,PSLSNMP  ,PSLZ0MP  ,PSLWLMP ,
     &  PSLCORIMP,PSLALBEMP,PSLEMISMP,PSLLSMAMP,
     &  PSLVEGEMP,PSLPRWAMP,PSLPRSNMP,PSLARGMP ,PSLSABMP,
     &  PSLHVMP  ,PSLZ0HMP ,PSLOROGMP,PSLDLMP  ,PSLDMMP ,
     &  PSLXTSMP ,PSLXWSMP ,PSLXWPMP ,PSLXSNMP ,PSLXTPMP)

!**** *MPOBSEQ* Message passing of obs.eq.

!     Purpose :  Exchange GOM arrays
!     -------
!     Interface : CALL MPOBSEQ(..)
!     ---------

!       Explicit arguments : KPROMB = number of observations processed in SLINT
!       ------------------   KPROMBMP = number of obs. on my processor (NOBTOT)
!                            KOBTYP(KPROMB) = obs types
!                            PSLU etc. - interpolated obs eq.
!                            PSLUMP etc. - interpolated obs eq. for my obs.

!       Implicit arguments : 
!       ------------------

!     Externals :   MPE_RECV - recieve message
!     ---------     MPE_SEND - send message

!     Author : Mats Hamrud *ECMWF*
!     ------

!     Modifications :
!     -------------
!     95-12-08 M.Hamrud    Original
!     96-12-01 M.Hamrud    4-D var
!     97-02-22 B. Urban    Added PSLXTS,PSLXWS,PSLXWP,PSLXSN,PSLXTP and
!                            PSLXTSMP,PSLXWSMP,PSLXWPMP,PSLXSNMP,PSLXTPMP
!                            (surface climatology for Canari)
!     97-06-02 F.Taillefer Adds DL and DM arrays
!     97-10-10 F.Taillefer Adds model errors arrays (for Canari)
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : NPROC    ,LCANARI  ,LCASIG
      USE YOMLUN   , ONLY : NULERR
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
      USE YOMGLOBS , ONLY : MAXSENDOBS,MAXRECVOBS,NOBSSEND ,NSTASEND ,
     &            NTYPSEND ,NOBSRECV ,NSTARECV ,NLOCRECV
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGOBSEQ

      IMPLICIT LOGICAL(L)


      INTEGER, INTENT(IN) ::  KOBTYP  (KPROMB)

      REAL, INTENT(IN) :: PSLU    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLV    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLT    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLQ    (KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PSLCLW  (KPROMB,NFLEVG)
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

      REAL, INTENT(OUT) :: PSLUMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLVMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLTMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLQMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLCLWMP(KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLCCMP (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLEZMP (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLEHMP (KPROMBMP,NFLEVG)
      REAL, INTENT(OUT) :: PSLESTMP(KPROMBMP)
      REAL, INTENT(OUT) :: PSLSPMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLTSMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLWSMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLSNMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLZ0MP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLDLMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLDMMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLWLMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLOROGMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLCORIMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLALBEMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLEMISMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLLSMAMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLVEGEMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLPRWAMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLPRSNMP (KPROMBMP)
      REAL, INTENT(OUT) :: PSLARGMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLSABMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLHVMP   (KPROMBMP)
      REAL, INTENT(OUT) :: PSLZ0HMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLXTSMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLXWSMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLXWPMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLXSNMP  (KPROMBMP)
      REAL, INTENT(OUT) :: PSLXTPMP  (KPROMBMP)

      REAL ZBUFS(MAXSENDOBS*(8*NFLEVG+7+12+5)) ! Send buffer
      REAL ZBUFR(MAXRECVOBS*(8*NFLEVG+7+12+5)) ! Recieve buffer

!    -------------------------------------------------------------------
!*       0.  BUFFER LENGTHS.
!            ---------------

      IBUFLENS = SIZE(ZBUFS)
      IBUFLENR = SIZE(ZBUFR)

      ITS = NTSLOTNO

!    -------------------------------------------------------------------
!*       1.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            ---------------------------------------

      PROCESSOR_LOOP:DO JROC=1,NPROC-1

!*        1.1  SEND

        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        IF(NOBSSEND(ISEND,ITS).GT.0) THEN

!*        1.1.1 PACK SEND BUFFER

          IBP = 0
          IOFF = NSTASEND(ISEND,ITS)                   ! Offset within send ar.
          IOFFTS = NSTASEND(ISEND,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
          DO JOBS = 1,NOBSSEND(ISEND,ITS)
            IOBS = IOFFTS+JOBS
            ITYP = NTYPSEND(IOFF+JOBS)

            IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &          ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &          ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &          ITYP.EQ.NPAOB  ) THEN
!            Copy model variables for conventional obs operators
              DO JLEV = 1,NFLEVG
                ZBUFS(IBP+0*NFLEVG+JLEV) = PSLU  (IOBS,JLEV)
                ZBUFS(IBP+1*NFLEVG+JLEV) = PSLV  (IOBS,JLEV)
                ZBUFS(IBP+2*NFLEVG+JLEV) = PSLT  (IOBS,JLEV)
                ZBUFS(IBP+3*NFLEVG+JLEV) = PSLQ  (IOBS,JLEV)
                ZBUFS(IBP+4*NFLEVG+JLEV) = PSLCLW(IOBS,JLEV)
                ZBUFS(IBP+5*NFLEVG+JLEV) = PSLCC (IOBS,JLEV)
              ENDDO
              IBP = IBP+6*NFLEVG
              ZBUFS(IBP+1) =  PSLSP(IOBS)
              ZBUFS(IBP+2) =  PSLTS(IOBS)
              ZBUFS(IBP+3) =  PSLWS(IOBS)
              ZBUFS(IBP+4) =  PSLSN(IOBS)
              ZBUFS(IBP+5) =  PSLZ0(IOBS)
              ZBUFS(IBP+6) =  PSLWL(IOBS)
              IBP = IBP+6

            ELSEIF (ITYP.EQ.NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
              DO JLEV = 1,NFLEVG
                ZBUFS(IBP+0*NFLEVG+JLEV) = PSLT  (IOBS,JLEV)
                ZBUFS(IBP+1*NFLEVG+JLEV) = PSLQ  (IOBS,JLEV)
                ZBUFS(IBP+2*NFLEVG+JLEV) = PSLCLW(IOBS,JLEV)
                ZBUFS(IBP+3*NFLEVG+JLEV) = PSLCC (IOBS,JLEV)
              ENDDO
              IBP = IBP+4*NFLEVG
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

!*        1.1.2 SEND MESSAGE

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

!*         1.2  RECEIVE

        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        IF (NOBSRECV(IRECV,ITS).GT.0) THEN

!*         1.2.1 RECEIVE MESSAGE

          ITAG  = MTAGOBSEQ
          CALL MPE_RECV(ZBUFR,IBUFLENR,MREALT,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' MPOBSEQ: ERROR IN MPE_RECV')

!*        1.2.2  UNPACK RECEIVE BUFFER

          IBP = 0
          DO JOBS = 1,NOBSRECV(IRECV,ITS)
            IOFF = NSTARECV(IRECV,ITS)
            IOBS = NLOCRECV(IOFF+JOBS)
            ITYP = KOBTYP(IOBS)

            IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &          ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &          ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &          ITYP.EQ.NPAOB  ) THEN
!            Copy model variables for conventional obs operators
              DO JLEV = 1,NFLEVG
                PSLUMP  (IOBS,JLEV) = ZBUFR(IBP+0*NFLEVG+JLEV)
                PSLVMP  (IOBS,JLEV) = ZBUFR(IBP+1*NFLEVG+JLEV)
                PSLTMP  (IOBS,JLEV) = ZBUFR(IBP+2*NFLEVG+JLEV)
                PSLQMP  (IOBS,JLEV) = ZBUFR(IBP+3*NFLEVG+JLEV)
                PSLCLWMP(IOBS,JLEV) = ZBUFR(IBP+4*NFLEVG+JLEV)
                PSLCCMP (IOBS,JLEV) = ZBUFR(IBP+5*NFLEVG+JLEV)
              ENDDO
              IBP = IBP+6*NFLEVG
              PSLSPMP(IOBS) = ZBUFR(IBP+1)
              PSLTSMP(IOBS) = ZBUFR(IBP+2)
              PSLWSMP(IOBS) = ZBUFR(IBP+3)
              PSLSNMP(IOBS) = ZBUFR(IBP+4)
              PSLZ0MP(IOBS) = ZBUFR(IBP+5)
              PSLWLMP(IOBS) = ZBUFR(IBP+6)
              IBP = IBP+6

            ELSEIF (ITYP.EQ.NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
              DO JLEV = 1,NFLEVG
                PSLTMP  (IOBS,JLEV) = ZBUFR(IBP+0*NFLEVG+JLEV)
                PSLQMP  (IOBS,JLEV) = ZBUFR(IBP+1*NFLEVG+JLEV)
                PSLCLWMP(IOBS,JLEV) = ZBUFR(IBP+2*NFLEVG+JLEV)
                PSLCCMP (IOBS,JLEV) = ZBUFR(IBP+3*NFLEVG+JLEV)
              ENDDO
              IBP = IBP+4*NFLEVG
              PSLUMP (IOBS,NFLEVG) = ZBUFR(IBP+1)
              PSLVMP (IOBS,NFLEVG) = ZBUFR(IBP+2)
              PSLSPMP(IOBS)        = ZBUFR(IBP+3)
              PSLTSMP(IOBS)        = ZBUFR(IBP+4)
              PSLWSMP(IOBS)        = ZBUFR(IBP+5)
              PSLSNMP(IOBS)        = ZBUFR(IBP+6)
              PSLZ0MP(IOBS)        = ZBUFR(IBP+7)
              PSLWLMP(IOBS)        = ZBUFR(IBP+8)
              IBP = IBP+8

            ELSEIF (ITYP.EQ.NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
              PSLUMP (IOBS,NFLEVG) = ZBUFR(IBP+1)
              PSLVMP (IOBS,NFLEVG) = ZBUFR(IBP+2)
              PSLTMP (IOBS,NFLEVG) = ZBUFR(IBP+3)
              PSLQMP (IOBS,NFLEVG) = ZBUFR(IBP+4)
              PSLSPMP(IOBS)        = ZBUFR(IBP+5)
              PSLTSMP(IOBS)        = ZBUFR(IBP+6)
              IBP = IBP+6
            ELSE
              CALL ABOR1('MPOBSEQ:UNKNOWN OBS TYPE')
            ENDIF
            PSLOROGMP(IOBS) = ZBUFR(IBP+1)
            PSLCORIMP(IOBS) = ZBUFR(IBP+2)
            PSLALBEMP(IOBS) = ZBUFR(IBP+3)
            PSLEMISMP(IOBS) = ZBUFR(IBP+4)
            PSLLSMAMP(IOBS) = ZBUFR(IBP+5)
            PSLVEGEMP(IOBS) = ZBUFR(IBP+6)
            PSLDLMP  (IOBS) = ZBUFR(IBP+7)
            PSLDMMP  (IOBS) = ZBUFR(IBP+8)
            IBP = IBP+8

            IF (LCANARI.AND.LCASIG) THEN
!            Copy model error if asked in Canari
              DO JLEV = 1,NFLEVG
                PSLEZMP(IOBS,NFLEVG) = ZBUFR(IBP+JLEV)
                PSLEHMP(IOBS,NFLEVG) = ZBUFR(IBP+NFLEVG+JLEV)
              ENDDO
              IBP = IBP+2*NFLEVG
              PSLESTMP(IOBS) = ZBUFR(IBP+1)
              IBP=IBP+1
            ENDIF
            IF (LCANARI) THEN
              PSLPRWAMP(IOBS) = ZBUFR(IBP+1)
              PSLPRSNMP(IOBS) = ZBUFR(IBP+2)
              PSLXTSMP(IOBS) = ZBUFR(IBP+3)
              PSLXWSMP(IOBS) = ZBUFR(IBP+4)
              PSLXWPMP(IOBS) = ZBUFR(IBP+5)
              PSLXSNMP(IOBS) = ZBUFR(IBP+6)
              PSLXTPMP(IOBS) = ZBUFR(IBP+7)
              IBP = IBP+7
            ENDIF  
            IF (LCANARI .AND. LSOLV) THEN
              PSLARGMP (IOBS) = ZBUFR(IBP+1)
              PSLSABMP (IOBS) = ZBUFR(IBP+2)
              PSLHVMP  (IOBS) = ZBUFR(IBP+3)
              PSLZ0HMP (IOBS) = ZBUFR(IBP+4)
              IBP = IBP+4
            ENDIF

          ENDDO
        ENDIF
      ENDDO PROCESSOR_LOOP

!    ------------------------------------------------------------------
!*       2.  COPY YOUR OWN OBS.EQ. TO RECEIVE ARRAYS
!            ---------------------------------------

      IOFFS = NSTASEND(MYPROC,ITS)-NSTASEND(1,ITS) ! Offset within timeslot
      IOFFR = NSTARECV(MYPROC,ITS)                 ! Global offset
      DO JOBS = 1,NOBSSEND(MYPROC,ITS)
        IOBSL = IOFFS+JOBS
        IOBS  = NLOCRECV(IOFFR+JOBS)
        DO JLEV = 1,NFLEVG
          PSLUMP  (IOBS,JLEV) = PSLU  (IOBSL,JLEV) 
          PSLVMP  (IOBS,JLEV) = PSLV  (IOBSL,JLEV) 
          PSLTMP  (IOBS,JLEV) = PSLT  (IOBSL,JLEV) 
          PSLQMP  (IOBS,JLEV) = PSLQ  (IOBSL,JLEV) 
          PSLCLWMP(IOBS,JLEV) = PSLCLW(IOBSL,JLEV) 
          PSLCCMP (IOBS,JLEV) = PSLCC (IOBSL,JLEV) 
        ENDDO
      ENDDO
      DO JOBS = 1,NOBSSEND(MYPROC,ITS)
        IOBSL = IOFFS+JOBS
        IOBS  = NLOCRECV(IOFFR+JOBS)
        PSLSPMP(IOBS) = PSLSP(IOBSL)
        PSLTSMP(IOBS) = PSLTS(IOBSL)
        PSLWSMP(IOBS) = PSLWS(IOBSL)
        PSLSNMP(IOBS) = PSLSN(IOBSL)
        PSLZ0MP(IOBS) = PSLZ0(IOBSL)
        PSLWLMP(IOBS) = PSLWL(IOBSL)
        PSLDLMP(IOBS) = PSLDL(IOBSL)
        PSLDMMP(IOBS) = PSLDM(IOBSL)
        PSLOROGMP(IOBS) = PSLOROG(IOBSL)
        PSLCORIMP(IOBS) = PSLCORI(IOBSL)
        PSLALBEMP(IOBS) = PSLALBE(IOBSL)
        PSLEMISMP(IOBS) = PSLEMIS(IOBSL)
        PSLLSMAMP(IOBS) = PSLLSMA(IOBSL)
        PSLVEGEMP(IOBS) = PSLVEGE(IOBSL)

        IF (LCANARI.AND.LCASIG) THEN
!        Model errors for Canari
          DO JLEV = 1,NFLEVG
            PSLEZMP(IOBS,JLEV) = PSLEZ(IOBSL,JLEV)
            PSLEHMP(IOBS,JLEV) = PSLEH(IOBSL,JLEV)
          ENDDO
          PSLESTMP(IOBS) = PSLEST(IOBSL)
        ENDIF
        IF (LCANARI) THEN
!        Precipitations and surface climatology for Canari
          PSLPRWAMP(IOBS) = PSLPRWA(IOBSL)
          PSLPRSNMP(IOBS) = PSLPRSN(IOBSL)
          PSLXTSMP(IOBS) = PSLXTS(IOBSL)
          PSLXWSMP(IOBS) = PSLXWS(IOBSL)
          PSLXWPMP(IOBS) = PSLXWP(IOBSL)
          PSLXSNMP(IOBS) = PSLXSN(IOBSL)
          PSLXTPMP(IOBS) = PSLXTP(IOBSL)
        ENDIF  
        IF (LCANARI .AND. LSOLV) THEN
          PSLARGMP (IOBS) = PSLARG(IOBSL) 
          PSLSABMP (IOBS) = PSLSAB(IOBSL) 
          PSLHVMP  (IOBS) = PSLHV (IOBSL)
          PSLZ0HMP (IOBS) = PSLZ0H(IOBSL)
        ENDIF
      ENDDO

!    ------------------------------------------------------------------
      RETURN
      END SUBROUTINE MPOBSEQ
