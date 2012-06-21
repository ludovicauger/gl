      SUBROUTINE MPOBSEQAD(
     &   KPROMB,KPROMBMP,
     &   PSLU    ,PSLV    ,PSLT    ,PSLQ    ,
     &   PSLCLW  ,PSLCC   ,
     &   PSLSP   ,
     &   PSLDL   ,PSLDM   ,
     &   PSLTS   ,PSLWS   ,PSLSN   ,PSLZ0   ,PSLWL ,
     &   PSLUMP  ,PSLVMP  ,PSLTMP  ,PSLQMP  ,
     &   PSLCLWMP,PSLCCMP ,
     &   PSLSPMP ,
     &   PSLDLMP ,PSLDMMP ,
     &   PSLTSMP ,PSLWSMP ,PSLSNMP ,PSLZ0MP ,PSLWLMP)

!**** *MPOBSEQAD* Message passing of obs.eq.

!     Purpose : Exchange GOM arrays
!     ---------

!     Interface : CALL MPOBSEQAD(..)
!     -----------

!     Explicit arguments : KPROMB = number of observations processed in SLINT
!     -------------------- KPROMBMP = number of obs. on my processor
!                          PSLU etc. - interpolated obs eq.
!                          PSLUMP etc. - interpolated obs eq. for my obs.

!     Implicit arguments : 
!     ------------------

!     Externals :   MPE_RECV - recieve message
!     ---------     MPE_SEND - send message

!     Author : Mats Hamrud *ECMWF*
!     ------

!     Modifications :
!     -------------
!       95-12-08 M.Hamrud Original
!     96-12-01 M.Hamrud 4-D var
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULERR
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
      USE YOMGLOBS , ONLY : MAXSENDOBSAD,MAXRECVOBSAD,NSTAGLOBS,
     &            NTYPEOBS ,NOBSRECVAD,NSTARECVAD,NTYPRECVAD,NOBSSENDAD,
     &            NSTASENDAD,NLOCSENDAD,NGLOBKEYAD
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGOBSEQAD

      IMPLICIT LOGICAL(L)


      REAL, INTENT(IN) :: PSLUMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLVMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLTMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLQMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLCLWMP(KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLCCMP (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLSPMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLTSMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLWSMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLSNMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLZ0MP (KPROMBMP)
      REAL, INTENT(IN) :: PSLWLMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLDLMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLDMMP (KPROMBMP)

      REAL, INTENT(OUT) :: PSLU    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLV    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLT    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLQ    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLCC   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLSP   (KPROMB)
      REAL, INTENT(OUT) :: PSLTS   (KPROMB)
      REAL, INTENT(OUT) :: PSLWS   (KPROMB)
      REAL, INTENT(OUT) :: PSLSN   (KPROMB)
      REAL, INTENT(OUT) :: PSLZ0   (KPROMB)
      REAL, INTENT(OUT) :: PSLWL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDM   (KPROMB)

      REAL ZBUFS(MAXSENDOBSAD*(6*NFLEVG+8))
      REAL ZBUFR(MAXRECVOBSAD*(6*NFLEVG+8))

      IBUFLENS = SIZE(ZBUFS)
      IBUFLENR = SIZE(ZBUFR)

      ITS = NTSLOTNO
!    -------------------------------------------------------------------
!*       0.  ZERO OBS EQ.
!            ------------

      PSLU    (:,:) = 0.0
      PSLV    (:,:) = 0.0
      PSLT    (:,:) = 0.0
      PSLQ    (:,:) = 0.0
      PSLSP   (:)   = 0.0
      PSLCLW  (:,:) = 0.0
      PSLCC   (:,:) = 0.0
      PSLTS   (:)   = 0.0
      PSLWS   (:)   = 0.0
      PSLSN   (:)   = 0.0
      PSLZ0   (:)   = 0.0
      PSLWL   (:)   = 0.0
      PSLDL   (:)   = 0.0
      PSLDM   (:)   = 0.0

!    ----------------------------------------------------------------------
!*       1.  EXCHANGE OBS.EQ. WITH OTHER PROCESSORS.
!            ---------------------------------------

      PROCESSOR_LOOP:DO JROC=1,NPROC-1

!*        1.1  SEND

        ISEND = MOD(MYPROC+JROC-1,NPROC)+1
        IF(NOBSSENDAD(ISEND,ITS).GT.0) THEN

!*        1.1.1 PACK SEND BUFFER

          IBP = 0
          IOFF = NSTASENDAD(ISEND,ITS)
          IOFFG = NSTAGLOBS(MYPROC,ITS) ! Offset in global arrays
          DO JOBS = 1,NOBSSENDAD(ISEND,ITS)
            IOBS = NLOCSENDAD(IOFF+JOBS) 
            ITYP = NTYPEOBS(IOFFG+IOBS)

            IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &          ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &          ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &          ITYP.EQ.NPAOB  ) THEN
!            Copy model variables for conventional obs operators
              DO JLEV=1,NFLEVG
                ZBUFS(IBP+0*NFLEVG+JLEV) = PSLUMP  (IOBS,JLEV)
                ZBUFS(IBP+1*NFLEVG+JLEV) = PSLVMP  (IOBS,JLEV)
                ZBUFS(IBP+2*NFLEVG+JLEV) = PSLTMP  (IOBS,JLEV)
                ZBUFS(IBP+3*NFLEVG+JLEV) = PSLQMP  (IOBS,JLEV)
                ZBUFS(IBP+4*NFLEVG+JLEV) = PSLCLWMP(IOBS,JLEV)
                ZBUFS(IBP+5*NFLEVG+JLEV) = PSLCCMP (IOBS,JLEV)
              ENDDO
              IBP = IBP+6*NFLEVG
              ZBUFS(IBP+1) = PSLSPMP(IOBS)
              ZBUFS(IBP+2) = PSLTSMP(IOBS)
              ZBUFS(IBP+3) = PSLWSMP(IOBS)
              ZBUFS(IBP+4) = PSLSNMP(IOBS)
              ZBUFS(IBP+5) = PSLZ0MP(IOBS)
              ZBUFS(IBP+6) = PSLWLMP(IOBS)
              IBP = IBP+6

            ELSEIF (ITYP.EQ.NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
              DO JLEV=1,NFLEVG
                ZBUFS(IBP+0*NFLEVG+JLEV) = PSLTMP  (IOBS,JLEV)
                ZBUFS(IBP+1*NFLEVG+JLEV) = PSLQMP  (IOBS,JLEV)
                ZBUFS(IBP+2*NFLEVG+JLEV) = PSLCLWMP(IOBS,JLEV)
                ZBUFS(IBP+3*NFLEVG+JLEV) = PSLCCMP (IOBS,JLEV)
              ENDDO
              IBP = IBP+4*NFLEVG
              ZBUFS(IBP+1) = PSLUMP (IOBS,NFLEVG)
              ZBUFS(IBP+2) = PSLVMP (IOBS,NFLEVG)
              ZBUFS(IBP+3) = PSLSPMP(IOBS)
              ZBUFS(IBP+4) = PSLTSMP(IOBS)
              ZBUFS(IBP+5) = PSLWSMP(IOBS)
              ZBUFS(IBP+6) = PSLSNMP(IOBS)
              ZBUFS(IBP+7) = PSLZ0MP(IOBS)
              ZBUFS(IBP+8) = PSLWLMP(IOBS)
              IBP = IBP+8

            ELSEIF (ITYP.EQ.NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
              ZBUFS(IBP+1) = PSLUMP (IOBS,NFLEVG)
              ZBUFS(IBP+2) = PSLVMP (IOBS,NFLEVG)
              ZBUFS(IBP+3) = PSLTMP (IOBS,NFLEVG)
              ZBUFS(IBP+4) = PSLQMP (IOBS,NFLEVG)
              ZBUFS(IBP+5) = PSLSPMP(IOBS)
              ZBUFS(IBP+6) = PSLTSMP(IOBS)
              IBP = IBP+6
            ELSE
              CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
            ENDIF
            ZBUFS(IBP+1) = PSLDLMP(IOBS)
            ZBUFS(IBP+2) = PSLDMMP(IOBS)
            IBP = IBP+2
          ENDDO

!*        1.1.2 SEND MESSAGE

          ITAG  = MTAGOBSEQAD
          ILEN  = IBP
          IF (ILEN.GT.IBUFLENS) THEN
            WRITE(NULERR,'(A)') ' MPOBSEQAD: SEND BUFFER TOO SMALL'
            CALL ABOR1(' MPOBSEQAD: SEND BUFFER TOO SMALL')
          ENDIF
          CALL MPE_SEND(ZBUFS,ILEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &                  IERR)
          IF (IERR.LT.0) CALL ABOR1(' MPOBSEQAD: ERROR IN MPE_SEND')
        ENDIF

!*         1.2  RECEIVE

        IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
        IF(NOBSRECVAD(IRECV,ITS).GT.0) THEN

!*         1.2.1 RECEIVE MESSAGE

          ITAG  = MTAGOBSEQAD
          CALL MPE_RECV(ZBUFR,IBUFLENR,MREALT,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' MPOBSEQAD: ERROR IN MPE_RECV')

!*        1.2.2  UNPACK RECEIVE BUFFER

          IBP = 0
          DO JOBS = 1,NOBSRECVAD(IRECV,ITS)
            IOFF = NSTARECVAD(IRECV,ITS)
            IOBS = NGLOBKEYAD(IOFF+JOBS)
            ITYP = NTYPRECVAD(IOFF+JOBS)

            IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &          ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &          ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &          ITYP.EQ.NPAOB  ) THEN
!            Copy model variables for conventional obs operators
              DO JLEV=1,NFLEVG
                PSLU  (IOBS,JLEV) = ZBUFR(IBP+0*NFLEVG+JLEV)
                PSLV  (IOBS,JLEV) = ZBUFR(IBP+1*NFLEVG+JLEV)
                PSLT  (IOBS,JLEV) = ZBUFR(IBP+2*NFLEVG+JLEV)
                PSLQ  (IOBS,JLEV) = ZBUFR(IBP+3*NFLEVG+JLEV)
                PSLCLW(IOBS,JLEV) = ZBUFR(IBP+4*NFLEVG+JLEV)
                PSLCC (IOBS,JLEV) = ZBUFR(IBP+5*NFLEVG+JLEV)
              ENDDO
              IBP = IBP+6*NFLEVG
              PSLSP(IOBS) = ZBUFR(IBP+1)
              PSLTS(IOBS) = ZBUFR(IBP+2)
              PSLWS(IOBS) = ZBUFR(IBP+3)
              PSLSN(IOBS) = ZBUFR(IBP+4)
              PSLZ0(IOBS) = ZBUFR(IBP+5)
              PSLWL(IOBS) = ZBUFR(IBP+6)
              IBP = IBP+6

            ELSEIF (ITYP.EQ.NSATEM) THEN
!            Copy model variables for SATEM/TOVS obs operators
              DO JLEV=1,NFLEVG
                PSLT  (IOBS,JLEV) = ZBUFR(IBP+0*NFLEVG+JLEV)
                PSLQ  (IOBS,JLEV) = ZBUFR(IBP+1*NFLEVG+JLEV)
                PSLCLW(IOBS,JLEV) = ZBUFR(IBP+2*NFLEVG+JLEV)
                PSLCC (IOBS,JLEV) = ZBUFR(IBP+3*NFLEVG+JLEV)
              ENDDO
              IBP = IBP+4*NFLEVG
              PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
              PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
              PSLSP(IOBS)        = ZBUFR(IBP+3)
              PSLTS(IOBS)        = ZBUFR(IBP+4)
              PSLWS(IOBS)        = ZBUFR(IBP+5)
              PSLSN(IOBS)        = ZBUFR(IBP+6)
              PSLZ0(IOBS)        = ZBUFR(IBP+7)
              PSLWL(IOBS)        = ZBUFR(IBP+8)
              IBP = IBP+8

            ELSEIF (ITYP.EQ.NSCATT) THEN
!            Copy model variables for Scatterometer obs operators
              PSLU (IOBS,NFLEVG) = ZBUFR(IBP+1)
              PSLV (IOBS,NFLEVG) = ZBUFR(IBP+2)
              PSLT (IOBS,NFLEVG) = ZBUFR(IBP+3)
              PSLQ (IOBS,NFLEVG) = ZBUFR(IBP+4)
              PSLSP(IOBS)        = ZBUFR(IBP+5)
              PSLTS(IOBS)        = ZBUFR(IBP+6)
              IBP = IBP+6
            ELSE
              WRITE(NULERR,'(A,3I8)') ' MPOBSEQAD:UNKNOWN OBS TYPE',
     &                                JOBS,IOBS,ITYP
              CALL ABOR1('MPOBSEQAD:UNKNOWN OBS TYPE')
            ENDIF
            PSLDL(IOBS) = ZBUFR(IBP+1)
            PSLDM(IOBS) = ZBUFR(IBP+2)
            IBP = IBP+2

          ENDDO
          IF (IBP.NE.ILREC) THEN
            WRITE(NULERR,'(A,2I10)') ' MPOBSEQAD: IBP .NE.ILREC ',
     &                               IBP,ILREC
            CALL ABOR1('MPOBSEQAD:IBP .NE.ILREC')
          ENDIF
        ENDIF
      ENDDO PROCESSOR_LOOP

!    ------------------------------------------------------------------
!*       2.  COPY YOUR OWN OBS.EQ. TO RECIEVE ARRAYS
!            ---------------------------------------

      IOFFS = NSTASENDAD(MYPROC,ITS)
      IOFFR = NSTARECVAD(MYPROC,ITS)
      DO JOBS=1,NOBSSENDAD(MYPROC,ITS)
        IOBSL = NGLOBKEYAD(IOFFR+JOBS)
        IOBS  = NLOCSENDAD(IOFFS+JOBS)
        DO JLEV=1,NFLEVG
          PSLU  (IOBSL,JLEV) = PSLUMP  (IOBS,JLEV) 
          PSLV  (IOBSL,JLEV) = PSLVMP  (IOBS,JLEV) 
          PSLT  (IOBSL,JLEV) = PSLTMP  (IOBS,JLEV) 
          PSLQ  (IOBSL,JLEV) = PSLQMP  (IOBS,JLEV) 
          PSLCLW(IOBSL,JLEV) = PSLCLWMP(IOBS,JLEV) 
          PSLCC (IOBSL,JLEV) = PSLCCMP (IOBS,JLEV) 
        ENDDO
        PSLSP(IOBSL) = PSLSPMP(IOBS)
        PSLTS(IOBSL) = PSLTSMP(IOBS)
        PSLWS(IOBSL) = PSLWSMP(IOBS)
        PSLSN(IOBSL) = PSLSNMP(IOBS)
        PSLZ0(IOBSL) = PSLZ0MP(IOBS)
        PSLWL(IOBSL) = PSLWLMP(IOBS)
      ENDDO

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE MPOBSEQAD




