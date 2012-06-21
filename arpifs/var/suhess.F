      SUBROUTINE SUHESS(KMUPD,KVADIM,KMTRA,PVATRA,KTBMIN,LDMEMO,LDWARM)

!***  *SUHESS* initialize the Hessian estimate for warm M1QN3 restart.

!**   Purpose. 
!     --------
!        Reread the M1QN3 work arrays saved in a previous minimization
!        by SAVMINI. M1QN3 will use the diagonal estimate of the Hessian
!        as a preconditioner. See also SAVMINI, MUPDTS and YSTBL.

!**   Interface.    CALL SUHESS(...)
!     ----------

!     Explicit arguments :
!     --------------------
!        In : KMUPD = number of updates
!        In : KVADIM = dimension of control variable
!        In : KMTRA = dimension of workspace
!        Out : PVATRA(KMTRA) = Hessian diag. estimate in KVADIM first values
!        Out : KTBMIN(5) = Help array for warm restart in m1qn3

!     Method. See M1QN3 documentation (J.C Gilbert and C. Lemarechal, INRIA)
!     -------

!     Author.
!     -------
!        F. Bouttier *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-12-22
!        Modified 96-10-15 by F.Rabier  : read tbmin in suhess
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,LCRAYPVP
      USE YOMLUN   , ONLY : NULUSR3  ,NULERR
      USE YOMIOMI  , ONLY : CFVATRA  ,NFVATRA  ,NBLIODK
      USE YOMIOS   , ONLY : LTRACEIO
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG  ,NCOMBFLEN
      USE YOMMSC   , ONLY : NREALEN
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGGETV

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KMUPD,KVADIM,KMTRA
      INTEGER, INTENT(OUT) :: KTBMIN(5)
      REAL, INTENT(OUT) :: PVATRA(KMTRA)
      REAL ZBUF(NBLIODK)
!     ------------------------------------------------------------------

!*        1.  OPEN MIO-WORK FILE.
!         ----------------------------

!         Open MIO file

      IF(.NOT.LDMEMO) THEN
        IMAXRECS=KMUPD+1
        IUSERS=1
        LLINDEX=.TRUE.
        CALL MIOOPEN(CFVATRA,NFVATRA,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,LLINDEX)
      ENDIF

      IF(LDWARM) THEN
        IF(LCRAYPVP) THEN
!     ------------------------------------------------------------------

!*       2.  GET THE MIO-REFERENCE TABLE AND DIAG HESSIAN.
!        -------------------------------------------------

 
          REWIND(NULUSR3)
          READ (NULUSR3) KTBMIN

          IMAXRECS=KMUPD+1
          IREC=KMUPD+1
          IBUFS=1
          CALL MIOBUFR(NFVATRA,IBUFS,ZBUF,ZBUF,NBLIODK)
          CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)
          IBUF=0
          CALL MIOREAD(NFVATRA,IREC,NBLIODK,IBUF,'WAIT')
!     Transfer into work array
          PVATRA(:)=0.
          PVATRA(1:KVADIM)=ZBUF(1:KVADIM)
          IDUMMY=MIODONE(NFVATRA,IREC)
        ELSE
!     ------------------------------------------------------------------

!*       3.  GET THE REFERENCE TABLE AND DIAG HESSIAN (no MIO).
!        ------------------------------------------------------


!*       3.1   OPEN FILE
!              ---------
          IOMASTER = MIN(1,NPROC)
          IDIM = KVADIM*(2*KMUPD+1)+5
          IDIMR = IDIM*NREALEN
          IF (IDIM.GT.KMTRA) THEN
            WRITE(NULERR,'(A,2I10)')'SUHESS:IDIM.GT.KMTRA',IDIM,KMTRA
            CALL ABOR1('SUHESS:IDIM.GT.KMTRA')
          ENDIF
          PVATRA(:) = 0.

          IF(MYPROC.EQ.IOMASTER) THEN
            IRET = 0
            CALL PBOPEN(IVATR,CFVATRA,'R',IRET)
            IF(IRET.NE.0) THEN
              WRITE(NULERR,'('' >> Sub SUHESS:
     &         PBOPEN FAILED on '',A)') CFVATRA
              WRITE(NULERR,'(''              IRET='',I10)') IRET
              CALL ABOR1('SUHESS: PBOPEN FAILED')
            ENDIF


!*       3.2   READ Hessian information 
!              ------------------------

            CALL PBREAD2(IVATR,PVATRA,IDIMR,IRET)
            IF(IRET.LT.0) THEN
              WRITE(NULERR,'('' >> Sub SUHESS:
     &         PBREAD2 FAILED on '',A20)') CFVATRA
              WRITE(NULERR,'(''              IRET='',I10)') IRET
              CALL ABOR1('SUHESS: PBREAD2 FAILED')
            ELSEIF(IRET.NE.IDIMR) THEN
              WRITE(NULERR,'('' >> Sub SUHESS:
     &         PBREAD2 inconsistent on '',A20)') CFVATRA
              WRITE(NULERR,'('' nb of bytes read in='',I10)') IRET
              WRITE(NULERR,'('' nb of bytes asked ='',I10)') IDIMR
              CALL ABOR1('SUHESS: PBREAD2 FAILED')
            ENDIF
          ENDIF


!*       3.3   MESSAGE PASSING FOR Hessian information
!              ----------------------------------------
          IF (NPROC.GT.1) THEN
            ITAG1 = MTAGGETV
            INUMCOM = (IDIM-1)/NCOMBFLEN+1
            DO JCOM=1,INUMCOM
              IST = (JCOM-1)*NCOMBFLEN+1
              IEND = MIN(IST+NCOMBFLEN-1,IDIM)
              ILEN = IEND-IST+1
              IF (MYPROC.EQ.IOMASTER) THEN

                DO JROC=1,NPROC-1
                  IROC = MYSENDG(JROC)
                  CALL MPE_SEND(PVATRA(IST:IEND),ILEN,MREALT,
     &             NPRCIDS(IROC),ITAG1,0,0,0,IERR)
                  IF (IERR.LT.0) CALL ABOR1(' SUHESS: ERROR IN 
     &             MPE_SEND')
                ENDDO
              ELSE
                CALL MPE_RECV(PVATRA(IST:IEND),ILEN,MREALT,
     &           NPRCIDS(IOMASTER),ITAG1,0,0,0,IMSGLEN,
     &           ISENDR,ITAGR,IERR)
                IF (IERR.LT.0) THEN
                  CALL ABOR1(' SUHESS : ERROR IN MPE_RECV')
                ENDIF
                IF (IMSGLEN.NE.ILEN) THEN
                  WRITE(NULERR,'(A,2I10)')'SUHESS :IMSGLEN.NE.ILEN ',
     &             IMSGLEN,ILEN
                  CALL ABOR1(' SUHESS : '//
     &           ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
                ENDIF
              ENDIF
              CALL MPE_BARRIER(IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' SUHESS: ERROR IN MPE_BARRIER')
              ENDIF
            ENDDO
          ENDIF

          DO J=1,5
            KTBMIN(J) = NINT(PVATRA(KVADIM*(2*KMUPD+1)+J))
            PVATRA(KVADIM*(2*KMUPD+1)+J) = 0.
          ENDDO


!*       3.4   CLOSE FILE
!              ---------
          IF(MYPROC.EQ.IOMASTER) THEN
            IRET = 0
            CALL PBCLOSE(IVATR,IRET)
            IF(IRET.NE.0) THEN
              WRITE(NULERR,'('' >> Sub SUHESS:
     &         PBCLOSE FAILED on '',A20)') CFVATRA
              WRITE(NULERR,'(''              IRET='',I10)') IRET
              CALL ABOR1('SUHESS: PBCLOSE FAILED')
            ENDIF
          ENDIF

        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SUHESS
