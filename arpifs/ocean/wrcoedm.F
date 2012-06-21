      SUBROUTINE WRCOEDM

!**** * WRCOEDM  * - ROUTINE TO WRITE THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        WRITES YOMGCO ON DISK (distributed memory version)

!**   INTERFACE.
!     ----------
!        *CALL* *WRCOE*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!        Depends on NOACOMM

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CHRISTINE DREVETON

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-05-25 (D'APRES WRFU)
!        MODIFIED : 92-06-15 (reset to zero)
!                   92-10-12 by M. Deque (signal for coupling)
!                   93-12-01 modified by L. Terray (compatibility with C90)
!                   95-02-14 T. Stockdale (scaling of fields, u/f write)
!                   95-10-11 T. Stockdale (proper unit numbers for pipes)
!                   96-02-22 T. Stockdale (dimension of write statement, for SL)
!                   96-03-20 G. Mozdzynski(support distributed memory)
!                   98-07-20 T. Stockdale (merge of wrcoesm and wrcoedm)
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NCMAFL   ,NULCO    ,NULOUT
      USE YOMCOU   , ONLY : NCULF
      USE YOMMCC   , ONLY : LMCC04   ,NOACOMM
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NSTAGP   ,NGPTOTG  ,NLOENG
      USE YOMCT0   , ONLY : NFRCO    ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      PARAMETER(JPNCHP=6)
      CHARACTER*12 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
      REAL ZHEAT (NDLON*(NDGL+2))
      REAL ZFCHAS(NDLON*(NDGL+2))
      REAL ZFRSOS(NDLON*(NDGL+2))
      REAL ZSTRSU(NDLON*(NDGL+2))
      REAL ZSTRSV(NDLON*(NDGL+2))
      REAL ZFHUMS(NDLON*(NDGL+2))
      REAL ZREAL(NDGL*NDLON)
      REAL ZFACT
      INTEGER ICSTEP

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------
!   WRCOE is called from end of CNT4, so different timekeeping

      write(nulout,*) 'Entered WRCOE'
      write(nulout,*) 'ngptotg ',ngptotg
      write(nulout,*) 'ndgl ',ndgl
      write(nulout,*) 'nloeng(1) ',nloeng(1)
      write(nulout,*) 'nloeng(ndgl) ',nloeng(ndgl)
      write(nulout,*) 'nstagp(1) ',nstagp(1)
      write(nulout,*) 'nstagp(ndgl) ',nstagp(ndgl)

      ISTEP=NSTEP
      IF(ISTEP.LE.0) THEN
         WRITE(NULOUT,*) 'ERROR: WRCOE CALLED AT WRONG TIMESTEP'
         WRITE(NULOUT,*) 'NSTEP IS ',NSTEP
         RETURN
      ENDIF


!*       1.2   OPEN FILES

      ISND=1
      ILEVEL=0

      IF(LMESSP) THEN
        IPARAM=1
        CALL OSNDGPF(FCHAS(1,1),IPARAM,ILEVEL,ISND)
        IF( MYPROC.EQ.ISND )THEN
          CALL ORCVGPF(ZFCHAS,FCHAS(1,1),IPARAM,ILEVEL)
        ENDIF
        IPARAM=2
        CALL OSNDGPF(FRSOS(1,1),IPARAM,ILEVEL,ISND)
        IF( MYPROC.EQ.ISND )THEN
          CALL ORCVGPF(ZFRSOS,FRSOS(1,1),IPARAM,ILEVEL)
        ENDIF
        IPARAM=3
        CALL OSNDGPF(STRSU,IPARAM,ILEVEL,ISND)
        IF( MYPROC.EQ.ISND )THEN
          CALL ORCVGPF(ZSTRSU,STRSU,IPARAM,ILEVEL)
        ENDIF
        IPARAM=4
        CALL OSNDGPF(STRSV,IPARAM,ILEVEL,ISND)
        IF( MYPROC.EQ.ISND )THEN
          CALL ORCVGPF(ZSTRSV,STRSV,IPARAM,ILEVEL)
        ENDIF
        IPARAM=5
        CALL OSNDGPF(FHUMS(1,1),IPARAM,ILEVEL,ISND)
        IF( MYPROC.EQ.ISND )THEN
          CALL ORCVGPF(ZFHUMS,FHUMS(1,1),IPARAM,ILEVEL)
        ENDIF
      ELSE
        IND=0
        DO JGL=1,NDGL
          DO JL=1,NLOENG(JGL)
            ZFCHAS(IND+JL)=FCHAS(JL+NSTAGP(JGL),1)
            ZFRSOS(IND+JL)=FRSOS(JL+NSTAGP(JGL),1)
            ZSTRSU(IND+JL)=STRSU(JL+NSTAGP(JGL))
            ZSTRSV(IND+JL)=STRSV(JL+NSTAGP(JGL))
            ZFHUMS(IND+JL)=FHUMS(JL+NSTAGP(JGL),1)
          ENDDO
          IND=IND+NLOENG(JGL)
        ENDDO
      ENDIF

      write(nulout,*) 'data transferred ok'
      call flush(nulout)

      IF( MYPROC.EQ.ISND )THEN
        write(nulout,*) 'ZFCHAS(1)   ',ZFCHAS(1)
        write(nulout,*) 'ZFCHAS(end) ',ZFCHAS(NGPTOTG)
        call flush(nulout)

        ZFACT=1./(NFRCO*TSTEP)
        DO JL=1,NGPTOTG
          ZHEAT(JL) =(ZFCHAS(JL)+ZFRSOS(JL))*ZFACT
          ZFRSOS(JL)=ZFRSOS(JL)*ZFACT
          ZSTRSU(JL)=ZSTRSU(JL)*ZFACT
          ZSTRSV(JL)=ZSTRSV(JL)*ZFACT
          ZFHUMS(JL)=ZFHUMS(JL)*ZFACT
        ENDDO

        write(nulout,*) 'data arrays set up ok'
        call flush(nulout)

!     ------------------------------------------------------------------

!*       2.   WRITE OUT SURFACE FLUXES
!             ------------------------


        ZREAL(:)=0.0

        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          OPEN(UNIT=NULCO,FILE='flxatmos',FORM='UNFORMATTED',
     *         POSITION='REWIND')
        ENDIF

        DO JL=1,NGPTOTG
          ZREAL(JL)=ZHEAT(JL)
        ENDDO
        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          WRITE(NULCO) 'QNET_ATM'
          WRITE(NULCO) ZREAL
        ELSEIF(NOACOMM.EQ.3) THEN
          CALL SVIPC_WRITE(NCULF(3),ZREAL,NDLON*NDGL*NREALEN,IRET)
        ENDIF

        DO JL=1,NGPTOTG
          ZREAL(JL)=ZFRSOS(JL)
        ENDDO
        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          WRITE(NULCO) 'QSOL_ATM'
          WRITE(NULCO) ZREAL
        ELSEIF(NOACOMM.EQ.3) THEN
          CALL SVIPC_WRITE(NCULF(4),ZREAL,NDLON*NDGL*NREALEN,IRET)
        ENDIF

        DO JL=1,NGPTOTG
          ZREAL(JL)=ZSTRSU(JL)
        ENDDO
        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          WRITE(NULCO) 'TAUX_ATM'
          WRITE(NULCO) ZREAL
        ELSEIF(NOACOMM.EQ.3) THEN
          CALL SVIPC_WRITE(NCULF(5),ZREAL,NDLON*NDGL*NREALEN,IRET)
        ENDIF

        DO JL=1,NGPTOTG
          ZREAL(JL)=ZSTRSV(JL)
        ENDDO
        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          WRITE(NULCO) 'TAUY_ATM'
          WRITE(NULCO) ZREAL
        ELSEIF(NOACOMM.EQ.3) THEN
          CALL SVIPC_WRITE(NCULF(6),ZREAL,NDLON*NDGL*NREALEN,IRET)
        ENDIF

        DO JL=1,NGPTOTG
          ZREAL(JL)=ZFHUMS(JL)
        ENDDO
        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          WRITE(NULCO) 'PMEV_ATM'
          WRITE(NULCO) ZREAL
        ELSEIF(NOACOMM.EQ.3) THEN
          CALL SVIPC_WRITE(NCULF(7),ZREAL,NDLON*NDGL*NREALEN,IRET)
        ENDIF

        IF((NOACOMM.EQ.1).OR.(NOACOMM.EQ.2)) THEN
          CLOSE(NULCO)
          write(nulout,*) 'flxatmos written'
        ENDIF

        WRITE(NULOUT,*) 'SURFACE FLUXES WRITTEN TO COUPLING FILES'

        IF(NOACOMM.EQ.1) THEN
          WRITE(NCMAFL(5),*) ISTEP
          CALL FLUSH(NCMAFL(5))
          WRITE(NCMAFL(6),*) ISTEP
          CALL FLUSH(NCMAFL(6))
          WRITE(NCMAFL(7),*) ISTEP
          CALL FLUSH(NCMAFL(7))
          WRITE(NCMAFL(8),*) ISTEP
          CALL FLUSH(NCMAFL(8))
          WRITE(NCMAFL(9),*) ISTEP
          CALL FLUSH(NCMAFL(9))
          WRITE(NULOUT,*) 'OASIS SIGNALLED VIA PIPES'
        ELSEIF(NOACOMM.EQ.2) THEN
          CALL PBWRITE(NCULF(3),ISTEP,NINTLEN,IRET)
          CALL PBFLUSH(NCULF(3))
          CALL PBWRITE(NCULF(4),ISTEP,NINTLEN,IRET)
          CALL PBFLUSH(NCULF(4))
          CALL PBWRITE(NCULF(5),ISTEP,NINTLEN,IRET)
          CALL PBFLUSH(NCULF(5))
          CALL PBWRITE(NCULF(6),ISTEP,NINTLEN,IRET)
          CALL PBFLUSH(NCULF(6))
          CALL PBWRITE(NCULF(7),ISTEP,NINTLEN,IRET)
          CALL PBFLUSH(NCULF(7))
          WRITE(NULOUT,*) 'OASIS SIGNALLED VIA PIPES'
          write(nulout,*) 'PBWRITE in wrcoe: iret was ',iret
        ENDIF


!     ------------------------------------------------------------------

!*       3.    WAIT UNTIL SST FIELDS READY 
!              ---------------------------
!  (Needs modifiying for last timestep of serial runs)

        IF(NOACOMM.EQ.1) THEN
          CALL FLUSH(NULOUT)
          READ(NCMAFL(3),*) ICSTEP
          READ(NCMAFL(4),*) ICSTEP
        ELSEIF(NOACOMM.EQ.2) THEN
          CALL FLUSH(NULOUT)
          CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
          CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
        ELSEIF(NOACOMM.EQ.3) THEN
!   Nothing to do - continue execution
        ENDIF

        IF(NOACOMM.NE.3) THEN
          WRITE(NULOUT,*) 'OASIS REPLIED THAT NEW SST FIELD IS READY'
          WRITE(NULOUT,*) 'OASIS ITERATION NUMBER ',ICSTEP
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       4.    RESET TO ZERO
!              -------------

!  At the next joint cycle, we should create a single SUGCO0
      IF(LMESSP) THEN
        CALL SUGCO0DM
      ELSE
        CALL SUGCO0SM
      ENDIF
      write(nulout,*) 'leaving routine wrcoe'
      call flush(nulout)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOEDM
