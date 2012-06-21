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
!        Writes in ascii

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
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NCMAFL   ,NULCO
      USE YOMCOU   , ONLY : NPIAT    ,NPICP
      USE YOMMCC   , ONLY : LMCC04
      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT0   , ONLY : NFRCO
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NSTAGP   ,NGPTOTG
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      PARAMETER(JPNCHP=6)
      CHARACTER*12 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
      REAL ZHEAT (NGPTOTG)
      REAL ZFCHAS(NGPTOTG)
      REAL ZFRSOS(NGPTOTG)
      REAL ZSTRSU(NGPTOTG)
      REAL ZSTRSV(NGPTOTG)
      REAL ZFHUMS(NGPTOTG)
      REAL ZFACT
      INTEGER IDATEF(11)
!          SORRY DOCTOR : THE NEXT LINE INVOLVES A CRAY FUNCTION
      INTEGER IFLAG,GETPID

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      ISTEP=MAX(0,NSTEP+1)


!*       1.2   OPEN FILES

      ISND=1
      ILEVEL=0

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

      IF( MYPROC.EQ.ISND )THEN

        DO JLAT=1,NDGL
          DO JLON=1,NDLON
            ZHEAT(NSTAGP(JLAT)+JLON)=ZFCHAS(NSTAGP(JLAT)+JLON)+
     &                               ZFRSOS(NSTAGP(JLAT)+JLON)
          ENDDO
        ENDDO

        ZFACT=1./(NFRCO*TSTEP)
        DO JLAT=1,NDGL
          DO JLON=1,NDLON
            ZHEAT (NSTAGP(JLAT)+JLON)= ZHEAT(NSTAGP(JLAT)+JLON)*ZFACT
            ZFRSOS(NSTAGP(JLAT)+JLON)=ZFRSOS(NSTAGP(JLAT)+JLON)*ZFACT
            ZSTRSU(NSTAGP(JLAT)+JLON)=ZSTRSU(NSTAGP(JLAT)+JLON)*ZFACT
            ZSTRSV(NSTAGP(JLAT)+JLON)=ZSTRSV(NSTAGP(JLAT)+JLON)*ZFACT
            ZFHUMS(NSTAGP(JLAT)+JLON)=ZFHUMS(NSTAGP(JLAT)+JLON)*ZFACT
          ENDDO
        ENDDO
  
        OPEN(UNIT=NULCO,FILE='fluxatmos',FORM='UNFORMATTED',
     &       POSITION='REWIND')
        WRITE(NULCO)   ZHEAT,
     &           ((ZFRSOS(NSTAGP(JLAT)+JLON),JLON=1,NDLON),JLAT=1,NDGL),
     &           ((ZSTRSU(NSTAGP(JLAT)+JLON),JLON=1,NDLON),JLAT=1,NDGL),
     &           ((ZSTRSV(NSTAGP(JLAT)+JLON),JLON=1,NDLON),JLAT=1,NDGL),
     &           ((ZFHUMS(NSTAGP(JLAT)+JLON),JLON=1,NDLON),JLAT=1,NDGL)
        CLOSE(NULCO)

        IF (LMCC04.AND.ISTEP.GT.0)THEN
          NPIAT=GETPID()
          WRITE(NCMAFL(1))NPIAT
          READ(NCMAFL(2))IFLAG
          WRITE(0,*) 'Signal received from coupler pid = ',IFLAG
          WRITE(0,*) ' If pid not equal to ',NPICP,' PROBLEM!!!'
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       5.    RESET TO ZERO
!              -------------

      CALL SUGCO0SM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOEDM
