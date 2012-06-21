      SUBROUTINE WRCOESM

!**** * WRCOESM  * - ROUTINE TO WRITE THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        WRITES YOMGCO ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRCOESM*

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
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMCT0   , ONLY : NFRCO    ,LMESSP
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      PARAMETER(JPNCHP=6)
      CHARACTER*12 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
      REAL ZHEAT(NDLON*(NDGL+2))
      REAL ZFACT
      INTEGER IDATEF(11)
!          SORRY DOCTOR : THE NEXT LINE INVOLVES A CRAY FUNCTION
      INTEGER IFLAG,GETPID

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      ISTEP=MAX(0,NSTEP+1)


!*       1.2   OPEN FILES

      DO JLAT=1,NDGL
        DO JLON=1,NDLON
          ZHEAT(NSTAGP(JLAT)+JLON)=FCHAS(NSTAGP(JLAT)+JLON,1)+
     &                             FRSOS(NSTAGP(JLAT)+JLON,1)
        ENDDO
      ENDDO

      ZFACT=1./(NFRCO*TSTEP)
      DO JLAT=1,NDGL
        DO JLON=1,NDLON
          ZHEAT(NSTAGP(JLAT)+JLON)=ZHEAT(NSTAGP(JLAT)+JLON)*ZFACT
          FRSOS(NSTAGP(JLAT)+JLON,1)=FRSOS(NSTAGP(JLAT)+JLON,1)*ZFACT
          STRSU(NSTAGP(JLAT)+JLON)=STRSU(NSTAGP(JLAT)+JLON)*ZFACT
          STRSV(NSTAGP(JLAT)+JLON)=STRSV(NSTAGP(JLAT)+JLON)*ZFACT
          FHUMS(NSTAGP(JLAT)+JLON,1)=FHUMS(NSTAGP(JLAT)+JLON,1)*ZFACT
        ENDDO
      ENDDO

      OPEN(UNIT=NULCO,FILE='fluxatmos',FORM='UNFORMATTED',
     &     POSITION='REWIND')
      WRITE(NULCO)   ZHEAT,
     &         ((FRSOS(NSTAGP(JLAT)+JLON,1),JLON=1,NDLON),JLAT=1,NDGL),
     &         ((STRSU(NSTAGP(JLAT)+JLON)  ,JLON=1,NDLON),JLAT=1,NDGL),
     &         ((STRSV(NSTAGP(JLAT)+JLON)  ,JLON=1,NDLON),JLAT=1,NDGL),
     &         ((FHUMS(NSTAGP(JLAT)+JLON,1),JLON=1,NDLON),JLAT=1,NDGL)
      CLOSE(NULCO)

      IF (LMCC04.AND.ISTEP.GT.0)THEN
        NPIAT=GETPID()
        WRITE(NCMAFL(1))NPIAT
        READ(NCMAFL(2))IFLAG
        WRITE(0,*) 'Signal received from coupler pid = ',IFLAG
        WRITE(0,*) ' If pid not equal to ',NPICP,' PROBLEM!!!'
      ENDIF

!     ------------------------------------------------------------------

!*       5.    RESET TO ZERO
!              -------------

      CALL SUGCO0SM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOESM
