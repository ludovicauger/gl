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
!        Unformatted i/o plus pipes for signals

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

      USE YOMLUN   , ONLY : NCMAFL   ,NULCO    ,NULOUT
      USE YOMCOU   , ONLY : NCULF
      USE YOMMCC   , ONLY : LMCC04   ,NOACOMM
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ   ,NLOEN
      USE YOMCT0   , ONLY : NFRCO    ,LMESSP
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      PARAMETER(JPNCHP=6)
      CHARACTER*12 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
      REAL ZHEAT(NBDYSZ)
      REAL ZREAL(NDGL*NDLON)
      REAL ZFACT
      INTEGER ICSTEP

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------
!   WRCOESM is now called from end of CNT4, so different timekeeping


      write(nulout,*) 'Entered WRCOESM'
      write(nulout,*) 'WARNING: This routine is now obsolete'
      write(nulout,*) 'Use WRCOEDM instead'

      ISTEP=NSTEP
      IF(ISTEP.LE.0) THEN
         WRITE(NULOUT,*) 'ERROR: WRCOE CALLED AT WRONG TIMESTEP'
         WRITE(NULOUT,*) 'NSTEP IS ',NSTEP
         RETURN
      ENDIF


!*       1.2   PREPARE DATA ARRAYS

      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
          ZHEAT(NSTAGP(JLAT)+JLON)=FCHAS(NSTAGP(JLAT)+JLON,1)+
     &                             FRSOS(NSTAGP(JLAT)+JLON,1)
        ENDDO
      ENDDO

      ZFACT=1./(NFRCO*TSTEP)
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
          ZHEAT(NSTAGP(JLAT)+JLON)=ZHEAT(NSTAGP(JLAT)+JLON)*ZFACT
          FRSOS(NSTAGP(JLAT)+JLON,1)=FRSOS(NSTAGP(JLAT)+JLON,1)*ZFACT
          STRSU(NSTAGP(JLAT)+JLON)=STRSU(NSTAGP(JLAT)+JLON)*ZFACT
          STRSV(NSTAGP(JLAT)+JLON)=STRSV(NSTAGP(JLAT)+JLON)*ZFACT
          FHUMS(NSTAGP(JLAT)+JLON,1)=FHUMS(NSTAGP(JLAT)+JLON,1)*ZFACT
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!*       2.   WRITE OUT SURFACE FLUXES
!             ------------------------


      ZREAL(:)=0.0
      OPEN(UNIT=NULCO,FILE='flxatmos',FORM='UNFORMATTED',
     *     POSITION='REWIND')

      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
           INDEX=INDEX+1
           ZREAL(INDEX)=ZHEAT(NSTAGP(JLAT)+JLON)
        ENDDO
      ENDDO
      WRITE(NULCO) 'QNET_ATM'
      WRITE(NULCO) ZREAL

      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
           INDEX=INDEX+1
           ZREAL(INDEX)=FRSOS(NSTAGP(JLAT)+JLON,1)
        ENDDO
      ENDDO
      WRITE(NULCO) 'QSOL_ATM'
      WRITE(NULCO) ZREAL

      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
           INDEX=INDEX+1
           ZREAL(INDEX)=STRSU(NSTAGP(JLAT)+JLON)
        ENDDO
      ENDDO
      WRITE(NULCO) 'TAUX_ATM'
      WRITE(NULCO) ZREAL

      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
           INDEX=INDEX+1
           ZREAL(INDEX)=STRSV(NSTAGP(JLAT)+JLON)
        ENDDO
      ENDDO
      WRITE(NULCO) 'TAUY_ATM'
      WRITE(NULCO) ZREAL

      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
           INDEX=INDEX+1
           ZREAL(INDEX)=FHUMS(NSTAGP(JLAT)+JLON,1)
        ENDDO
      ENDDO
      WRITE(NULCO) 'PMEV_ATM'
      WRITE(NULCO) ZREAL

      CLOSE(NULCO)

      write(nulout,*) 'flxatmos written'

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
        write(nulout,*) 'PBWRITE: iret was ',iret
      ENDIF

      WRITE(NULOUT,*) 'SURFACE FLUXES WRITTEN TO COUPLING FILES'
      WRITE(NULOUT,*) 'OASIS SIGNALLED VIA PIPES'
      CALL FLUSH(NULOUT)


!     ------------------------------------------------------------------

!*       3.    WAIT UNTIL SST FIELDS READY
!              ---------------------------
!  (Needs modifiying for last timestep of serial runs)

      IF(NOACOMM.EQ.1) THEN
        READ(NCMAFL(3),*) ICSTEP
        READ(NCMAFL(4),*) ICSTEP
      ELSEIF(NOACOMM.EQ.2) THEN
        write(nulout,*) 'reading c pipes for OASIS message'
        CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
        CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
        write(nulout,*) 'iret was ',iret
      ENDIF

      WRITE(NULOUT,*) 'OASIS REPLIED THAT NEW SST FIELD IS READY'
      WRITE(NULOUT,*) 'OASIS ITERATION NUMBER ',ICSTEP

!     ------------------------------------------------------------------

!*       4.    RESET TO ZERO
!              -------------

      CALL SUGCO0SM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOESM
