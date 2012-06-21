      SUBROUTINE WRCFUPP

!**** * WRCFUPP  * - ROUTINE TO WRITE SPECIFIC FILE FOR CUMULATED FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMGFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRCFUPP*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAITOU
!         FANDAR    (SEE MANIPULATION DE FICHIER ARPEGE)
!         FAIENC
!         FAIRME
!         ETC.
!         WRFUSM

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        PHILIPPE COURTIER

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-05-23
!        FICHIERS ARPEGE (O. CLARY D'APRES WRTRA ET CPREP2) : 09/91
!        DIMENSION DE ZREAL: O.CLARY 06/92
!        97-02-28 : JPh. Piedelievre (Distributed Memory)
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR1
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,LMESSP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : CNMCA    ,LINC
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLCAR1*5,CLCAR2*4
      INTEGER IDATEF(11)

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      IOPROC=1

      WRITE(NULOUT,*) ' START  WRCFUPP'

!*       1.2   OPEN FILES
      IF (MYPROC.EQ.IOPROC.OR..NOT.LMESSP) THEN
        CLCAR1 = 'ICMFL'
        CLCAR2 = CNMEXP(1:4)
        IF (NSTEP.LT.0) THEN
          WRITE(CLFNSH,'(A5,A4,I5.4)') CLCAR1,CLCAR2,NSTEP
        ELSE
          IF (LINC) THEN
            IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC=NSTEP
          ENDIF
          WRITE(CLFNSH,'(A5,A4,''+'',I4.4)') CLCAR1,CLCAR2,IINC
        ENDIF
!   VALEUR MIN DE INBARP COMME DANS CPREP2
        INBARP = 1
        INIMES = 1
        INBARI = 0
        CALL FAITOU(IREP,NULUSR1,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     &   INIMES,INBARP,INBARI,CNMCA)

        CALL LFIMST(IREP,NULUSR1,.FALSE.)

!*       1.3   DECIDE ON SUITABLE TIME UNIT.
        ISEC=NINT(REAL(NSTEP)*TSTEP)

!    YEAR
        IDATEF(1) = NINDAT / 10000
!    MONTH
        IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!    DAY IN THE MONTH
        IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
        IDATEF(4) = NSSSSS / 3600
!    MINUTE IN THE HOUR  (0)
        IDATEF(5) = 0

        ISEC=ISEC/3600
        IF (ISEC.LE.0) THEN
!  ANALYSE INITIALISEE
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 1
        ELSE
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
          IF (ISEC.LT.65000) THEN
            IDATEF(6) = 1
            IDATEF(7) = ISEC
          ELSE
            IDATEF(6) = 2
            IDATEF(7) = ISEC/24
          ENDIF
          IDATEF(8) = 0
          IDATEF(9) = 10
        ENDIF
        IF (NCONF.EQ.701) THEN
!  ANALYSE NON INITIALISEE
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 0
        ENDIF

!   D'APRES DOC GRIB, TABLE 5 (ECMWF), IDATEF(10)=N POUR FICHIER DE
!   MOYENNE OU CUMUL DE N PREVISIONS OU ANALYSES (AVEC IDATEF(9)=113 OU 114)
!   CE QUI EST ICI ADAPTE POUR FLUX PHYSIQUES CUMULES TOUS LES PAS DE TEMPS:
!   N EST LE NOMBRE DE PAS DE TEMPS DU CUMUL

        IDATEF(10) = NSTEP
        IDATEF(11) = 0
        CALL FANDAR(IREP,NULUSR1,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES
        CALL FAUTIF(IREP,NULUSR1,'ARP')
      ENDIF

!        ---------------------------------------------------------------

!*       2.0   WRITE GRID POINT FIELDS ON *FA* FILE :
!              -------------------------------------

      IF (LMESSP) THEN
        CALL WRFUDM(NULUSR1)
      ELSE
        CALL WRFUSM(NULUSR1)
      ENDIF
!        ----------------------------------------------------------------

!*       3.    CLOSE FDB, SAVE FILES ETC.
!              --------------------------

      IF (MYPROC.EQ.IOPROC.OR..NOT.LMESSP) THEN
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,NULUSR1,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,NULUSR1,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCFUPP
