      SUBROUTINE NEWFA(KNBARP,CDNMCA,KUNTIN,CDSTTU,CDFN,LDIMST,KNIMES,
     &                 CLIDEN)


      USE YOMCT0   , ONLY : NCONF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP

#ifdef DOC

!**** *NEWFA*  - Open a new file Arpege

!     Purpose.
!     --------
!           To open a new file Arpege/Aladin

!**   Interface.
!     ----------
!        *CALL* *NEWFA(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KNBARP  - Number of fields expected to be written
!         CDNMCA  - file frame
!         KUNTIN  - file unit number
!         CDSTTU  - file status
!         CDFN    - file name
!         LDIMST  - .TRUE. to print out figures at close. 
!         KNIMES  - Message level
!         CLIDEN  - file identificator

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls 'FA' and LFI routines.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 98-02-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      INTEGER,       INTENT(IN)  :: KNBARP, KUNTIN, KNIMES
      CHARACTER*(*), INTENT(IN)  :: CDNMCA
      CHARACTER*(*), INTENT(IN)  :: CDSTTU
      CHARACTER*(*), INTENT(IN)  :: CDFN
      CHARACTER*(*), INTENT(IN)  :: CLIDEN
      LOGICAL,       INTENT(IN)  :: LDIMST 

      INTEGER IDATEF(11)

!     ------------------------------------------------------------------

!*    1.    OPEN FILE.
!           ---------

      INBARI=0
      LLERFA=.TRUE.
      LLNOM=.TRUE.
      CALL FAITOU(IREP,KUNTIN,LLNOM,CDFN,CDSTTU,LLERFA,LDIMST
     & ,KNIMES,KNBARP,INBARI,CDNMCA)
      CALL LFIMST(IREP,KUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,KUNTIN,.FALSE.)
      ENDIF


!*    2.    SET FILE IDENTIFICATOR
!           ----------------------

      IF (CLIDEN.NE.' ') THEN
        CALL FAUTIF(IREP,KUNTIN,CLIDEN)
      ENDIF


!*    3.    DECIDE ON SUITABLE TIME UNIT.
!           ----------------------------

!     Year : 
      IDATEF(1) = NINDAT / 10000
!     Month : 
      IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!     Day : 
      IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!     Hour in the day (0 or 12) : 
      IDATEF(4) = NSSSSS / 3600
!     Minute in the hour (0) : 
      IDATEF(5) = 0

      IF (NCONF.EQ.701) THEN
!       Uninitialised analysis :
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 0
      ELSE      
        ISEC=NINT(REAL(NSTEP)*TSTEP)/3600
        IF (ISEC.LE.0) THEN
!         Initialised analysis : 
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 1
        ELSE
!         Forecast : 
          IF (ISEC.LT.65000) THEN
!           In hours : 
            IDATEF(6) = 1
            IDATEF(7) = ISEC
          ELSE
!           In days :
            IDATEF(6) = 2
            IDATEF(7) = ISEC/24
          ENDIF
          IDATEF(8) = 0
          IDATEF(9) = 10
        ENDIF
      ENDIF
      IDATEF(10) = 0
      IDATEF(11) = 0
      CALL FANDAR(IREP,KUNTIN,IDATEF)


      RETURN
      END SUBROUTINE NEWFA
