      SUBROUTINE WRCOSM

!**** * WRCOSM  * - ROUTINE TO WRITE THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        WRITES YOMGCO ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRCOSM*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAITOU
!         FANDAR    (SEE MANIPULATION DE FICHIER ARPEGE)
!         FAIENC
!         FAIRME
!         ETC.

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
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 95-10-11 by T. Stockdale (proper unit numbers for pipes)
!        Modified 96-09-18 by P. Marquet : Unsigned modifs (15R2) of G.
!                                Mosdzynski : 2D arrays -> 1D arrays
!-----------------------------------------------------------------------

      USE YOMDPHY  , ONLY : NTSSG
      USE YOMLUN   , ONLY : NCMAFL   ,NULCO
      USE YOMCOU   , ONLY : NPIAT    ,NPICP
      USE YOMMCC   , ONLY : LMCC03
      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNSH    ,CNMCA
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : NCONF    ,LMESSP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)
      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      PARAMETER(JPNCHP=99)
      CHARACTER*12 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
      REAL ZREAL(NDLON*(NDGL+2))
      INTEGER IDATEF(11)
!          SORRY DOCTOR : THE NEXT LINE INVOLVES A CRAY FUNCTION
      INTEGER IFLAG,GETPID

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      ISTEP=MAX(0,NSTEP+1)

      CLNCHP( 1)='STRESS U    '
      CLNCHP( 2)='STRESS V    '
      CLNCHP( 3)='FLUX CHALEUR'
      CLNCHP( 4)='RAYT.SOLAIRE'
      CLNCHP( 5)='FLUX HUMI   '
      CLNCHP( 6)='RUISSEL.    '
      CLNCHP( 7)='FLU.CHA.LATL'
      CLNCHP( 8)='FLU.CHA.LATN'
      CLNCHP( 9)='FLU.CHA.SENS'
      CLNCHP(10)='PLUIE TOTALE'
      CLNCHP(11)='NEIGE TOTALE'
      CLNCHP(12)='RAYT THER DE'

!*       1.2   OPEN FILES
!   PAR EXEMPLE 'ICMCOAAAA' AU LIEU DE 'ICMSHAAAA'
      CLAR1 = CFNSH(1:3)//'CO'
      CLAR2 = CFNSH(6:9)
      IF(ISTEP.LT.0) THEN
        WRITE(CLFNSH,'(A5,A4,I5.4)') CLAR1,CLAR2,ISTEP
      ELSE
        WRITE(CLFNSH,'(A5,A4,''+'',I4.4)') CLAR1,CLAR2,ISTEP
      ENDIF
!   VALEUR MIN DE INBARP COMME DANS CPREP2
      INBARP = 1
      INIMES = 1
      INBARI = 0
      CALL FAITOU(IREP,NULCO,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     & INIMES,INBARP,INBARI,CNMCA)

      CALL LFIMST(IREP,NULCO,.FALSE.)

!*       1.3   DECIDE ON SUITABLE TIME UNIT.
      ISEC=NINT(REAL(ISTEP)*TSTEP)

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
!    MOYENNE OU CUMUL DE N PREVISIONS OU ANALYSES (AVEC IDATEF(9)=113 OU 114)
!   CE QUI EST ICI ADAPTE POUR FLUX PHYSIQUES CUMULES TOUS LES PAS DE TEMPS:
!    N EST LE NOMBRE DE PAS DE TEMPS DU CUMUL

      IDATEF(10) = ISTEP
      IDATEF(11) = 0
      CALL FANDAR(IREP,NULCO,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES
      CALL FAUTIF(IREP,NULCO,'ARP')

!     ---------------------------------------------------------------


!*       2.0   WRITE GRID POINT FIELDS ON *FA* FILE
!              -------------------------------------



!*       3.1   WRITE 2 D FIELDS

      CALL WRCOFL(STRSU,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(1),ZREAL,.FALSE.)
      CALL WRCOFL(STRSV,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(2),ZREAL,.FALSE.)
      CALL WRCOFL(FCHAS(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(3),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FCHAS(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(3),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(FRSOS(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(4),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FRSOS(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(4),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(FHUMS(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(5),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FHUMS(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(5),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(RUIST,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(6),ZREAL,.FALSE.)
      CALL WRCOFL(FCHLL(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(7),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FCHLL(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(7),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(FCHLN(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(8),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FCHLN(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(8),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(FCHSS(1,1),ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(9),ZREAL,.FALSE.)
      DO JSG=1,NTSSG
        CALL WRCOFL(FCHSS(1,JSG+1),ZREAL)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CALL FAIENC(IREP,NULCO,CLPREF,0,CLNCHP(9),ZREAL,.FALSE.)
      ENDDO
      CALL WRCOFL(FHUML,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(10),ZREAL,.FALSE.)
      CALL WRCOFL(FHUMN,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(11),ZREAL,.FALSE.)
      CALL WRCOFL(FRLDS,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,CLNCHP(12),ZREAL,.FALSE.)
      CALL WRCOFL(QWPRO,ZREAL)
      CALL FAIENC(IREP,NULCO,'PROF',0,'RESERVOIR',ZREAL,.FALSE.)
      CALL WRCOFL(TMAX2,ZREAL)
      CALL FAIENC(IREP,NULCO,'CLS',0,'TEMP.MAXI',ZREAL,.FALSE.)
      CALL WRCOFL(TMIN2,ZREAL)
      CALL FAIENC(IREP,NULCO,'CLS',0,'TEMP.MINI',ZREAL,.FALSE.)
      CALL WRCOFL(HSNOW,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,'HAUTEUR NEIGE',ZREAL
     & ,.FALSE.)
      CALL WRCOFL(TSUR2,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,'TEMPERATURE',ZREAL
     & ,.FALSE.)
      CALL WRCOFL(TSTS,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,'TSTS',ZREAL
     & ,.FALSE.)
      CALL WRCOFL(TSFL,ZREAL)
      CALL FAIENC(IREP,NULCO,'SURF',0,'TSFL',ZREAL
     & ,.FALSE.)

!     ----------------------------------------------------------------

!*       4.    CLOSE FDB, SAVE FILES ETC.
!              --------------------------

      IF (LRFILAF) THEN
        CALL LFILAF(IREP,NULCO,.FALSE.)
      ENDIF
      CALL FAIRME(IREP,NULCO,'UNKNOWN')
      IF (LMCC03.AND.ISTEP.GT.0)THEN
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
      END SUBROUTINE WRCOSM
