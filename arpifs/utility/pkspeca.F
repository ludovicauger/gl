      SUBROUTINE PKSPECA


      USE YOMLUN   , ONLY : NSCRTCH
      USE YOMDIM   , ONLY : NFLEVL   ,NSEFRE   ,NS3D     ,NS2D     ,
     &                      NFTHER   ,NFPASS
      USE YOMSP    , ONLY : SPA2     ,SPOR     ,SPHV     ,
     &                      SPSV     ,SPVOR    ,SPDIV 
      USE YOMLAP   , ONLY : NSPINDX  ,NVALUE   ,RLAPDI   ,RLAPIN
      USE YOMOP    , ONLY : CNMCA
      USE YOMMP    , ONLY : NPSP
      USE YOMCT0   , ONLY : LELAM, LMESSP

#ifdef DOC

!**** *PKSPECA*  - PACK SPECTRAL DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model spectral variables by writing to then reading from a
!         file ARPEGE
!`
!**   INTERFACE.
!     ----------
!       *CALL* *PKSPECA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMSP

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL ZDATA(NSEFRE)
      CHARACTER*16 CLSCRTCH, CLFIELD
      INTEGER IDATEF(11)
!     ------------------------------------------------------------------

!*       1. OPEN A SCRATCH FILE ARPEGE
!           --------------------------

      IF (LMESSP) THEN
        CALL ABOR1('PKSPECA : NOT YET CODED FOR DM')
      ENDIF

      IREP=0
      INBARP = NFLEVL * NS3D + NS2D * NPSP
      INIMES = 0
      INBARI = 0
      CLSCRTCH='SCRATCH'
      IDATEF(1)=1993
      IDATEF(2)=6
      IDATEF(3)=15
      IDATEF(4)=0
      IDATEF(5)=0
      IDATEF(6)=1
      IDATEF(7)=0
      IDATEF(8)=0
      IDATEF(9)=0
      IDATEF(10)=0
      IDATEF(11)=0
      CALL FAITOU(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'SCRATCH',
     &         .TRUE.,.FALSE.,INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,NSCRTCH,.FALSE.)
      CALL FANDAR(IREP,NSCRTCH,IDATEF)

!*       2. PACK DATA THROUGH WRITE AND READ
!           --------------------------------

!*       2.1 SURFACE FIELDS

      DO JF=1,NS2D

        DO JJ=1,NSEFRE
          ZDATA(JJ)=SPA2(NSPINDX(JJ),JF)
        ENDDO
        WRITE(UNIT=CLFIELD,FMT='(''FIELD.'',I3.3)') JF
        CALL FAIENC(IREP,NSCRTCH,'SURF',1,CLFIELD,ZDATA,.TRUE.)
        CALL FACILE(IREP,NSCRTCH,'SURF',1,CLFIELD,ZDATA,.TRUE.)
        DO JJ=1,NSEFRE
          SPA2(NSPINDX(JJ),JF)=ZDATA(JJ)
        ENDDO

      ENDDO

      IF (LELAM) THEN
        CALL SUEOROG(SPOR)
      ELSE
        CALL SUOROG(SPOR,.FALSE.)
      ENDIF


      IF (LELAM) THEN
      ELSE

!*       2.2 VORTICITY & DIVERGENCE

        DO JL=1,NFLEVL
  
          DO JJ=1,NSEFRE
            ZDATA(JJ)=SPVOR(JL,NSPINDX(JJ))*RLAPIN(NVALUE(NSPINDX(JJ)))
          ENDDO
          WRITE(UNIT=CLFIELD,FMT='(''FONC.COURANT'')')
          CALL FAIENC(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          DO JJ=1,NSEFRE
            SPVOR(JL,NSPINDX(JJ))=ZDATA(JJ)*RLAPDI(NVALUE(NSPINDX(JJ)))
          ENDDO

          DO JJ=1,NSEFRE
            ZDATA(JJ)=SPDIV(JL,NSPINDX(JJ))*RLAPIN(NVALUE(NSPINDX(JJ)))
          ENDDO
          WRITE(UNIT=CLFIELD,FMT='(''POT.VITESSE'')')
          CALL FAIENC(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          DO JJ=1,NSEFRE
            SPDIV(JL,NSPINDX(JJ))=ZDATA(JJ)*RLAPDI(NVALUE(NSPINDX(JJ)))
          ENDDO

        ENDDO

      ENDIF


!*       2.3 THERMODYNAMIC VARIABLES

      DO JF=1,NFTHER
        DO JL=1,NFLEVL

          DO JJ=1,NSEFRE
            ZDATA(JJ)=SPHV(JL,NSPINDX(JJ),JF)
          ENDDO
          WRITE(UNIT=CLFIELD,FMT='(''SPHV00000'',I3.3)') JF
          CALL FAIENC(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          DO JJ=1,NSEFRE
            SPHV(JL,NSPINDX(JJ),JF)=ZDATA(JJ)
          ENDDO

        ENDDO
      ENDDO


!*       2.4 PASSIVE SCALARS

      DO JF=1,NFPASS
        DO JL=1,NFLEVL

          DO JJ=1,NSEFRE
            ZDATA(JJ)=SPSV(JL,NSPINDX(JJ),JF)
          ENDDO
          WRITE(UNIT=CLFIELD,FMT='(''SPSV00000'',I3.3)') JF
          CALL FAIENC(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          DO JJ=1,NSEFRE
            SPSV(JL,NSPINDX(JJ),JF)=ZDATA(JJ)
          ENDDO

        ENDDO
      ENDDO

!*       3. CLOSE AND DELETE THE SCRATCH FILE
!           ---------------------------------

      CALL FAIRME(IREP,NSCRTCH,'DELETE')

      RETURN
      END SUBROUTINE PKSPECA
