      SUBROUTINE PKSPECA


      USE YOMLUN   , ONLY : NSCRTCH
      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMOP    , ONLY : CNMCA
      USE YOMMP    , ONLY : NPSP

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

      REAL ZDATA(NSPEC2)
      CHARACTER*16 CLSCRTCH, CLFIELD
      INTEGER IDATEF(11)
!     ------------------------------------------------------------------

!*       1. OPEN A SCRATCH FILE ARPEGE
!           --------------------------

!JPH Routine neutralisee pour commodite personnelle.
!CC   IF (LMESSP) THEN
      RETURN
!CC   ENDIF
!JPH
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

!*       2.1 2D ARRAY

      DO JF=1,NS2D

        DO JJ=1,NSPEC2
          ZDATA(JJ)=SPA2(NSPINDX(JJ),JF)
        ENDDO
        WRITE(UNIT=CLFIELD,FMT='(''FIELD.'',I3.3)') JF
        CALL FAIENC(IREP,NSCRTCH,'SURF',1,CLFIELD,ZDATA,.TRUE.)
        CALL FACILE(IREP,NSCRTCH,'SURF',1,CLFIELD,ZDATA,.TRUE.)
        DO JJ=1,NSPEC2
          SPA2(NSPINDX(JJ),JF)=ZDATA(JJ)
        ENDDO

      ENDDO

!*       2.2 3D ARRAY

      DO JF=1,NS3D
        DO JL=1,NFLEVL

          DO JJ=1,NSPEC2
            ZDATA(JJ)=SPA3(JL,NSPINDX(JJ),JF)
          ENDDO
          WRITE(UNIT=CLFIELD,FMT='(''FIELD.'',I3.3)') JF
          CALL FAIENC(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',JL,CLFIELD,ZDATA,.TRUE.)
          DO JJ=1,NSPEC2
            SPA3(JL,NSPINDX(JJ),JF)=ZDATA(JJ)
          ENDDO

        ENDDO
      ENDDO

!*       3. CLOSE AND DELETE TH SCRATCH FILE
!           --------------------------------

      CALL FAIRME(IREP,NSCRTCH,'DELETE')

      RETURN
      END SUBROUTINE PKSPECA
