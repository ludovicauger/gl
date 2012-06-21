      SUBROUTINE PKSPECA(PSPEC,KFIELDG)


      USE YOMLUN   , ONLY : NSCRTCH  ,NULOUT
      USE YOMDIM   , ONLY : NSPEC2   ,NSPEC2G  ,NSEFRE
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMOP    , ONLY : CNMCA
      USE YOMCT0   , ONLY : LMESSP   ,NPROC    ,LOUTPUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMMP    , ONLY : MYPROC   ,MYSETA

#ifdef DOC

!**** *PKSPECA*  - PACK SPECTRAL DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model spectral fields by writing to, then reading from a
!         file ARPEGE
!        In SM version : loop on all fields to write & read back
!        In DM version : Fields are distributed between the processors ; 
!        Each processor performs its own loop on fields to write & read back
!        on a local file.
!
!**   INTERFACE.
!     ----------
!       *CALL* *PKSPECA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        PSPEC   : (Local) spectral fields array
!        KFIELDG : Number of fields in PSPEC

!        IMPLICIT ARGUMENTS
!        --------------------
!        None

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
!        Modified : 98-02-11 R. El Khatib Restructuration & DM version
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN)    :: KFIELDG
      REAL,    INTENT(INOUT) :: PSPEC(NSPEC2,KFIELDG)

      CHARACTER*16 CLSCRTCH
      INTEGER IASPIO(KFIELDG)
      REAL ZSPFILE(NSEFRE)

      REAL, ALLOCATABLE :: ZSPECBUF(:)

!     IASPIO(j): Processor number which packs fields #j
!     IFIELDS  : Number of fields packed by MYPROC
!     ZSPECBUF : Spectral BUFFER array (NOT global but sized as global)

!     ------------------------------------------------------------------

      IF (LMESSP) THEN


!*       1.1 DISTRIBUTE FIELDS
!            -----------------
      
        ISPN=NPOSSP(MYSETA)
        ISPX=NPOSSP(MYSETA+1)-1        
        DO JF=1,KFIELDG
          IASPIO(JF)=MOD(JF-1,NPROC)+1
        ENDDO
        IFIELDS=0
        DO JF=1,KFIELDG
          IF (IASPIO(JF).EQ.MYPROC) THEN
            IFIELDS=IFIELDS+1
          ENDIF
        ENDDO
        IF (LOUTPUT) THEN
          WRITE(NULOUT,*) 'PKSPECA : IFIELDS = ',IFIELDS, ' IASPIO = '
          WRITE(NULOUT,'(15(1X,I4))') IASPIO
        ENDIF

!*       1.2 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

        IF (IFIELDS.GT.0) THEN
          WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
          CALL NEWFA(1,CNMCA,NSCRTCH,'NEW',CLSCRTCH,.FALSE.,0,' ')
        ENDIF

!*       1.3 PACK DATA THROUGH WRITE AND READ
!            --------------------------------

        ALLOCATE(ZSPECBUF(NSPEC2G)) 

!*       1.3.1 Send fields I do not pack

        DO JF=1,KFIELDG
          IF (IASPIO(JF).NE.MYPROC) THEN
            CALL DIWRSPE(IASPIO(JF),JF,0,0,NSPEC2,PSPEC(1,JF))
          ENDIF
        ENDDO

!*       1.3.2 For my fields : receive, pack and send them back

        DO JF=1,KFIELDG
          IF (IASPIO(JF).EQ.MYPROC) THEN
            DO JS=ISPN,ISPX
              ZSPECBUF(JS)=PSPEC(JS-ISPN+1,JF)
            ENDDO 
            CALL DIWRSPE(IASPIO(JF),JF,1,0,NSPEC2G,ZSPECBUF)
            CALL SPREORD(1,ZSPFILE,ZSPECBUF,.FALSE.)
            CALL FAIENC(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
            CALL FACILE(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
            CALL SPREORD(1,ZSPFILE,ZSPECBUF,.TRUE.)
            CALL DISSPEC(IASPIO(JF),JF,0,0,NSPEC2G,ZSPECBUF,.FALSE.)
            DO JS=ISPN,ISPX
              PSPEC(JS-ISPN+1,JF)=ZSPECBUF(JS)
            ENDDO
          ENDIF
        ENDDO

!*       1.3.3 Receive fields I have not packed

        DO JF=1,KFIELDG
          IF (IASPIO(JF).NE.MYPROC) THEN
            CALL DISSPEC(IASPIO(JF),JF,1,0,NSPEC2,PSPEC(1,JF),.FALSE.)
          ENDIF
        ENDDO

        DEALLOCATE(ZSPECBUF) 

!*       1.4 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

        IF (IFIELDS.GT.0) THEN
          CALL FAIRME(IREP,NSCRTCH,'DELETE')
        ENDIF


      ELSE


!*       2.1 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

        WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
        CALL NEWFA(1,CNMCA,NSCRTCH,'NEW',CLSCRTCH,.FALSE.,0,' ')

!*       2.2 PACK DATA THROUGH WRITE AND READ
 !           --------------------------------

        DO JF=1,KFIELDG
          CALL SPREORD(1,ZSPFILE,PSPEC(1,JF),.FALSE.)
          CALL FAIENC(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
          CALL FACILE(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.)
          CALL SPREORD(1,ZSPFILE,PSPEC(1,JF),.TRUE.)
        ENDDO

!*       2.3 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

        CALL FAIRME(IREP,NSCRTCH,'DELETE')

      ENDIF


      RETURN
      END SUBROUTINE PKSPECA
