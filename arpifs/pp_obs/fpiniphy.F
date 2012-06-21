      SUBROUTINE FPINIPHY(KINDEF)


      USE YOMLUN   , ONLY : NULERR
      USE PTRGP0   , ONLY : MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,
     &            MWRENU0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFGETRL ,
     &            MVFITM   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVPTPC   ,
     &            MVXWSC
      USE YOMAFN   , ONLY : CNLSM    ,CNST     ,CNDST    ,CNSSW    ,
     &            CNDSW    ,CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,
     &            CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,
     &            CNDPAT
      USE YOMFPC   , ONLY : CFPPHY   ,NFPPHY

#ifdef DOC

!**** *FPINIPHY*  - CONTROL POST-PROCESSING ON PHYSICAL FIELDS

!     PURPOSE.
!     --------
!        CONTROL THAT THE POINTERS OF PHYSICAL FIELDS TO POST-PROCESS ARE
!        DEFINED.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINIPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KINDEF : value of undefined pointers.

!        IMPLICIT ARGUMENTS
!        --------------------
!        PTRGP0
!        PTRGPD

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER CLMARK*39
!     ------------------------------------------------------------------

!*       1. CONTROL VALUE OF ANY REQUIRED POINTER
!           -------------------------------------

      IERR=0
      DO JFLD=1,NFPPHY
        IF(   (CFPPHY(JFLD).EQ.CNLSM .AND.MVFITM  .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNST  .AND.MTRENU0 .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNDST .AND.MTSLNU0 .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNSSW .AND.MWRENU0 .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNSD  .AND.MFSNNU0 .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNDSW .AND.MQLINU0 .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNCSSW.AND.MVXWSC  .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNCDSW.AND.MVPTPC  .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNSR  .AND.MVFZ0F  .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNAL  .AND.MVFALBF .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNEMIS.AND.MVFEMISF.EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNSDOG.AND.MVFGETRL.EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNVEG .AND.MVFVEG  .EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNACOT.AND.MVFVRLAN.EQ.KINDEF)
     &   .OR.(CFPPHY(JFLD).EQ.CNDPAT.AND.MVFVRLDI.EQ.KINDEF))THEN
          IERR=IERR+1
          CLMARK=CFPPHY(JFLD)//' IS UNDEFINED !'
          WRITE(NULERR,*) CLMARK
        ENDIF
      ENDDO
      IF (IERR.GT.0) CALL ABOR1('FPINIPHY: ABOR1 CALLED')

      RETURN
      END SUBROUTINE FPINIPHY
