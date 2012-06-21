      SUBROUTINE ESPOS(KM)


      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNZ      ,CNT      ,
     &            CNR      ,CNMSL
      USE YOMDIM   , ONLY : NMSMAX   ,NSMAX
      USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
      USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NSPDFP   ,NGT0FPB  ,
     &            NGT03FP
      USE PTRFP4   , ONLY : NFLDAFP
      USE YOMFPF   , ONLY : RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,
     &            RFPBEH   ,RFPBED   ,LFPBEL   ,LFPBEG   ,LFPBET   ,
     &            LFPBEP   ,LFPBEH   ,LFPBED
      USE YEMLAP   , ONLY : NCPL4M   ,NESM0

#ifdef DOC

!**** *ESPOS*  - SPECTRAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To modify the post-processed fields in the spectral space :
!        -Overtruncation of each field if required
!        -Horizontal filter for each derivative

!**   INTERFACE.
!     ----------
!       *CALL* *ESPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KN1,KN2 : limit wavenumbers for multitasking (input)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN documentation

!     AUTHOR.
!     -------
!        g radnoti

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-02-13
!        Checked  : 95-06-11  F90-LD
!        Modified : 96-02-16 Andras Horanyi, reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------


      IEWRT=NCPL4M(KM)


!*       3.    BELL-SHAPED FILTER
!              ------------------


      DO JFLD=1,NSPAFP
        IF (JFLD.LE.NSPAFP-(NGT0FPB-NGT03FP)) THEN
          IF(CNAM3DS(NFLDAFP(JFLD)).EQ.CNZ) THEN
            LLBEL=LFPBEG
            IF (LFPBEG) ZB=-0.5*RFPBEG
          ELSEIF (CNAM3DS(NFLDAFP(JFLD)).EQ.CNT) THEN
            LLBEL=LFPBET
            IF (LFPBET) ZB=-0.5*RFPBET
          ELSEIF (CNAM3DS(NFLDAFP(JFLD)).EQ.CNR) THEN
            LLBEL=LFPBEH
            IF (LFPBEH) ZB=-0.5*RFPBEH
          ELSE
            LLBEL=LFPBEL
            IF (LFPBEL) ZB=-0.5*RFPBEL
          ENDIF
        ELSE
          IF (CNAM2DS(NFLDAFP(JFLD)).EQ.CNMSL) THEN
            LLBEL=LFPBEP
            IF (LFPBEP) ZB=-0.5*RFPBEP
          ELSE
            LLBEL=LFPBEL                                
            IF (LFPBEL) ZB=-0.5*RFPBEL
          ENDIF
        ENDIF
        IF (LLBEL) THEN
          DO JMPLUS=0,NCPL4M(KM)-1
            IADR=NESM0(KM)+JMPLUS
            IN=JMPLUS/4 
            ZARG=REAL(KM)**2/REAL(NMSMAX)**2 +
     &       REAL(IN)**2/REAL(NSMAX)**2
            SPAFP(JFLD,IADR)=SPAFP(JFLD,IADR)*EXP(ZB*ZARG)
          ENDDO
        ENDIF
      ENDDO

      IF (LFPBED) THEN
        ZB=-0.5*RFPBED
        DO JFLD=1,NSPDFP
          DO JMPLUS=0,NCPL4M(KM)-1
            IADR=NESM0(KM)+JMPLUS
            IN=JMPLUS/4
            ZARG=REAL(KM)**2/REAL(NMSMAX)**2 +
     &       REAL(IN)**2/REAL(NSMAX)**2         
            SPDFP(JFLD,IADR)=SPDFP(JFLD,IADR)*EXP(ZB*ZARG)
          ENDDO
        ENDDO
      ENDIF
      IF (NSPDFP.GT.0.AND.CFPFMT.NE.'MODEL') THEN
        DO JDOM=1,NFPDOM
          DO JF=1,NSPDFP
            DO JM=1,IEWRT
              IADR=NESM0(KM)+JM-1
              SPBFP((JF-1)*NFPDOM+JDOM,IADR)=SPDFP(JF,IADR)
            ENDDO
          ENDDO
        ENDDO
      ENDIF


      RETURN
      END SUBROUTINE ESPOS
