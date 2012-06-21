      SUBROUTINE SUAFPDS


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFPASS   ,LGPQ     ,LGPL     ,LGPI     ,
     &            LGPA     ,LSPQ     ,LSPL     ,LSPI     ,LSPA
      USE YOMAFN   , ONLY : CNSP
      USE YOMFPC   , ONLY : CFPFMT   ,CFP2DF   ,MFP2DF   ,NFP2DF   ,
     &            NFP3H    ,NFP3S
      USE YOMAFPDS , ONLY : NFPALEV  ,NAFPOS   ,MFPUT2   ,MFPVT2   ,
     &            MFPTT2   ,MFPQT2   ,MFPWT2   ,MFPST2   ,MFPSVT2  ,
     &            MFPSPT2  ,MFPAPT2  ,MFPUPT2
      USE YOMGRB   , ONLY : NGRBSP
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUAFPDS*  - SET-UP POINTERS OF THE FIELDS RESULTING FROM "APACHE"
!                  AS IT IS USED IN FULL-POS
!     PURPOSE.
!     --------
!        INITIALIZE POINTERS OF THE BASIC FIELDS WHICH HAVE BEEN
!        HORIZONTALLY THEN VERTICALLY POST-PROCESSED

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMAFPDS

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

!*       1. DEFAULT VALUES
!           --------------

      IPTR=1
      MFPUT2=-999
      MFPVT2=-999
      MFPTT2=-999
      MFPQT2=-999
      MFPWT2=-999
      MFPST2=-999
      MFPSVT2=-999
      MFPSPT2=-999
      MFPAPT2=-999
      MFPUPT2=-999

      ISURF=0
      DO JI=1,NFP2DF
        IF(LECMWF) THEN
          IF (MFP2DF(JI).EQ.NGRBSP) THEN
            ISURF=1
          ENDIF         
        ELSE
          IF (CFP2DF(JI).EQ.CNSP) THEN
            ISURF=1
          ENDIF
        ENDIF
      ENDDO
      NFPALEV=MAX(ISURF,NFP3H,NFP3S)


!*       2. SET-UP ABSOLUTE POINTERS
!           ------------------------

      IF (CFPFMT.NE.'MODEL'.AND.NFPALEV.GT.0) THEN
        MFPSPT2=IPTR
        IPTR=IPTR+1
        MFPUPT2=IPTR
        IPTR=IPTR+NFPALEV
        MFPUT2=IPTR
        IPTR=IPTR+NFPALEV
        MFPVT2=IPTR
        IPTR=IPTR+NFPALEV
        MFPTT2=IPTR
        IPTR=IPTR+NFPALEV
        IF (LSPQ.OR.LGPQ) THEN
          MFPQT2=IPTR
          IPTR=IPTR+NFPALEV
        ENDIF
        IF (LSPL.OR.LGPL) THEN
          MFPWT2=IPTR
          IPTR=IPTR+NFPALEV
        ENDIF
        IF (LSPI.OR.LGPI) THEN
          MFPST2=IPTR
          IPTR=IPTR+NFPALEV
        ENDIF
        IF (LSPA.OR.LGPA) THEN
          MFPAPT2=IPTR
          IPTR=IPTR+NFPALEV
        ENDIF
        IF (NFPASS.GT.0) THEN
          MFPSVT2=IPTR
          IPTR=IPTR+NFPASS*NFPALEV
        ENDIF
      ENDIF

!*       5. TOTAL NUMBER OF FIELDS
!           ----------------------

      NAFPOS=IPTR-1

!*       6. PRINT FINAL VALUES
!           ------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMAFPDS'')')
      WRITE(UNIT=NULOUT,FMT='('' NFPALEV = '',I2,'' NAFPOS = '',I2)')
     &   NFPALEV,NAFPOS
      WRITE(UNIT=NULOUT,FMT='('' MFPUT2 = '',I4,'' MFPVT2 = '',I4,
     &     '' MFPTT2 = '',I4,'' MFPQT2 = '',I4,'' MFPWT2 = '',I4,
     &     '' MFPST2 = '',I4,'' MFPSVT2 = '',I4,'' MFPSPT2 = '',I4,
     &     '' MFPAPT2 = '',I4,'' MFPUPT2 = '',I4)') MFPUT2,MFPVT2,
     &     MFPTT2,MFPQT2,MFPWT2,MFPST2,MFPSVT2,MFPSPT2,MFPAPT2,MFPUPT2

      RETURN
      END SUBROUTINE SUAFPDS
