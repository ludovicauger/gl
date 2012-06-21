      SUBROUTINE FPNILPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LDNIL,
     &                    PAUX,KFLDAUX,CDNAME)

      USE PTRFPB2  , ONLY : MASDO    ,MADOU    ,MADOV
      USE YOMRFPDS , ONLY : MFPANIO  ,MFPDIRO  ,MFPBSRO  ,MFPBAALO ,
     &            MFPIVEGO ,MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,
     &            MFPLAIO  ,MFPZ0HO
      USE YOMAFN   , ONLY : CNHV     ,CNIC     ,CNACOT   ,
     &            CNDPAT   ,CNRSMIN  ,CNARG    ,CNSAB    ,CND2     ,
     &            CNIVEG   ,CNLAI    ,CNZ0H    ,CNBSR    ,CNBAAL
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *FPNILPHY*  - FULL-POS writer of the non-interpolatable fields

!     PURPOSE.
!     --------
!        To compute the fields that are not directly computable 
!        (ie : an auxilary computation has been necessary or a 
!        straight value is applied, unless abort is required).

!**   INTERFACE.
!     ----------
!       *CALL* *FPNILPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS: number of fields to treat in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFLDROW: total number of fields in row.
!         KFPROMA: length of the output row.
!         PAUX   : auxilary fields row
!         KFLDAUX: total number of fields in auxilary fields row
!         CDNAME : name of the fields to treat

!        OUTPUT:
!         LDNIL : logical mask : .TRUE. if the non-interpolatable 
!                  field has been computed
!         PROW   : output fields row

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module above

!     METHOD.
!     -------
!          Scan the request ; if it is a non-interpolatable field
!          then fill the row as possible or abort ; set the logical mask
!          to .TRUE. if the field row is filled.

!     EXTERNALS.
!     ----------
!      CVLANISO

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-03 (partially from FPINTPHY)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER,   INTENT(IN) :: KFIELDS, KFLDROW, KST, KEND, KFPROMA
      INTEGER,   INTENT(IN) :: KFLDAUX
      REAL,      INTENT(IN) :: PAUX(KFPROMA,KFLDAUX)
      CHARACTER, INTENT(IN) :: CDNAME*16(KFIELDS)

      LOGICAL, INTENT(OUT) :: LDNIL(KFIELDS)
      REAL,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

      REAL ZDUMM(KFPROMA)
!     ------------------------------------------------------------------

!*       1. LOOP ON PHYSICAL FIELDS
!           -----------------------

      IERR=0

      LDNIL(:)=.TRUE.
      DO JFLD=1,KFIELDS
        IF    (CDNAME(JFLD).EQ.CNHV) THEN
!         Resistance to evapotranspiration 
!         => interpolation without object
          PROW(KST:KEND,JFLD)=1.
        ELSEIF(CDNAME(JFLD).EQ.CNIC) THEN
!         Interception content 
!         => interpolation without object
          PROW(KST:KEND,JFLD)=0.
        ELSEIF(CDNAME(JFLD).EQ.CNACOT.AND.MFPANIO.LE.0) THEN
!         Anisotropy of orography
!         => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
          IF (MASDO.GT.0.AND.MADOU.GT.0.AND.MADOV.GT.0) THEN
            LLCONV=.FALSE.
            LLGAMA=.TRUE.
            LLALFA=.FALSE.
            CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,
     &       PROW(1,JFLD),ZDUMM,PAUX(1,MADOU),PAUX(1,MADOV),
     &       PAUX(1,MASDO))
          ELSE
            CALL ABOR1('FPNILPHY : INTERNAL ERROR MASDO/MADOU/MADOV')
          ENDIF
        ELSEIF(CDNAME(JFLD).EQ.CNDPAT.AND.MFPDIRO.LE.0) THEN
!         Direction of orography
!         => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
          IF (MADOU.GT.0.AND.MADOV.GT.0) THEN
            LLCONV=.FALSE.
            LLGAMA=.FALSE.
            LLALFA=.TRUE.
            CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,
     &       ZDUMM,PROW(1,JFLD),PAUX(1,MADOU),PAUX(1,MADOV),ZDUMM)
          ELSE
            CALL ABOR1
     &       ('FPNILPHY : INTERNAL ERROR MADOU/MADOV')
          ENDIF
        ELSEIF(CDNAME(JFLD).EQ.CNIVEG.AND.MFPIVEGO.LE.0) THEN
!         Index of vegetation
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNRSMIN.AND.MFPRSMINO.LE.0) THEN
!         Stomatal minimum resistance
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNARG.AND.MFPARGO.LE.0) THEN
!         Percentage of clay within soil
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNSAB.AND.MFPSABO.LE.0) THEN
!         Percentage of sand within soil
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CND2.AND.MFPD2O.LE.0) THEN
!         Root depth
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNLAI.AND.MFPLAIO.LE.0) THEN
!         Leaf area index
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNBSR.AND.MFPBSRO.LE.0) THEN
!         Roughness length of bare surface, times g
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNBAAL.AND.MFPBAALO.LE.0) THEN
!         Bareground albedo
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSEIF(CDNAME(JFLD).EQ.CNZ0H.AND.MFPZ0HO.LE.0) THEN
!         Roughness length for heat times g
          WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',
     &     A16)') CDNAME(JFLD)
          IERR=IERR+1
        ELSE
          LDNIL(JFLD)=.FALSE.
        ENDIF
      ENDDO

      IF (IERR.GT.0) THEN
        CALL ABOR1('FPNILPHY : ABOR1 CALLED')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPNILPHY
