      SUBROUTINE FPCLIPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LDCLI,
     &                    PCLI,KFLDCLI,CDNAME)

      USE YOMRFPDS , ONLY : MFPLSMO  ,MFPFISO  ,MFPALBO  ,MFPEMIO  ,
     &            MFPIVEGO ,MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,
     &            MFPDEVO  ,MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,MFPDIRO  ,
     &            MFPLAIO  ,MFPZ0HO  ,MFPBSRO  ,MFPBAALO
      USE YOMAFN   , ONLY : CNLSM    ,CNGFIS   ,CNAL     ,
     &            CNEMIS   ,CNVEG    ,CNRSMIN  ,CNARG    ,CNSAB    ,
     &            CND2     ,CNSDOG   ,CNIVEG   ,CNSR     ,CNACOT   ,
     &            CNDPAT   ,CNLAI    ,CNZ0H    ,CNBSR    ,CNBAAL

#ifdef DOC

!**** *FPCLIPHY*  - FULL-POS writer of the output climatology

!     PURPOSE.
!     --------
!        To write the output climatology in the post-processing buffers
!        and initialize a logical climatological mask

!**   INTERFACE.
!     ----------
!       *CALL* *FPCLIPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS: number of fields to treat in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFLDROW: total number of fields in row.
!         KFPROMA: length of the output row.
!         PCLI   : output climatology row
!         KFLDCLI: total number of fields in climatology row
!         CDNAME : name of the fields to treat

!        OUTPUT:
!         LDCLI : logical mask : .TRUE. if the climatological 
!                  field has been written
!         PROW   : output fields row

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module above

!     METHOD.
!     -------
!          Scan the request ; if it is a climatological field
!          and the corresponding climatology is at disposal, 
!          then fill the row and set the logical mask to .TRUE.

!     EXTERNALS.
!     ----------
!      None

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
      INTEGER,   INTENT(IN) :: KFLDCLI
      REAL,      INTENT(IN) :: PCLI(KFPROMA,KFLDCLI)
      CHARACTER, INTENT(IN) :: CDNAME*16(KFIELDS)

      LOGICAL, INTENT(OUT) :: LDCLI(KFIELDS)
      REAL,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

      REAL ZDUMM(KFPROMA)

!     ------------------------------------------------------------------

!*       1. LOOP ON PHYSICAL FIELDS
!           -----------------------

      LDCLI(:)=.TRUE.
      DO JFLD=1,KFIELDS
        IF    (CDNAME(JFLD).EQ.CNLSM.AND.MFPLSMO.GT.0) THEN
!         Land-sea mask
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPLSMO)
        ELSEIF(CDNAME(JFLD).EQ.CNGFIS.AND.MFPFISO.GT.0) THEN
!         Surface geopotential
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPFISO)
        ELSEIF(CDNAME(JFLD).EQ.CNAL.AND.MFPALBO.GT.0) THEN
!         Albedo
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPALBO)
        ELSEIF(CDNAME(JFLD).EQ.CNEMIS.AND.MFPEMIO.GT.0) THEN
!         Emissivity
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPEMIO)
        ELSEIF(CDNAME(JFLD).EQ.CNIVEG.AND.MFPIVEGO.GT.0) THEN
!         Index of vegetation
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPIVEGO)
        ELSEIF(CDNAME(JFLD).EQ.CNRSMIN.AND.MFPRSMINO.GT.0) THEN
!         Stomatal minimum resistance
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPRSMINO)
        ELSEIF(CDNAME(JFLD).EQ.CNARG.AND.MFPARGO.GT.0) THEN
!         Percentage of clay within soil
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPARGO)
        ELSEIF(CDNAME(JFLD).EQ.CNSAB.AND.MFPSABO.GT.0) THEN
!         Percentage of sand within soil
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPSABO)
        ELSEIF(CDNAME(JFLD).EQ.CND2.AND.MFPD2O.GT.0) THEN
!         Root depth
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPD2O)
        ELSEIF(CDNAME(JFLD).EQ.CNSDOG.AND.MFPDEVO.GT.0) THEN
!         Standard deviation of surface geopotential
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPDEVO)
        ELSEIF(CDNAME(JFLD).EQ.CNVEG.AND.MFPVEGO.GT.0) THEN
!         Vegetation
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPVEGO)
        ELSEIF(CDNAME(JFLD).EQ.CNSR.AND.MFPGZ0O.GT.0) THEN
!         Roughness length times g
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPGZ0O)
        ELSEIF(CDNAME(JFLD).EQ.CNACOT.AND.MFPANIO.GT.0) THEN
!         Anisotropy of orography
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPANIO)
        ELSEIF(CDNAME(JFLD).EQ.CNDPAT.AND.MFPDIRO.GT.0) THEN
!         Direction of orography
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPDIRO)
        ELSEIF(CDNAME(JFLD).EQ.CNLAI.AND.MFPLAIO.GT.0) THEN
!         Leaf area index         
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPLAIO)
        ELSEIF(CDNAME(JFLD).EQ.CNZ0H.AND.MFPZ0HO.GT.0) THEN
!         Roughness length for heat times g
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPZ0HO)
        ELSEIF(CDNAME(JFLD).EQ.CNBSR.AND.MFPBSRO.GT.0) THEN
!         Roughness length of bare surface, times g
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPBSRO)
        ELSEIF(CDNAME(JFLD).EQ.CNBAAL.AND.MFPBAALO.GT.0) THEN
!         Bareground albedo
          PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPBAALO)
        ELSEIF (CDNAME(JFLD).EQ.'SURF.U.ANISO.DIR'.AND.
     &          (MFPANIO.GT.0.AND.MFPDIRO.GT.0.AND.MFPDEVO.GT.0)) THEN
!         first component of vector
!            (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!         where sigma = standard deviation of orography
!               gamma = Anisotropy coefficient of topography
!               alpha = Direction of the principal axis of the topography
          LLCONV=.TRUE.
          LLU=.TRUE.
          LLV=.FALSE.
          CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLU,LLV,
     &     PCLI(1,MFPANIO),PCLI(1,MFPDIRO),PROW(1,JFLD),ZDUMM,
     &     PCLI(1,MFPDEVO))
        ELSEIF (CDNAME(JFLD).EQ.'SURF.V.ANISO.DIR'.AND.
     &          (MFPANIO.GT.0.AND.MFPDIRO.GT.0.AND.MFPDEVO.GT.0)) THEN
!         Second component of vector
!            (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!         where sigma = standard deviation of orography
!               gamma = Anisotropy coefficient of topography
!               alpha = Direction of the principal axis of the topography
          LLCONV=.TRUE.
          LLU=.FALSE.
          LLV=.TRUE.
          CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLU,LLV,
     &     PCLI(1,MFPANIO),PCLI(1,MFPDIRO),ZDUMM,PROW(1,JFLD),
     &     PCLI(1,MFPDEVO))
        ELSE
          LDCLI(JFLD)=.FALSE.
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPCLIPHY
