      SUBROUTINE FPGEO(KST,KEND,KFPROMA,PGNXO,PGNYO,PGMO,KDYN,KPHY,
     &                 PDYN,PPHY,KFPDYNB,KFPPHYB)


      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS  ,CNU      ,CNV      ,CNVOR    ,CNDIV    ,
     &            CNABS    ,CNSTD    ,CNSHD    ,CNSU1    ,CNSU2    ,
     &            CNCUSS   ,CNCVSS   ,CNCUGW   ,CNCVGW   ,CNCCVU   ,
     &            CNCCVV   ,CNX10U   ,CNX10V   ,CNXCVU   ,CNXCVV   ,
     &            CNXTUU   ,CNXTUV   ,CNXGDU   ,CNXGDV   ,CNXUBL   ,
     &            CNXVBL
      USE YOMFP4   , ONLY : NAUXFPB  ,NSPAFP   ,NSPDFP   ,NGT0FPB  ,
     &            NPHYFPB  ,NCFUFPB  ,NXFUFPB  ,NAUX3FP  ,NGT03FP
      USE PTRFP4   , ONLY : NFLDFPP  ,NFLDFPD
      USE YOMVPOS  , ONLY : NLEVUMOM

#ifdef DOC

!**** *FPGEO*  - Full- POS geometry of output

!     PURPOSE.
!     --------
!        Transform the post-processed fields into the output geometry

!**   INTERFACE.
!     ----------
!       *CALL* *FPGEO*

!        EXPLICIT ARGUMENTS
!        --------------------
!     KST    : first output point in row
!     KEND   : last output point in row
!     KFPROMA: length of the output subrow
!     PGNXO  : output X-component of rotation matrix devided by map factor
!     PGNYO  : output Y-component of rotation matrix devided by map factor
!     PGMO   : output map factor **2
!     KDYN   : number of dynamic fields in buffer
!     KPHY   : number of physical fields in buffer
!     PDYN   : output row for dynamics
!     PPHY   : output row for physics
!     KFPDYNB: max. number of fields for dynamics
!     KFPPHYB: max. number of fields for physics

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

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

      REAL PGNXO(KFPROMA), PGNYO(KFPROMA), PGMO(KFPROMA)
      REAL PDYN(KFPROMA,KFPDYNB), PPHY(KFPROMA,KFPPHYB)
      REAL ZDYN(KFPROMA,KFPDYNB), ZPHY(KFPROMA,KFPPHYB)
      CHARACTER*12 CLD
      CHARACTER*16 CLP

!     ZDYN   : provisional copy of PDYN
!     ZPHY   : provisional copy of PPHY
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      DO JFLD=1,KDYN
        DO JFP=KST,KEND
          ZDYN(JFP,JFLD)=PDYN(JFP,JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,KPHY
        DO JFP=KST,KEND
          ZPHY(JFP,JFLD)=PPHY(JFP,JFLD)
        ENDDO
      ENDDO

!*       2. DYNAMICS
!           --------

      ISPA2=NGT0FPB-NGT03FP
      ISPA3=NSPAFP-ISPA2
      ISPD =NSPDFP
      IAUX3=NAUX3FP
      IAUX2=NAUXFPB-NAUX3FP
!     fields are stored in the following order :
!     ISPA3 ISPD ISPA2 IAUX3 IAUX2

      DO JFLD=1,KDYN
        IF ((JFLD.LE.ISPA3+ISPD).OR.
     &   (JFLD.GT.ISPA3+ISPD+ISPA2.AND.
     &   JFLD.LE.ISPA3+ISPD+ISPA2+IAUX3)) THEN
          CLD=CNAM3DS(NFLDFPD(JFLD))
          IF ((CLD.EQ.CNSTD).OR.(CLD.EQ.CNSHD).OR.
     &     (CLD.EQ.CNVOR).OR.(CLD.EQ.CNDIV).OR.(CLD.EQ.CNABS)) THEN
            DO JFP=KST,KEND
              PDYN(JFP,JFLD)=ZDYN(JFP,JFLD)*PGMO(JFP)
            ENDDO
          ELSEIF (CLD.EQ.CNU) THEN
            DO JFP=KST,KEND
              PDYN(JFP,JFLD)=ZDYN(JFP,JFLD)*PGNYO(JFP)
     &         +ZDYN(JFP,JFLD+NLEVUMOM)*PGNXO(JFP)
            ENDDO
          ELSEIF (CLD.EQ.CNV) THEN
            DO JFP=KST,KEND
              PDYN(JFP,JFLD)=ZDYN(JFP,JFLD)*PGNYO(JFP)
     &         -ZDYN(JFP,JFLD-NLEVUMOM)*PGNXO(JFP)
            ENDDO
          ENDIF
        ELSE
          CLP=CNAM2DS(NFLDFPD(JFLD))
          IF (CLP.EQ.CNSU1) THEN
            DO JFP=KST,KEND
              PDYN(JFP,JFLD)=ZDYN(JFP,JFLD)*PGNYO(JFP)
     &         +ZDYN(JFP,JFLD+1)*PGNXO(JFP)
            ENDDO
          ELSEIF (CLP.EQ.CNSU2) THEN
            DO JFP=KST,KEND
              PDYN(JFP,JFLD)=ZDYN(JFP,JFLD)*PGNYO(JFP)
     &         -ZDYN(JFP,JFLD-1)*PGNXO(JFP)
            ENDDO
          ENDIF
        ENDIF
      ENDDO


!*       3. PHYSICS
!           -------

      IUSS=-999
      IVSS=-999
      IUGW=-999
      IVGW=-999
      IUCV=-999
      IVCV=-999
      IU10=-999
      IV10=-999
      IUXC=-999
      IVXC=-999
      IUTU=-999
      IVTU=-999
      IUGD=-999
      IVGD=-999
      IUBL=-999
      IVBL=-999
      DO JFLD=1,KPHY
        IF     (NPHYFPB.GT.0.AND.JFLD.LE.NPHYFPB) THEN
          CLP=CNAMPDS(NFLDFPP(JFLD))
        ELSEIF (NCFUFPB.GT.0.AND.
     &   JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB) THEN
          CLP=CNAMCDS(NFLDFPP(JFLD))
          IF     (CLP.EQ.CNCUSS) THEN
            IUSS=JFLD
          ELSEIF (CLP.EQ.CNCVSS) THEN
            IVSS=JFLD
          ELSEIF (CLP.EQ.CNCUGW) THEN
            IUGW=JFLD
          ELSEIF (CLP.EQ.CNCVGW) THEN
            IVGW=JFLD
          ELSEIF (CLP.EQ.CNCCVU) THEN
            IUCV=JFLD
          ELSEIF (CLP.EQ.CNCCVV) THEN
            IVCV=JFLD
          ENDIF
        ELSEIF (NXFUFPB.GT.0.AND.JFLD.GT.NPHYFPB+NCFUFPB) THEN
          CLP=CNAMXDS(NFLDFPP(JFLD))
          IF     (CLP.EQ.CNX10U) THEN
            IU10=JFLD
          ELSEIF (CLP.EQ.CNX10V) THEN
            IV10=JFLD
          ELSEIF (CLP.EQ.CNXCVU) THEN
            IUXC=JFLD
          ELSEIF (CLP.EQ.CNXCVV) THEN
            IVXC=JFLD
          ELSEIF (CLP.EQ.CNXTUU) THEN
            IUTU=JFLD
          ELSEIF (CLP.EQ.CNXTUV) THEN
            IVTU=JFLD
          ELSEIF (CLP.EQ.CNXGDU) THEN
            IUGD=JFLD
          ELSEIF (CLP.EQ.CNXGDV) THEN
            IVGD=JFLD
          ELSEIF (CLP.EQ.CNXUBL) THEN
            IUBL=JFLD
          ELSEIF (CLP.EQ.CNXVBL) THEN
            IVBL=JFLD
          ENDIF
        ENDIF
      ENDDO

      IF (IUSS.GT.0.AND.IVSS.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUSS)=ZPHY(JFP,IUSS)*PGNYO(JFP)
     &     +ZPHY(JFP,IVSS)*PGNXO(JFP)
          PPHY(JFP,IVSS)=ZPHY(JFP,IVSS)*PGNYO(JFP)
     &     -ZPHY(JFP,IUSS)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUSS*IVSS.LT.0) THEN
        CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
      ENDIF
      IF (IUGW.GT.0.AND.IVGW.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUGW)=ZPHY(JFP,IUGW)*PGNYO(JFP)
     &     +ZPHY(JFP,IVGW)*PGNXO(JFP)
          PPHY(JFP,IVGW)=ZPHY(JFP,IVGW)*PGNYO(JFP)
     &     -ZPHY(JFP,IUGW)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUSS*IVSS.LT.0) THEN
        CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
      ENDIF
      IF (IUCV.GT.0.AND.IVCV.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUCV)=ZPHY(JFP,IUCV)*PGNYO(JFP)
     &     +ZPHY(JFP,IVCV)*PGNXO(JFP)
          PPHY(JFP,IVCV)=ZPHY(JFP,IVCV)*PGNYO(JFP)
     &     -ZPHY(JFP,IUCV)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUCV*IVCV.LT.0) THEN
        CALL ABOR1(' FPGEO : IUCV OR IVCV MISSING ')
      ENDIF
      IF (IU10.GT.0.AND.IV10.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IU10)=ZPHY(JFP,IU10)*PGNYO(JFP)
     &     +ZPHY(JFP,IV10)*PGNXO(JFP)
          PPHY(JFP,IV10)=ZPHY(JFP,IV10)*PGNYO(JFP)
     &     -ZPHY(JFP,IU10)*PGNXO(JFP)
        ENDDO
      ELSEIF (IU10*IV10.LT.0) THEN
        CALL ABOR1(' FPGEO : IU10 OR IV10 MISSING ')
      ENDIF
      IF (IUXC.GT.0.AND.IVXC.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUXC)=ZPHY(JFP,IUXC)*PGNYO(JFP)
     &     +ZPHY(JFP,IVXC)*PGNXO(JFP)
          PPHY(JFP,IVXC)=ZPHY(JFP,IVXC)*PGNYO(JFP)
     &     -ZPHY(JFP,IUXC)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUXC*IVXC.LT.0) THEN
        CALL ABOR1(' FPGEO : IUXC OR IVXC MISSING ')
      ENDIF
      IF (IUTU.GT.0.AND.IVTU.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUTU)=ZPHY(JFP,IUTU)*PGNYO(JFP)
     &     +ZPHY(JFP,IVTU)*PGNXO(JFP)
          PPHY(JFP,IVTU)=ZPHY(JFP,IVTU)*PGNYO(JFP)
     &     -ZPHY(JFP,IUTU)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUTU*IVTU.LT.0) THEN
        CALL ABOR1(' FPGEO : IUTU OR IVTU MISSING ')
      ENDIF
      IF (IUGD.GT.0.AND.IVGD.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUGD)=ZPHY(JFP,IUGD)*PGNYO(JFP)
     &     +ZPHY(JFP,IVGD)*PGNXO(JFP)
          PPHY(JFP,IVGD)=ZPHY(JFP,IVGD)*PGNYO(JFP)
     &     -ZPHY(JFP,IUGD)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUGD*IVGD.LT.0) THEN
        CALL ABOR1(' FPGEO : IUGD OR IVGD MISSING ')
      ENDIF
      IF (IUBL.GT.0.AND.IVBL.GT.0) THEN
        DO JFP=KST,KEND
          PPHY(JFP,IUBL)=ZPHY(JFP,IUBL)*PGNYO(JFP)
     &     +ZPHY(JFP,IVBL)*PGNXO(JFP)
          PPHY(JFP,IVBL)=ZPHY(JFP,IVBL)*PGNYO(JFP)
     &     -ZPHY(JFP,IUBL)*PGNXO(JFP)
        ENDDO
      ELSEIF (IUBL*IVBL.LT.0) THEN
        CALL ABOR1(' FPGEO : IUBL OR IVBL MISSING ')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPGEO
