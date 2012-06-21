      SUBROUTINE FPGEO(KST,KEND,KFPROMA,PGNXO,PGNYO,PGMO,KFIELDS,PROW,
     &                 KFLDROW,CDCONF,LD3D,CD2,CD3)


      USE YOMAFN   , ONLY : CNU      ,CNV      ,CNVOR    ,CNDIV    ,
     &            CNABS    ,CNSTD    ,CNSHD    ,CNSU1    ,CNSU2    ,
     &            CNCUSS   ,CNCVSS   ,CNCUGW   ,CNCVGW   ,CNCCVU   ,
     &            CNCCVV   ,CNX10U   ,CNX10V   ,CNXCVU   ,CNXCVV   ,
     &            CNXTUU   ,CNXTUV   ,CNXGDU   ,CNXGDV   ,CNXUBL   ,
     &            CNXVBL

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
!       INPUT : 
!     KST    : first output point in row
!     KEND   : last output point in row
!     KFPROMA: length of the output subrow
!     PGNXO  : output X-component of rotation matrix devided by map factor
!     PGNYO  : output Y-component of rotation matrix devided by map factor
!     PGMO   : output map factor **2
!     KFIELDS: number of fields to treat
!     KFLDROW: max. number of fields in row
!     CDCONF : configuration of work
!     LD3D   : .TRUE. if the field is 3D ; else 2D
!     CD2    : name of 2D field
!     CD3    : name of 3D field
!       INPUT/OUTPUT : 
!     PROW   : modified output row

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
!        R. El Khatib : 98-09-18 CDCONF rather than KFIELDS/KFIELDS
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER,   INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KFLDROW
      REAL,      INTENT(IN) :: PGNXO(KFPROMA), PGNYO(KFPROMA)
      REAL,      INTENT(IN) :: PGMO(KFPROMA)
      LOGICAL,   INTENT(IN) :: LD3D(KFIELDS)
      CHARACTER, INTENT(IN) :: CD2(KFIELDS)*16, CD3(KFIELDS)*12,CDCONF 

      REAL,   INTENT(INOUT) :: PROW(KFPROMA,KFLDROW)

      REAL ZROW(KFPROMA,KFLDROW)

!     ZROW   : provisional copy of PROW
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      ZROW(KST:KEND,1:KFIELDS)=PROW(KST:KEND,1:KFIELDS)


      IF (CDCONF.NE.'P') THEN

!*       2. DYNAMICS
!           --------

!       Locate vectors components : count U and V
        IWNDU=0
        IWNDV=0
        IJETU=0
        IJETV=0
        DO JF=1,KFIELDS
          IF (LD3D(JF)) THEN
            IF (CD3(JF).EQ.CNU) THEN
              IWNDU=IWNDU+1
            ELSEIF(CD3(JF).EQ.CNV) THEN
              IWNDV=IWNDV+1
            ENDIF
          ELSE
            IF(CD2(JF).EQ.CNSU1) THEN
              IJETU=IJETU+1
            ELSEIF(CD2(JF).EQ.CNSU2) THEN
              IJETV=IJETV+1
            ENDIF
          ENDIF
        ENDDO
        IF (IWNDU.NE.IWNDV) THEN
          CALL ABOR1(' FPGEO : U OR V MISSING ')
        ELSE
          ILEVWND=IWNDU
        ENDIF
        IF (IJETU.NE.IJETV) THEN
          CALL ABOR1(' FPGEO : U JET OR V JET MISSING ')
        ELSE
          ILEVJET=IJETU
        ENDIF

!       Loop to modify fields : 
        DO JF=1,KFIELDS
          IF (LD3D(JF)) THEN
            IF ((CD3(JF).EQ.CNSTD).OR.(CD3(JF).EQ.CNSHD).OR.
     &          (CD3(JF).EQ.CNVOR).OR.(CD3(JF).EQ.CNDIV).OR.
     &          (CD3(JF).EQ.CNABS)) THEN
              PROW(KST:KEND,JF)=ZROW(KST:KEND,JF)*PGMO(KST:KEND)
            ELSEIF (CD3(JF).EQ.CNU) THEN
              IU=JF
              IV=JF+ILEVWND
              PROW(KST:KEND,JF)=ZROW(KST:KEND,IU)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IV)*PGNXO(KST:KEND)
            ELSEIF (CD3(JF).EQ.CNV) THEN
              IV=JF
              IU=JF-ILEVWND
              PROW(KST:KEND,JF)=ZROW(KST:KEND,IV)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IU)*PGNXO(KST:KEND)
            ENDIF
          ELSE
            IF (CD2(JF).EQ.CNSU1) THEN
              IU=JF
              IV=JF+ILEVJET
              PROW(KST:KEND,JF)=ZROW(KST:KEND,IU)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IV)*PGNXO(KST:KEND)
            ELSEIF (CD2(JF).EQ.CNSU2) THEN
              IV=JF
              IU=JF-ILEVJET
              PROW(KST:KEND,JF)=ZROW(KST:KEND,IV)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IU)*PGNXO(KST:KEND)
            ENDIF
          ENDIF
        ENDDO

      ELSE

!*       3. PHYSICS
!           -------

!       Locate vectors components : 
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
        IUAN=-999
        IVAN=-999
        DO JF=1,KFIELDS
          IF     (CD2(JF).EQ.CNCUSS) THEN
            IUSS=JF
          ELSEIF (CD2(JF).EQ.CNCVSS) THEN
            IVSS=JF
          ELSEIF (CD2(JF).EQ.CNCUGW) THEN
            IUGW=JF
          ELSEIF (CD2(JF).EQ.CNCVGW) THEN
            IVGW=JF
          ELSEIF (CD2(JF).EQ.CNCCVU) THEN
            IUCV=JF
          ELSEIF (CD2(JF).EQ.CNCCVV) THEN
            IVCV=JF
          ELSEIF (CD2(JF).EQ.CNX10U) THEN
            IU10=JF
          ELSEIF (CD2(JF).EQ.CNX10V) THEN
            IV10=JF
          ELSEIF (CD2(JF).EQ.CNXCVU) THEN
            IUXC=JF
          ELSEIF (CD2(JF).EQ.CNXCVV) THEN
            IVXC=JF
          ELSEIF (CD2(JF).EQ.CNXTUU) THEN
            IUTU=JF
          ELSEIF (CD2(JF).EQ.CNXTUV) THEN
            IVTU=JF
          ELSEIF (CD2(JF).EQ.CNXGDU) THEN
            IUGD=JF
          ELSEIF (CD2(JF).EQ.CNXGDV) THEN
            IVGD=JF
          ELSEIF (CD2(JF).EQ.CNXUBL) THEN
            IUBL=JF
          ELSEIF (CD2(JF).EQ.CNXVBL) THEN
            IVBL=JF
          ELSEIF (CD2(JF).EQ.'SURF.U.ANISO.DIR') THEN
            IUAN=JF
          ELSEIF (CD2(JF).EQ.'SURF.V.ANISO.DIR') THEN
            IVAN=JF
          ENDIF
        ENDDO
        
        IF (IUSS.GT.0.AND.IVSS.GT.0) THEN
            PROW(KST:KEND,IUSS)=ZROW(KST:KEND,IUSS)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVSS)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVSS)=ZROW(KST:KEND,IVSS)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUSS)*PGNXO(KST:KEND)
        ELSEIF (IUSS*IVSS.LT.0) THEN
          CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
        ENDIF
        IF (IUGW.GT.0.AND.IVGW.GT.0) THEN
            PROW(KST:KEND,IUGW)=ZROW(KST:KEND,IUGW)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVGW)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVGW)=ZROW(KST:KEND,IVGW)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUGW)*PGNXO(KST:KEND)
        ELSEIF (IUSS*IVSS.LT.0) THEN
          CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
        ENDIF
        IF (IUCV.GT.0.AND.IVCV.GT.0) THEN
            PROW(KST:KEND,IUCV)=ZROW(KST:KEND,IUCV)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVCV)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVCV)=ZROW(KST:KEND,IVCV)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUCV)*PGNXO(KST:KEND)
        ELSEIF (IUCV*IVCV.LT.0) THEN
          CALL ABOR1(' FPGEO : IUCV OR IVCV MISSING ')
        ENDIF
        IF (IU10.GT.0.AND.IV10.GT.0) THEN
            PROW(KST:KEND,IU10)=ZROW(KST:KEND,IU10)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IV10)*PGNXO(KST:KEND)
            PROW(KST:KEND,IV10)=ZROW(KST:KEND,IV10)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IU10)*PGNXO(KST:KEND)
        ELSEIF (IU10*IV10.LT.0) THEN
          CALL ABOR1(' FPGEO : IU10 OR IV10 MISSING ')
        ENDIF
        IF (IUXC.GT.0.AND.IVXC.GT.0) THEN
            PROW(KST:KEND,IUXC)=ZROW(KST:KEND,IUXC)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVXC)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVXC)=ZROW(KST:KEND,IVXC)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUXC)*PGNXO(KST:KEND)
        ELSEIF (IUXC*IVXC.LT.0) THEN
          CALL ABOR1(' FPGEO : IUXC OR IVXC MISSING ')
        ENDIF
        IF (IUTU.GT.0.AND.IVTU.GT.0) THEN
            PROW(KST:KEND,IUTU)=ZROW(KST:KEND,IUTU)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVTU)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVTU)=ZROW(KST:KEND,IVTU)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUTU)*PGNXO(KST:KEND)
        ELSEIF (IUTU*IVTU.LT.0) THEN
          CALL ABOR1(' FPGEO : IUTU OR IVTU MISSING ')
        ENDIF
        IF (IUGD.GT.0.AND.IVGD.GT.0) THEN
            PROW(KST:KEND,IUGD)=ZROW(KST:KEND,IUGD)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVGD)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVGD)=ZROW(KST:KEND,IVGD)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUGD)*PGNXO(KST:KEND)
        ELSEIF (IUGD*IVGD.LT.0) THEN
          CALL ABOR1(' FPGEO : IUGD OR IVGD MISSING ')
        ENDIF
        IF (IUBL.GT.0.AND.IVBL.GT.0) THEN
            PROW(KST:KEND,IUBL)=ZROW(KST:KEND,IUBL)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVBL)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVBL)=ZROW(KST:KEND,IVBL)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUBL)*PGNXO(KST:KEND)
        ELSEIF (IUBL*IVBL.LT.0) THEN
          CALL ABOR1(' FPGEO : IUBL OR IVBL MISSING ')
        ENDIF
        IF (IUAN.GT.0.AND.IVAN.GT.0) THEN
            PROW(KST:KEND,IUAN)=ZROW(KST:KEND,IUAN)*PGNYO(KST:KEND)
     &                         +ZROW(KST:KEND,IVAN)*PGNXO(KST:KEND)
            PROW(KST:KEND,IVAN)=ZROW(KST:KEND,IVAN)*PGNYO(KST:KEND)
     &                         -ZROW(KST:KEND,IUAN)*PGNXO(KST:KEND)
        ELSEIF (IUAN*IVAN.LT.0) THEN
          CALL ABOR1(' FPGEO : IUAN OR IVAN MISSING ')
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPGEO
