      SUBROUTINE MODGRIN(KFIELDS,KMAXFI,KPAR,KIND,LDCPOLE,PFPDGG)

!**** *MODGRIN*  - Modify the gridpoint fields retrieved from MARS

!     Purpose.
!     --------
!          To apply some modifications to the grid-point fields
!          retrieved from MARS to adapt to IFS conventions.
!**   Interface.
!     ----------
!        *CALL* *MODGRIN(...)*

!        Explicit arguments : KFIELDS - number of fields
!        -------------------- KMAXFI  - maximum number fo fields
!                             KPAR    - GRIB codes for fields
!                             KIND    - position of row 1
!                             LDCPOLE - if .T. compute pole values
!                             PFPDGG  - array containing fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From CPREP1)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL
      USE YOMDPHY  , ONLY : NGPP     ,NVSF     ,NVCLIP
      USE YOMCT0   , ONLY : LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOEN    ,NBDYSZ
      USE YOMGRB   , ONLY : NGRBSTL1 ,NGRBSWL1 ,NGRBSD   ,NGRBSDOR ,
     &            NGRBSTL2 ,NGRBSWL2 ,NGRBLSM  ,NGRBSR   ,NGRBSTL3 ,
     &            NGRBSWL3 ,NGRBSRC  ,NGRBSKT  ,NGRBSTL4 ,NGRBSWL4

      IMPLICIT LOGICAL (L)

      PARAMETER(JPEDIM=12)
      REAL PFPDGG(NBDYSZ,NGPP+NVSF+NVCLIP+JPEDIM)
      INTEGER KPAR(NGPP+NVSF+NVCLIP+JPEDIM)

!     ------------------------------------------------------------------


!*       1.    MODIFICATIONS TO FIELDS
!              -----------------------


!*    1.2   SET SURFACE EMISSIVITY (FAKE GRIB CODE=17)
      KFIELDS=KFIELDS+1
      IF(KFIELDS.GT.KMAXFI) THEN
        WRITE(NULOUT,*) ' KFIELDS GT KMAXFI '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      KPAR(KFIELDS)=17
      DO JROF=1,NBDYSZ
        PFPDGG(JROF,KFIELDS)=0.995
      ENDDO

!*    1.3   ODD SCALINGS
      ZD1=0.07
      ZD2=0.21
      ZD3=0.72
      ZD4=1.89
      DO JFLD=1,KFIELDS
        IPARAM=KPAR(JFLD)
        IF    (IPARAM.EQ.NGRBSWL1) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSD  ) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSWL2) THEN
          ZSCALE=1000.0*ZD2/ZD1
        ELSEIF(IPARAM.EQ.NGRBSR  ) THEN
          ZSCALE=RG
        ELSEIF(IPARAM.EQ.NGRBSWL3) THEN
          ZSCALE=1000.0*ZD3/ZD1
        ELSEIF(IPARAM.EQ.NGRBSRC ) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSWL4) THEN
          ZSCALE=1000.0*ZD4/ZD1
        ELSEIF(IPARAM.EQ.NGRBSDOR) THEN
          ZSCALE=RG
        ELSE
          ZSCALE=1.0
        ENDIF

        DO JROF=1,NBDYSZ
          PFPDGG(JROF,JFLD)=ZSCALE*PFPDGG(JROF,JFLD)
        ENDDO
      ENDDO

      IND=KIND
      DO JGL=1,NDGL
        IND=IND+NLOEN(JGL)
      ENDDO
      INDS=IND-NLOEN(NDGL)
      

!*    1.4   MODIFICATIONS DEPENDENT ON LAND SEA MASK
      ILSM=ISRCHEQ(KFIELDS,KPAR,1,NGRBLSM)
      IF(ILSM.GT.KFIELDS) THEN
        WRITE(NULOUT,*) ' LAND-SEA MASK NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ITSK=ISRCHEQ(KFIELDS,KPAR,1,NGRBSKT)
      IF(ITSK.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SKIN TEMPERATURE NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ITSA1=ISRCHEQ(KFIELDS,KPAR,1,NGRBSTL1)
      IF(ITSA1.GT.KFIELDS) THEN
        WRITE(NULOUT,*) ' SOIL TEMPERATURE 1 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ITSA2=ISRCHEQ(KFIELDS,KPAR,1,NGRBSTL2)
      IF(ITSA2.GT.KFIELDS) THEN
        WRITE(NULOUT,*) ' SOIL TEMPERATURE 2 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ITSA3=ISRCHEQ(KFIELDS,KPAR,1,NGRBSTL3)
      IF(ITSA3.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SOIL TEMPERATURE 3 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ITSA4=ISRCHEQ(KFIELDS,KPAR,1,NGRBSTL4)
      IF(ITSA4.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SOIL TEMPERATURE 4 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IWSK=ISRCHEQ(KFIELDS,KPAR,1,NGRBSRC)
      IF(IWSK.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SKIN WETNESS NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IWSA1=ISRCHEQ(KFIELDS,KPAR,1,NGRBSWL1)
      IF(IWSA1.GT.KFIELDS) THEN
        WRITE(NULOUT,*) ' SOIL WETNESS 1 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IWSA2=ISRCHEQ(KFIELDS,KPAR,1,NGRBSWL2)
      IF(IWSA2.GT.KFIELDS) THEN
        WRITE(NULOUT,*) ' SOIL WETNESS 2 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IWSA3=ISRCHEQ(KFIELDS,KPAR,1,NGRBSWL3)
      IF(IWSA3.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SOIL WETNESS 3 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IWSA4=ISRCHEQ(KFIELDS,KPAR,1,NGRBSWL4)
      IF(IWSA4.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SOIL WETNESS 4 NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      ISD=ISRCHEQ(KFIELDS,KPAR,1,NGRBSD)
      IF(ISD.GT.KFIELDS.AND.LECMWF) THEN
        WRITE(NULOUT,*) ' SNOW DEPTH NOT FOUND ON FILE '
        CALL ABOR1(' ERROR in MODGRIN')
      ENDIF
      IND=KIND
      DO JROF=1,NBDYSZ
        IF(PFPDGG(JROF,ILSM).LE.0.5) THEN
          IF(LECMWF) PFPDGG(JROF,ITSK) =PFPDGG(JROF,ITSA1)
          PFPDGG(JROF,ITSA2)=PFPDGG(JROF,ITSA1)
          IF(LECMWF) PFPDGG(JROF,ITSA3)=PFPDGG(JROF,ITSA1)
          IF(LECMWF) PFPDGG(JROF,ITSA4)=PFPDGG(JROF,ITSA1)
          IF(LECMWF) PFPDGG(JROF,IWSK) =0.
          PFPDGG(JROF,IWSA1)=0.
          PFPDGG(JROF,IWSA2)=0.
          IF(LECMWF) PFPDGG(JROF,IWSA3)=0.
          IF(LECMWF) PFPDGG(JROF,IWSA4)=0.
          IF(LECMWF) PFPDGG(JROF,ISD)  =0.
        ENDIF
      ENDDO

!*    1.5   COMPUTE POLE POINTS AS MEAN OF NEAREST ROW
      IF( .NOT.LMESSP )THEN
        IF(LDCPOLE) THEN
          DO JFLD=1,KFIELDS
            ZNP=0.0
            ZSP=0.0
            DO JLON=1,NLOEN(1)
              ZNP=ZNP+PFPDGG(JLON+NLOEN(1),JFLD)/NLOEN(1)
              ZSP=ZSP+PFPDGG(JLON+INDS,JFLD)/NLOEN(1)
            ENDDO
            DO JLON=1,NLOEN(1)
              PFPDGG(JLON,JFLD)=ZNP
              PFPDGG(JLON+INDS+NLOEN(NDGL),JFLD)=ZSP
            ENDDO
          ENDDO
        ENDIF
      ELSE
        IF(LDCPOLE) THEN
          CALL ABOR1 (' NOT PARALLELIZED CODE IN MODGRIN ')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MODGRIN
