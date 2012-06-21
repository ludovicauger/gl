      SUBROUTINE INCLI4


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMCT0   , ONLY : NQUAD    ,LRPOLE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,SVEG     ,
     &            SFCZ0    ,STHER    ,SALBN    ,SALBX    ,SRSMN    ,
     &            SRSMX    ,SZZ0U    ,SZZ0D

#ifdef DOC
!**** *INCLI4*

!     PURPOSE
!     -------

!     This routine calculates monthly climatological fields.

!**   INTERFACE
!     ---------

!     CALL INCLI4

!     METHOD
!     ------

!     This routine calculates 6 monthly fields :
!     - fraction of vegetation cover (1)
!     - g*cinetic roughness length   (2)
!     - albedo                       (3)
!     - leaf area index              (4)
!     - minimum surface resistance   (5)
!     - g*thermal roughness length   (6)
!     - g*cinetic roughness length : contribution from vegetation (7)
!     The target grid is a Gaussian grid with rotation of the pole and "Schmidt"
!     stretching as well as -if asked- reduction of the number of grid points
!     towards the pole of the final representation.
!     Input data are global, and coming from units 11 to 15 :
!     - fraction of vegetation cover                (file veg_GL, unit 11)
!     - roughness length of vegetation              (file z0v_Gl, unit 12)
!     - albedo of vegetation                        (file alv_Gl, unit 13)
!     - leaf area index                             (file lai_GL, unit 14)
!     - minimum surface resistance                  (file rsm_GL, unit 15)
!     or from fixed climatological fields :
!     - maximum vegetation fraction        (initial value of 1)
!     - bare ground albedo (complementary) (------- ----- -- 2)
!     - g*roughness length of topography   (------- ----- -- 3)
!     - land use type
!     Fields are calculated with a mask, taking into account missing data.
!     A 4-point interpolation operator is used for all fields. The values on
!     the Gaussian grid are the averages of the values in the boxes (a box is
!     a part of the subgrid corresponding to a point of the Gaussian grid).
!     Ln(z0) and LAI/Rsmin are interpolated rather than z0 and Rsmin.
!     The fraction of vegetation cover is weighted by the fraction of land.
!     Vegetation characteristics are taken into account only as long as the
!     fraction of vegetation cover keeps significant.
!     The ratio of thermal to cinetic roughness length is fixed to 1/10 .
!     Coherence between fields computed in INCLI1,INCLI2,INCLI3 and INCLI4 is
!     checked. The output fields are added to or modified in the ARPEGE file.

!     EXTERNALS
!     ---------

!     GEO923
!     INTER8
!     INTER10
!     POLADD
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN
!     ABOR1
!     CHK923

!     AUTHORS
!     -------

!     D. Giard 97-03-13  from INCLIC and INCLICM

!     MODIFICATIONS
!     -------------
!     D. Giard 97-10-16 roughness length from vegetation and urbanisation
!     E. Bazile 98-03-04 : Use the final land-sea mask in EINTER10
!     P. Le Moigne 98-06-09 : optimization under LIEEE switch
 
#endif
      IMPLICIT LOGICAL(L)
#ifdef DOC
! JPNVAR + 2: number of fields to be derived (monthly surface characteristics)
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif
      PARAMETER(JPNVAR=5,JPBX=2,JPBY=2)


      REAL ZVEG(NDATX,NDATY),ZZ0V(NDATX,NDATY),ZALV(NDATX,NDATY)
     &    ,ZLAI(NDATX,NDATY),ZRSM(NDATX,NDATY)
      REAL ZRES((NDGL+2)*NDLON,-2:JPNVAR+2)
      REAL ZLSR((NDGL+2)*NDLON)
      REAL ZFLD(NDATX+2*JPBX,NDATY+2*JPBY,JPNVAR,2)
     &    ,ZCMP((NDGL+2)*NDLON,JPNVAR,2),ZCMS((NDGL+2)*NDLON,JPNVAR,2)
     &    ,ZBO(NDGL+1),ZLONG(NDGL),ZMU((NDGL+2)*NDLON),ZSLA(NDGL*NPINT)
     &    ,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
      REAL ,ALLOCATABLE :: ZAUX(:)
      INTEGER INIP(NDGL+2)
      CHARACTER CLPREF(-2:JPNVAR+2)*8,CLSUFF(-2:JPNVAR+2)*12
      CHARACTER CLNOMC*16,CLNOMF*10,CLFORM*12

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Dimensions for data and interpolation.

      ICO=NPINT*NPINT
      IJQ=NDGL*NPINT
      IIQ=NDLON*NPINT
      ILEN=NDGL*NDLON
      ILENT=(NDGL+2)*NDLON
      IDATX=NDATX+2*JPBX
      IDATY=NDATY+2*JPBY
      ILEND=IDATX*IDATY
      IFSL = 0
      IPPO=NLOEN(1)

!     1.2 Type of data files.

      IF (LIEEE) THEN
        CLFORM='UNFORMATTED'
      ELSE
        CLFORM='FORMATTED'
      ENDIF

!     1.3 Model grid.

      ILENE=0
      CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     ------------------------------------------------------------------

!     2. READING DATA.
!        -------------

      IF (LIEEE) THEN
        ALLOCATE (ZAUX(NDATX*NDATY))
      ENDIF

!    2.1 Datasets

      OPEN(UNIT=11,FILE='veg_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(11)ZAUX
        DO JJ=1,NDATY
          DO J=1,NDATX
            IZ=J+(JJ-1)*NDATX
            ZVEG(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(11,*) ((ZVEG(J,JJ),J=1,NDATX),JJ=1,NDATY)
      ENDIF
      CLOSE(11) 

      OPEN(UNIT=12,FILE='z0v_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(12)ZAUX
        DO JJ=1,NDATY
          DO J=1,NDATX
            IZ=J+(JJ-1)*NDATX
            ZZ0V(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(12,*) ((ZZ0V(J,JJ),J=1,NDATX),JJ=1,NDATY)
      ENDIF
      CLOSE(12) 

      OPEN(UNIT=13,FILE='alv_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(13)ZAUX
        DO JJ=1,NDATY
          DO J=1,NDATX
            IZ=J+(JJ-1)*NDATX
            ZALV(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(13,*) ((ZALV(J,JJ),J=1,NDATX),JJ=1,NDATY)
      ENDIF
      CLOSE(13) 

      OPEN(UNIT=14,FILE='lai_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(14)ZAUX
        DO JJ=1,NDATY
          DO J=1,NDATX
            IZ=J+(JJ-1)*NDATX
            ZLAI(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(14,*) ((ZLAI(J,JJ),J=1,NDATX),JJ=1,NDATY)
      ENDIF
      CLOSE(14) 

      OPEN(UNIT=15,FILE='rsm_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(15)ZAUX
        DO JJ=1,NDATY
          DO J=1,NDATX
            IZ=J+(JJ-1)*NDATX
            ZRSM(J,JJ)=ZAUX(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(15,*) ((ZRSM(J,JJ),J=1,NDATX),JJ=1,NDATY)
      ENDIF
      CLOSE(15) 

      IF (LIEEE) THEN
        DEALLOCATE (ZAUX)
      ENDIF

!    2.2 Arpege file (land use type, initial values for some fields)

      INUM=3
      IREP=0
      IARI=0
      IARP=27
      IMES=1
      CLNOMF='Const.Clim'
      CLNOMC='Const.Clim.Surfa'
      LLIMST=.TRUE.

      IINF=-1
      ZEPS=1.E-10
      LLPOLE=.TRUE. 

      INIV=0
      LLCOSP=.FALSE.

      CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &            IMES,IARP,IARI,CLNOMC)
      CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &           NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &           LRPOLE,NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
      IF (.NOT.LLPOLE) CALL ABOR1(' CLIM. FILES MUST HAVE POLES !')

      CLSUFF(-2)='PROP.URBANIS'
      CLSUFF(-1)='PROP.TERRE  '
      CLSUFF( 0)='IND.VEG.DOMI'
      CLSUFF( 1)='PROP.VEGETAT'
      CLSUFF( 2)='Z0.FOIS.G   '
      CLSUFF( 3)='ALBEDO      '
      DO J=-2,3
        CLPREF(J)='SURF    '
        CALL FACILE(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
      ENDDO
      CALL FACILE(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZLSR,LLCOSP)
      DO J=1,ILENT
         ZLSR(J)=1.-ZLSR(J)
      ENDDO

!     ------------------------------------------------------------------

!     3. INTERPOLATION OF FIELDS.
!     ---------------------------


!     3.1 Definition of masks and fields

      LLNOVEG=.FALSE.
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IX=J -JPBX
          IY=JJ-JPBY
!  Vegetation fraction
          IF (ZVEG(IX,IY).LE.SMANQ) THEN
            ZFLD(J,JJ,1,1)= 1.
          ELSE
            ZFLD(J,JJ,1,1)= 0.
          ENDIF
          ZFLD(J,JJ,1,2)= ZVEG(IX,IY)
          LLNOVEG= ZVEG(IX,IY).LT.SVEG
!  Roughness length
          IF ( LLNOVEG .OR. (ZZ0V(IX,IY).LT.ZEPS) ) THEN
            ZFLD(J,JJ,2,1)= 1.
            ZFLD(J,JJ,2,2)= SMANQ -1.
          ELSE
            ZFLD(J,JJ,2,1)= 0.
            ZFLD(J,JJ,2,2)= LOG(ZZ0V(IX,IY))
          ENDIF
!  Albedo
          IF ( LLNOVEG .OR. (ZALV(IX,IY).LE.SMANQ) ) THEN
            ZFLD(J,JJ,3,1)= 1.
          ELSE
            ZFLD(J,JJ,3,1)= 0.
          ENDIF
          ZFLD(J,JJ,3,2)= ZALV(IX,IY)
!  Leaf area index and minimum surface resistance
          IF ( LLNOVEG .OR.
     &     (ZLAI(IX,IY).LE.SMANQ) .OR. (ZRSM(IX,IY).LT.ZEPS) ) THEN
            ZFLD(J,JJ,4,1)= 1.
            ZFLD(J,JJ,5,1)= 1.
            ZFLD(J,JJ,4,2)= SMANQ -1.
            ZFLD(J,JJ,5,2)= SMANQ -1.
          ELSE
            ZFLD(J,JJ,4,1)= 0.
            ZFLD(J,JJ,5,1)= 0.
            ZFLD(J,JJ,4,2)= ZLAI(IX,IY)
            ZFLD(J,JJ,5,2)= ZLAI(IX,IY)/ZRSM(IX,IY)
          ENDIF
        ENDDO
      ENDDO

!     3.2 Interpolation of masks (missing or suspect data)

      IFLD=JPNVAR
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,ICO,IJQ,IIQ,
     &            NLOEN(1),ILENT,ZCMP(1,1,1),ZFLD(1,1,1,1),
     &            ZSLA,ZSLO,ZCLO)

!     3.3 Interpolation of fields, each with its own mask

      IFLD=1
      DO J=1,JPNVAR
        CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,ICO,IJQ,
     &   IIQ,
     &   NLOEN(1),ILENT,ZCMP(1,J,2),ZCMS(1,J,2),ZFLD(1,1,J,2),
     &   ZSLA,ZSLO,ZCLO,ZFLD(1,1,J,1),ZCMP(1,J,1),ZLSR(IPPO+1),
     &   ZCMS(1,J,1),SMASK)
      ENDDO

!     3.4 Addition of polar values

      IFLD=2*JPNVAR
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP,SMASK)
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMS,SMASK)

!     3.5 Modification (1-3) or creation (4-6) of ARPEGE fields

      DO J=1,ILENI

!  First define initial value

!  Vegetation fraction
        IF (ZCMP(J,1,2).LE.SMANQ) THEN
          ZV= ZCMS(J,1,2)
        ELSE
          ZV= ZCMP(J,1,2)
        ENDIF
        ZVI= MAX(0.,MIN(1.,ZV))
        ZV= MIN(ZRES(J,1),ZVI*ZRES(J,-1))
!  Roughness length
        IF (ZCMP(J,2,2).LE.SMANQ) THEN
          Z0= ZCMS(J,2,2)
        ELSE
          Z0= ZCMP(J,2,2)
        ENDIF
        Z0= EXP(Z0)
!  Albedo
        IF (ZCMP(J,3,2).LE.SMANQ) THEN
          ZA= ZCMS(J,3,2)
        ELSE
          ZA= ZCMP(J,3,2)
        ENDIF
        ZA= MAX(0.,ZA)
!  Leaf area index
        IF (ZCMP(J,4,2).LE.SMANQ) THEN
          ZL= ZCMS(J,4,2)
        ELSE
          ZL= ZCMP(J,4,2)
        ENDIF
        ZL= MAX(0.,ZL)
!  Minimum surface resistance
        IF (ZCMP(J,5,2).LE.SMANQ) THEN
          ZR= ZCMS(J,5,2)
        ELSE
          ZR= ZCMP(J,5,2)
        ENDIF
        ZR= ZL/MAX(ZR,ZEPS)

!  Set values over sea (no vegetation, albedo and roughness unchanged)

        IV= NINT(ZRES(J,0))
        IF (IV.EQ.NTPMER) THEN
          ZRES(J,1)= 0.
          ZRES(J,4)= 0.
          ZRES(J,5)= SRSMX
          ZRES(J,6)= ZRES(J,2)
          ZRES(J,7)= 0.
        ELSE

!  Correct if vegetation cover is not significant

          IF ((IV.EQ.NTPGLA).OR.(ZVI.LT.SVEG)) THEN
            ZV= 0. 
            Z0= 0. 
            ZA= 0. 
            ZL= 0. 
            ZR= SRSMX
          ENDIF

!  Residual roughness length :
!  contributions from vegetation, urban areas and desert ; scaling

          ZU= MAX(0.,MIN(1.-ZV,ZRES(J,-2)))
          Z0= SFCZ0*RG*( ZV*Z0 + ZU*SZZ0U + (1.-ZU-ZV)*SZZ0D )

!  Final values

          ZRES(J,1)= ZV
          ZRES(J,2)= SQRT(ZRES(J,2)**2 + Z0**2)
          ZRES(J,3)= MIN(SALBX,MAX(SALBN,(1.-ZV)*ZRES(J,3)+ZV*ZA))
          ZRES(J,4)= ZL
          ZRES(J,5)= MIN(SRSMX,MAX(SRSMN,ZR))
          ZRES(J,6)= ZRES(J,2)*STHER
          ZRES(J,7)= Z0
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!     4. WRITING FIELDS IN ARPEGE FILE, THEN CHECKING.
!     -----------


      CLPREF(4)='SURF    '
      CLPREF(5)='SURF    '
      CLPREF(6)='SURF    '
      CLPREF(7)='SURF    '
      CLSUFF(4)='IND.FOLIAIRE'
      CLSUFF(5)='RESI.STO.MIN'
      CLSUFF(6)='GZ0.THERM   '
      CLSUFF(7)='Z0VEG.FOIS.G'

      DO J=1,JPNVAR+2
        CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
      ENDDO

      CALL CHK923(INUM)

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INCLI4
