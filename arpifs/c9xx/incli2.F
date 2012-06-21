      SUBROUTINE INCLI2


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMCT0   , ONLY : NQUAD    ,LRPOLE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCST   , ONLY : RG
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,SVEG     ,
     &            SFCZ0    ,SALBN    ,SALBX    ,SALBM    ,SALBG    ,
     &            SALBB    ,SEMIN    ,SEMIX    ,SEMIM    ,SEMIG    ,
     &            SEMIB    ,SDEPN    ,SDEPX    ,SARGN    ,SARGX    ,
     &            SSABN    ,SSABX    ,SZZ0M    ,SZZ0B    ,SZZ0U

#ifdef DOC
!**** *INCLI2*

!     PURPOSE
!     -------

!     This routine calculates fixed climatological fields.

!**   INTERFACE
!     ---------

!     CALL INCLI2

!     METHOD
!     ------

!     This routine calculates 8 fixed fields :
!     - dominant land use type
!     - bare ground albedo
!     - emissivity 
!     - maximum depth of the soil column
!     - percentage of clay
!     - percentage of sand
!     - useful depth of the soil column
!     - maximum vegetation fraction
!     The target grid is a Gaussian grid with rotation of the pole and "Schmidt"
!     stretching as well as -if asked- reduction of the number of grid points
!     towards the pole of the final representation.
!     Input data are global, and coming from units 11 to 18 :
!     - dominant land use type                          (file itp_GL, unit 11)
!     - bare ground albedo                              (file alb_GL, unit 12)
!     - emissivity                                      (file emi_GL, unit 13)
!     - hydrological depth of soil, corresponding percentages of clay and sand
!                        (files dps_GL, arg_GL, sab_GL units 14, 15, 16 resp.)
!     - max. vegetation cover along the annual cycle    (file vgx_GL, unit 17)
!     - root depth                                      (file dpr_GL, unit 18)
!     Fields are calculated with a mask, taking into account missing data. The
!     same mask is imposed for the following fields:
!     - bare ground albedo and emissivity
!     - hydrological depth of soil, percentages of clay and sand
!     Data over sea are assumed to be missing (undefined) for soil depth and
!     texture as well as for vegetation characteristics. The case of no missing
!     data (no mask) is considered for bare ground albedo and emissivity.
!     Information from the fraction of vegetation cover is used for root depth.
!     A 4-point interpolation operator is used for all fields. The values on
!     the Gaussian grid are the averages of the values in the boxes (a box is
!     a part of the subgrid corresponding to a point of the Gaussian grid).
!     The fraction of vegetation cover is weighted by the fraction of land.
!     The output fields are added to the ARPEGE file.

!     When old-fashioned fields are required (case LSOLV=.FALSE.), only the
!     following fields are computed or modified :
!     - albedo
!     - emissivity
!     - vegetation cover
!     - g*roughness length
!       (adding the contributions from urbanization and vegetation)

!     EXTERNALS
!     ---------

!     GEO923
!     INTER8
!     INTER10
!     POLADD
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN
!     ABOR1

!     AUTHORS
!     -------

!     D. Giard 97-03-13  from INCLIA and INCLIC

!     MODIFICATIONS
!     -------------
!      D. Giard 97-04-29 : sea-ice defined in INCLI3 now (monthly fields)
!               97-05-26 : old-fashioned fields
!               97-12-01 : maximum soil depth
!     E. Bazile 98-03-03 : Use the final land sea mask in INTER10
!     P. Le Moigne 98-06-09 : optimization under LIEEE switch

#endif
      IMPLICIT LOGICAL(L)
#ifdef DOC
! JPTYVE : number of land-use types, at least 2 : 1 -> sea or lake, 2 -> ice
! JPNFIX : number of fixed fields to be derived
! JPNF   : maximum number of fields to be interpolated together
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif
      PARAMETER(JPTYVE=4,JPNFIX=8,JPNF=MAX(JPTYVE,4),JPBX=2,JPBY=2)


      REAL,ALLOCATABLE :: ZFLD (:,:,:),ZITP(:)
      REAL,ALLOCATABLE :: ZAUX1(:),ZAUX2(:),ZAUX3(:)
      REAL ZRES((NDGL+2)*NDLON,-1:JPNFIX)
      REAL ZLSR((NDGL+2)*NDLON)
      REAL ZCMP((NDGL+2)*NDLON,JPNF),ZCMS((NDGL+2)*NDLON,JPNF)
     &    ,ZIVD(NDLON*NDGL),ZIVS(NDLON*NDGL)
     &    ,ZBO(NDGL+1),ZLONG(NDGL),ZMU((NDGL+2)*NDLON),ZSLA(NDGL*NPINT)
     &    ,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
      INTEGER INIP(NDGL+2),IPTS(JPTYVE)
      CHARACTER CLPREF(-1:JPNFIX+2)*8,CLSUFF(-1:JPNFIX+2)*12
      CHARACTER CLNOMC*16,CLNOMF*10,CLFORM*12

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Dimensions for data and interpolation.

      ICO=NPINT*NPINT
      INJQ=NDGL*NPINT
      INIQ=NDLON*NPINT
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

!     1.4 Names of ARPEGE fields

      DO J=-1,JPNFIX+2
        CLPREF(J)='SURF'
      ENDDO
      CLSUFF(-1)='PROP.TERRE  '
      CLSUFF( 0)='IND.TERREMER'
      CLSUFF( 1)='IND.VEG.DOMI'
      CLSUFF( 2)='ALBEDO.COMPL'
      CLSUFF( 3)='EMISSIVITE  '
      CLSUFF( 4)='EPAI.SOL.MAX'
      CLSUFF( 5)='PROP.ARGILE '
      CLSUFF( 6)='PROP.SABLE  '
      CLSUFF( 7)='PROP.VEG.MAX'
      CLSUFF( 8)='EPAIS.SOL   '
      CLSUFF( 9)='ALBEDO      '
      CLSUFF(10)='PROP.VEGETAT'
      IF (.NOT. LSOLV) THEN
        CLSUFF( 5)='Z0.FOIS.G   '
        CLSUFF( 6)='PROP.URBANIS'
      ENDIF

!     1.5 Open ARPEGE File and read land-sea mask and land fraction

      INUM=3
      IREP=0
      IARI=0
      IARP=10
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

      DO J=-1,0 
        CALL FACILE(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
      ENDDO
      DO J=1,ILENT
         ZLSR(J)=1.-ZRES(J,0)
      ENDDO
      IF (.NOT. LSOLV) THEN
        DO J=5,6
          CALL FACILE(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),
     &                LLCOSP)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!     2. DOMINANT LAND USE TYPE.
!        -----------------------

      IF (.NOT. LSOLV) GO TO 300 

!     2.1 Allocate temporary space

      ALLOCATE ( ZFLD (IDATX,IDATY,JPTYVE) )
      IF (LIEEE) THEN
        ALLOCATE ( ZITP (NDATX*NDATY) )
      ELSE
        ALLOCATE ( ZITP (NDATX) )
      ENDIF

!     2.2 Read data

      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          DO JT=1,JPTYVE
            ZFLD(J,JJ,JT)=0.
          ENDDO
        ENDDO
      ENDDO

      OPEN(UNIT=11,FILE='itp_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(11)ZITP
        DO JJ=1,NDATY
          IY=JJ+JPBY
          DO J=1,NDATX
            IX=J+JPBX
            IZ=J+(JJ-1)*NDATX
            ITP=NINT(ZITP(IZ))
            IF ((ITP.LE.0) .OR. (ITP.GT.JPTYVE))
     &       CALL ABOR1(' INCLI2 : INVALID LAND-USE TYPE ! -1-')
             ZFLD(IX,IY,ITP)=1.
          ENDDO
        ENDDO
      ELSE
        DO JJ=1,NDATY
          IY=JJ+JPBY
          READ(11,*) (ZITP(J),J=1,NDATX)
          DO J=1,NDATX
            IX=J+JPBX
            ITP=NINT(ZITP(J))
            IF ((ITP.LE.0) .OR. (ITP.GT.JPTYVE))
     &       CALL ABOR1(' INCLI2 : INVALID LAND-USE TYPE ! -1-')
            ZFLD(IX,IY,ITP)=1.
          ENDDO
        ENDDO
      ENDIF
      CLOSE(11)

!     2.3 Interpolation -> proportion of each type

      IFLD=JPTYVE
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &            ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,1),ZFLD(1,1,1),
     &            ZSLA,ZSLO,ZCLO)

!     2.4 Deallocate temporary space

      DEALLOCATE ( ZITP )
      DEALLOCATE ( ZFLD )

!     2.5 Determination of dominant and secondary types

      DO J=1,ILENE
        ZMAX1=0. 
        ZMAX2=0. 
        ZIVD(J)=0.
        ZIVS(J)=0.
        DO JT=1,JPTYVE
          IF (ZCMP(J,JT).GT.ZMAX1) THEN
            ZMAX1=ZCMP(J,JT)
            ZIVD(J)=REAL(JT)
          ENDIF
        ENDDO
        DO JT=1,JPTYVE
          IF ((ZCMP(J,JT).LT.ZMAX1).AND.(ZCMP(J,JT).GT.ZMAX2)) THEN
            ZMAX2=ZCMP(J,JT)
            ZIVS(J)=REAL(JT)
          ENDIF
        ENDDO
      ENDDO

!     2.6 Adjustment of the dominant type of vegetation and the land/sea index

      DO J=1,ILENE
        IVD=NINT(ZIVD(J))
        IVS=NINT(ZIVS(J))
        ITM=NINT(ZRES(J+IPPO,0))
! Water -> Dominant type must be 1 (sea or lake)
        IF (ITM.EQ.0) IVD=NTPMER
! Land / Dominant type is 1 -> take secondary type
        IF ((IVD.EQ.NTPMER).AND.(ITM.EQ.1)) THEN
          IVD=IVS
        ENDIF
! Land / -> research of a neighbour if
! No dominant type (0) or dominant type is 1 and no secondary type (0)
        IF (IVD.EQ.0) THEN
          IX=1
          IY=J+1
          IK=MAX(1,MIN(ILENE,IY))
          IVN=NINT(ZIVD(IK))
 262      IF ((IVN.NE.NTPMER).AND.(IVN.NE.0)) GO TO 263
          IX=SIGN(IABS(IX)+1,-IX)   
          IY=IY+IX
          IK=MAX(1,MIN(ILENE,IY))
          IVN=NINT(ZIVD(IK))
          GOTO 262
 263      IVD=IVN
          WRITE(NULOUT,FMT='(
     &     '' DOMINANT TYPE OF VEGET. FORCED TO'',I2,'', J='',I6)') IVD,
     &  J
        ENDIF
        ZIVD(J)=REAL(IVD)
      ENDDO

!     2.7 Addition of polar values

      IVN=0
      IVS=0
      DO JT=1,JPTYVE
        IPTS(JT)=0.
      ENDDO
      DO J=1,IPPO    
        IPTS(NINT(ZIVD(J)))=IPTS(NINT(ZIVD(J)))+1
      ENDDO
      IPMAX=0.
      DO JT=1,JPTYVE
        IF (IPTS(JT).GT.IPMAX) THEN
          IPMAX=IPTS(JT)
          IVN=JT
        ENDIF
        IPTS(JT)=0
      ENDDO
      DO J=ILENE-NLOEN(NDGL),ILENE
        IPTS(NINT(ZIVD(J)))=IPTS(NINT(ZIVD(J)))+1
      ENDDO
      IPMAX=0
      DO JT=1,JPTYVE
        IF (IPTS(JT).GT.IPMAX) THEN
          IPMAX=IPTS(JT)
          IVS=JT
        ENDIF
      ENDDO

!     2.8 ARPEGE field

      DO J=1,IPPO
        ZRES(J,1)=REAL(IVN)
      ENDDO
      DO J=IPPO+1,IPPO+ILENE
        ZRES(J,1)=ZIVD(J-IPPO)
      ENDDO
      DO J=IPPO+ILENE+1,IPPO+ILENE+NLOEN(NDGL)
        ZRES(J,1)=REAL(IVS)
      ENDDO

!     ------------------------------------------------------------------

!     3. BARE GROUND ALBEDO AND EMISSIVITY.
!        ----------------------------------

 300  CONTINUE

!     3.1 Allocate temporary space

      ALLOCATE ( ZFLD (IDATX,IDATY,3) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
        ALLOCATE (ZAUX2(NDATX*NDATY))
      ENDIF

!     3.2 Read data

      OPEN(UNIT=12,FILE='alb_GL',FORM=CLFORM)
      OPEN(UNIT=13,FILE='emi_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(12)ZAUX1 
        READ(13)ZAUX2
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1,NDATX
            IX=J+JPBX
            IZ=J+(JJ-1-JPBY)*NDATX
            ZFLD(IX,JJ,2)=ZAUX1(IZ)
            ZFLD(IX,JJ,3)=ZAUX2(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(12,*)
     &      ((ZFLD(J,JJ,2),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
        READ(13,*)
     &      ((ZFLD(J,JJ,3),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(12)
      CLOSE(13)

!     3.3 Define the mask (missing data)

      IMSK=0
      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (MIN(ZFLD(J,JJ,2),ZFLD(J,JJ,3)).LE.SMANQ) THEN
            ZFLD(J,JJ,1)=1.
            IMSK=IMSK+1
          ELSE
            ZFLD(J,JJ,1)=0.
          ENDIF
        ENDDO
      ENDDO

!     3.4 Interpolate mask and fields

      IF (IMSK.EQ.0) THEN
        WRITE(NULOUT,'(
     &  '' NO MASK FOR BARE GROUND ALBEDO AND EMISSIVITY !'')')
        IFLD=2
        CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &              ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,2),ZFLD(1,1,2),
     &              ZSLA,ZSLO,ZCLO)
      ELSEIF (IMSK.EQ.NDATX*NDATY) THEN
        CALL ABOR1(' INCLI2 : ALBEDO OR EMISSIVITY MISSING !')
      ELSE
        IFLD=1
        CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &              ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,1),ZFLD(1,1,1),
     &              ZSLA,ZSLO,ZCLO)
        IFLD=2
        CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &             ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,2),ZCMS(1,2),
     &             ZFLD(1,1,2),ZSLA,ZSLO,ZCLO,
     &             ZFLD(1,1,1),ZCMP(1,1),ZLSR(IPPO+1),ZCMS(1,1),SMASK)
      ENDIF

!     3.5 Deallocate temporary space

      DEALLOCATE ( ZFLD )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
        DEALLOCATE (ZAUX2)
      ENDIF

!     3.6 Add polar values

      IFLD=3
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP,SMASK)
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMS,SMASK)

!     3.7 Move to ARPEGE fields

      DO J=1,ILENI
        IF (MIN(ZCMP(J,2),ZCMP(J,3)).LE.SMANQ) THEN
          ZRES(J,2)=ZCMS(J,2)
          ZRES(J,3)=ZCMS(J,3)
        ELSE
          ZRES(J,2)=ZCMP(J,2)
          ZRES(J,3)=ZCMP(J,3)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!     4. DEPTH OF SOIL, PERCENTAGES OF CLAY AND SAND.
!        --------------------------------------------

      IF (.NOT. LSOLV) GO TO 500 

!     4.1 Allocate temporary space

      ALLOCATE ( ZFLD (IDATX,IDATY,4) )
      IF (LIEEE) THEN
        ALLOCATE (ZAUX1(NDATX*NDATY))
        ALLOCATE (ZAUX2(NDATX*NDATY))
        ALLOCATE (ZAUX3(NDATX*NDATY))
      ENDIF

!     4.2 Read data

      OPEN(UNIT=14,FILE='dps_GL',FORM=CLFORM)
      OPEN(UNIT=15,FILE='arg_GL',FORM=CLFORM)
      OPEN(UNIT=16,FILE='sab_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        READ(14)ZAUX1
        READ(15)ZAUX2
        READ(16)ZAUX3
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1,NDATX
            IX=J+JPBX
            IZ=J+(JJ-1-JPBY)*NDATX
            ZFLD(IX,JJ,2)=ZAUX1(IZ)
            ZFLD(IX,JJ,3)=ZAUX2(IZ)
            ZFLD(IX,JJ,4)=ZAUX3(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(14,*)
     &      ((ZFLD(J,JJ,2),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
        READ(15,*)
     &      ((ZFLD(J,JJ,3),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
        READ(16,*)
     &      ((ZFLD(J,JJ,4),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(14)
      CLOSE(15)
      CLOSE(16)

!     4.3 Define the mask (missing data)

      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (MIN(ZFLD(J,JJ,2),ZFLD(J,JJ,3),ZFLD(J,JJ,4)).LE.SMANQ) 
     &     THEN
            ZFLD(J,JJ,1)=1.
          ELSE
            ZFLD(J,JJ,1)=0.
          ENDIF
        ENDDO
      ENDDO

!     4.4 Interpolate mask and fields
      IFLD=1
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &            ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,1),ZFLD(1,1,1),
     &            ZSLA,ZSLO,ZCLO)

      IFLD=3
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &           ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,2),ZCMS(1,2),
     &           ZFLD(1,1,2),ZSLA,ZSLO,ZCLO,
     &           ZFLD(1,1,1),ZCMP(1,1),ZLSR(IPPO+1),ZCMS(1,1),SMASK)

!     4.5 Deallocate temporary space

      DEALLOCATE ( ZFLD )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
        DEALLOCATE (ZAUX2)
        DEALLOCATE (ZAUX3)
      ENDIF

!     4.6 Add polar values

      IFLD=4
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP,SMASK)
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMS,SMASK)

!     4.7 Move to ARPEGE fields

      DO J=1,ILENI
        IF (MIN(ZCMP(J,2),ZCMP(J,3),ZCMP(J,4)).LE.SMANQ) THEN
          ZRES(J,4)=ZCMS(J,2)
          ZRES(J,5)=ZCMS(J,3)
          ZRES(J,6)=ZCMS(J,4)
        ELSE
          ZRES(J,4)=ZCMP(J,2)
          ZRES(J,5)=ZCMP(J,3)
          ZRES(J,6)=ZCMP(J,4)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!     5. MAXIMUM VEGETATION COVER AND ROOT DEPTH / ROUGHNESS LENGTH.
!        -----------------------------------------------------------

 500  CONTINUE

!     5.1 Allocate temporary space

      ALLOCATE ( ZFLD (IDATX,IDATY,4) )
      IF (LIEEE) THEN
        ALLOCATE ( ZAUX1(NDATX*NDATY) )
        ALLOCATE ( ZAUX2(NDATX*NDATY) )
      ENDIF

!     5.2 Read data

      OPEN(UNIT=17,FILE='vgx_GL',FORM=CLFORM)
      IF (LSOLV) THEN
        OPEN(UNIT=18,FILE='dpr_GL',FORM=CLFORM)
      ELSE
        OPEN(UNIT=18,FILE='z0v_GL',FORM=CLFORM)
      ENDIF
      IF (LIEEE) THEN
        READ(17)ZAUX1
        READ(18)ZAUX2
        DO JJ=1+JPBY,NDATY+JPBY
          DO J=1,NDATX
            IX=J+JPBX
            IZ=J+(JJ-1-JPBY)*NDATX
            ZFLD(IX,JJ,2)=ZAUX1(IZ)
            ZFLD(IX,JJ,4)=ZAUX2(IZ)
          ENDDO
        ENDDO
      ELSE
        READ(17,*)
     &      ((ZFLD(J,JJ,2),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
        READ(18,*)
     &      ((ZFLD(J,JJ,4),J=1+JPBX,NDATX+JPBX),JJ=1+JPBY,NDATY+JPBY)
      ENDIF
      CLOSE(17)
      CLOSE(18)

!     5.3 Define the masks (missing data)

      DO JJ=JPBY+1,JPBY+NDATY
        DO J=JPBX+1,JPBX+NDATX
          IF (ZFLD(J,JJ,2).LE.SMANQ) THEN
            ZFLD(J,JJ,1)=1.
          ELSE
            ZFLD(J,JJ,1)=0.
          ENDIF
          IF ((ZFLD(J,JJ,4).LE.SMANQ) .OR. (ZFLD(J,JJ,2).LT.SVEG)) THEN
            ZFLD(J,JJ,3)=1.
          ELSE
            ZFLD(J,JJ,3)=0.
          ENDIF
        ENDDO
      ENDDO

!     5.4 Interpolate masks and fields
      IFLD=1
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &            ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,1),ZFLD(1,1,1),
     &            ZSLA,ZSLO,ZCLO)

      IFLD=1
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &           ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,2),ZCMS(1,2),
     &           ZFLD(1,1,2),ZSLA,ZSLO,ZCLO,
     &           ZFLD(1,1,1),ZCMP(1,1),ZLSR(IPPO+1),ZCMS(1,1),SMASK)

      IFLD=1
      CALL INTER8(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &            ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,3),ZFLD(1,1,3),
     &            ZSLA,ZSLO,ZCLO)

      IFLD=1
      CALL INTER10(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,
     &           ICO,INJQ,INIQ,NLOEN(1),ILENT,ZCMP(1,4),ZCMS(1,4),
     &           ZFLD(1,1,4),ZSLA,ZSLO,ZCLO,
     &           ZFLD(1,1,3),ZCMP(1,3),ZLSR(IPPO+1),ZCMS(1,3),SMASK)

!     5.5 Deallocate temporary space

      DEALLOCATE ( ZFLD )
      IF (LIEEE) THEN
        DEALLOCATE (ZAUX1)
        DEALLOCATE (ZAUX2)
      ENDIF

!     5.6 Add polar values

      IFLD=4
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMP,SMASK)
      ILENI=ILENE
      CALL POLADD(IFLD,IFSL,NDGL,ILENI,ILENT,NLOEN(1),INIP,ZCMS,SMASK)

!     5.7 Move to ARPEGE field (vegetation cover) and modify useful soil depth

      DO J=1,ILENI
        IF (ZCMP(J,2).LE.SMANQ) THEN
          ZV=ZCMS(J,2)
        ELSE
          ZV=ZCMP(J,2)
        ENDIF
        IF (ZCMP(J,4).LE.SMANQ) THEN
          ZD=ZCMS(J,4)
        ELSE
          ZD=ZCMP(J,4)
        ENDIF
        ZV=MAX(0.,MIN(1.,ZV))
        IF (LSOLV) THEN 
          IF (ZV.LT.SVEG) ZV= 0.
          ZRES(J,8)=ZV*MIN(ZD,ZRES(J,4))+(1.-ZV)*ZRES(J,4)
        ELSE
          ZRES(J,4)=MAX(0.,ZD)
        ENDIF
        ZRES(J,7)=ZV
      ENDDO

!     ------------------------------------------------------------------

!     6. FINAL CALCULATIONS AND WRITING.
!     ----------------------------------


!     6.1 Physical computations on the reduced Gaussian grid

!  New fields

      IF (LSOLV) THEN
        DO J=1,ILENI
          IV=NINT(ZRES(J,1))
!  Sea or lake
          IF (IV.EQ.NTPMER) THEN
            ZRES(J,2)=SALBM
            ZRES(J,3)=SEMIM
            ZRES(J,4)=SDEPX
            ZRES(J,5)=SARGN
            ZRES(J,6)=SSABN
            ZRES(J,7)=0.
            ZRES(J,8)=SDEPX
!  Ice
          ELSEIF (IV.EQ.NTPGLA) THEN
            ZRES(J,2)=SALBG
            ZRES(J,3)=SEMIG
            ZRES(J,4)=SDEPN
            ZRES(J,5)=SARGN
            ZRES(J,6)=SSABN
            ZRES(J,7)=0.
            ZRES(J,8)=SDEPN
!  Land
          ELSEIF ( (IV.GT.0) .AND. (IV.LE.JPTYVE) ) THEN
            ZRES(J,2)=MAX(SALBN,MIN(SALBX,ZRES(J,2))) 
            ZRES(J,3)=MAX(SEMIN,MIN(SEMIX,ZRES(J,3)))
            ZRES(J,4)=MAX(SDEPN,MIN(SDEPX,ZRES(J,4)))
            ZZARG=MAX(SARGN,MIN(SARGX,ZRES(J,5)))
            ZZSAB=MAX(SSABN,MIN(SSABX,ZRES(J,6)))
            ZSUM=MAX(100.,ZZARG+ZZSAB)/100.
            ZRES(J,5)=ZZARG/ZSUM
            ZRES(J,6)=ZZSAB/ZSUM
            ZRES(J,7)=ZRES(J,7)*ZRES(J,-1)
            ZRES(J,8)=MAX(SDEPN,MIN(ZRES(J,4),ZRES(J,8)))
          ELSE
            CALL ABOR1(' INCLI2 : INVALID LAND USE TYPE ! -2-')
          ENDIF
        ENDDO

!  Old fields

      ELSE
        ZFZ0=(SFCZ0*RG)**2
        DO J=1,ILENI
!  Sea or lake
          IF ( NINT(ZRES(J,0)).EQ.0 ) THEN
            IF (ZRES(J,2).LE..5*(SALBM+SALBB)) THEN
              ZRES(J,2)=SALBM
              ZRES(J,3)=SEMIM
              ZRES(J,5)=SZZ0M*RG
            ELSE
              ZRES(J,2)=SALBB
              ZRES(J,3)=SEMIB
              ZRES(J,5)=SZZ0B*RG
            ENDIF
            ZRES(J,7)=0.
!  Land
          ELSEIF ( NINT(ZRES(J,0)).EQ.1 ) THEN 
            ZRES(J,2)=MAX(SALBN,MIN(SALBX,ZRES(J,2)))
            ZRES(J,3)=MAX(SEMIN,MIN(SEMIX,ZRES(J,3)))
            ZZ0R=ZRES(J,7)*ZRES(J,4)**2 + ZRES(J,6)*SZZ0U**2
            ZRES(J,5)=SQRT(ZRES(J,5)**2 + ZFZ0*ZZ0R)
          ELSE
            CALL ABOR1(' INCLI2 : INVALID LAND USE TYPE ! -2-')
          ENDIF
        ENDDO
      ENDIF

!     6.2 Final writing on Arpege File

! Albedo (monthly) and bare ground albedo,
! vegetation fraction (monthly) and maximum vegetation fraction,
! are written as equal at this stage.

!  New fields
      IF (LSOLV) THEN 
        DO J=1,JPNFIX
          CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),
     &                LLCOSP)
        ENDDO
        CALL FAIENC(IREP,INUM,CLPREF( 9),INIV,CLSUFF( 9),ZRES(1,2),
     &              LLCOSP)
        CALL FAIENC(IREP,INUM,CLPREF(10),INIV,CLSUFF(10),ZRES(1,7),
     &              LLCOSP)
!  Old fields
      ELSE
        CALL FAIENC(IREP,INUM,CLPREF( 9),INIV,CLSUFF( 9),ZRES(1,2),
     &              LLCOSP)
        CALL FAIENC(IREP,INUM,CLPREF( 3),INIV,CLSUFF( 3),ZRES(1,3),
     &              LLCOSP)
        CALL FAIENC(IREP,INUM,CLPREF( 5),INIV,CLSUFF( 5),ZRES(1,5),
     &              LLCOSP)
        CALL FAIENC(IREP,INUM,CLPREF(10),INIV,CLSUFF(10),ZRES(1,7),
     &              LLCOSP)
      ENDIF

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INCLI2
