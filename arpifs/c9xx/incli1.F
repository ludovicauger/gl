      SUBROUTINE INCLI1


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDLON    ,NFLEV    ,
     &            NSMAX    ,NSEFRE
      USE YOMDIL   , ONLY : SLAPO    ,SLOPO    ,GLOPO    ,FACDI
      USE YOMCST   , ONLY : RPI      ,RA       ,RG
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,VP00
      USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,SMASK    ,
     &            SZZ0N    ,SZZ0M
      USE YOMCLA   , ONLY : NFLIS    ,FACZ0    ,FENVN    ,FENVS    ,
     &            LNORO    ,LNLSM
      USE PTRSPOR  , ONLY : XRNM

#ifdef DOC
!**** *INCLI1*

!     PURPOSE.
!     --------

!     This routine calculates first 7 fixed fields :
!      .land(1)/water(0) mask,
!      .surface geopotential (grid point and spectral)
!        -including enveloppe effect, if asked-,
!      .G times the standard deviation of the orography,
!      .the anisotropy coefficient
!      .the direction of principal axis of topography (in radian),
!      .G times the roughness length of topography
!        -with the possibility of scaling it by an arbitrary parameter-,
!      .the fraction of land.
!      .the fraction of urbanization.
!     The target grid is a Gaussian grid with rotation of the pole, and "Schmidt"
!     stretching as well as -if asked- reduction of the number of grid points
!     towards the poles of the final representation.
!     Input data are coming from the *MANU* type files, based on GLOBE data

!**   INTERFACE.
!     ----------

!     CALL INCLI1

!     METHOD.
!     -------

!     The *MANU* dataset is read on units 31-39.
!     A subgrid of the gaussian grid is introduced, and a value on this subgrid
!     is the value of the nearest point on the initial grid.
!     The values on the gaussian grid are the averages of the values in the 
!     boxes (a box is the part of the subgrid corresponding to a point of the
!     gaussian grid).
!     The 7 "fixed" output fields are written on unit n=41 (one output file).

!     EXTERNALS.
!     ----------

!      GEO923
!      INTER1
!      LOCMAXI (or LOCMAXP)
!      GTOPTX2
!      GTOPTXY
!      GTOPTY2
!      GANISO
!      RELNEW
!      RELSPE
!      LISLAP
!      POLADD
!      FA-LFI package (FACADE,FAITOU,FANDAR,FAVEUR,FAGOTE,FAIENC,LFILAF,FAIRME)

!     AUTHORS.
!     --------

!      E. Cordoneanu 96-12-15 from INCLIA

!     MODIFICATIONS.
!     --------------

!      D. Giard 97-03-12 : cleaning, calls to GEO923 and RELNEW
!               97-04-29 : urbanization fraction
!      P. Le Moigne 98-06-04 : new argument to RELNEW (only Aladin)
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

      REAL ZS((NDGL+2)*NDLON,14),ZSINLA(NDGNH+1)
     &    ,ZBO(NDGL+1),ZLONG(NDGL),ZMU((NDGL+2)*NDLON),ZSLA(NDGL*NPINT)
     &    ,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
      REAL,ALLOCATABLE :: ZVA (:,:)
      INTEGER INIP(NDGL+2),INOZPA(NDGNH+1),IDATEF(11),IARRAY32(NDATX)
      INTEGER*2 IARRAY16(NDATX)
      CHARACTER CLNOMC*16,CLNOMF*10,CLPREF(0:9)*8,CLSUFF(0:9)*12
      CHARACTER*1 CLARRAY(NDATX)

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES AND DEFINE THE SUBGRID.
!        ------------------------------------------

      ZEPS=1.E-6

!     1.1 Dimensions for data and interpolation.

      ICO=NPINT*NPINT
      INJQ=NDGL*NPINT
      INIQ=NDLON*NPINT
      ILEN=NDGL*NDLON
      ILENT=(NDGL+2)*NDLON
      ILEND=NDATX*NDATY
      IFLD=1
      ILENE=0

!     1.2 Model grid.

      CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     ------------------------------------------------------------------

!     2. READING DATA.
!        -------------

!     2.1 Read *MANU* tape.

      OPEN(31, FILE='Water_Percentage', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=NDATX)
      OPEN(32, FILE='Oro_Mean', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=2*NDATX)
      OPEN(33, FILE='Sigma', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=2*NDATX)
      OPEN(34, FILE='Nb_Peaks', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=NDATX)
      OPEN(35, FILE='Urbanisation', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=NDATX)
      OPEN(36, FILE='Dh_over_Dx_Dh_over_Dy', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=4*NDATX)
      OPEN(37, FILE='Dh_over_Dx_square', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=4*NDATX)
      OPEN(38, FILE='Dh_over_Dy_square', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=4*NDATX)
      OPEN(39, FILE='Hmax-HxH-Hmin_ov4', FORM='UNFORMATTED',
     &     ACCESS='DIRECT', RECL=4*NDATX)

!     2.2 Allocate temporary space.

      ALLOCATE ( ZVA (NDATX,NDATY) )

!     ------------------------------------------------------------------

!     3. INTERPOLATION IN MODEL GRID POINTS.
!        -----------------------------------

!   1 fraction of water covered area
!   2 mean orography
!   3 orographycal and urbanisation roughness length (part 3)
!   4 orography standard deviation                   (part 2)
!   5 orographical and urbanisation roughness length (part 1)
!   6 orographical and urbanisation roughness length (part 2)
!   7 square mean orography
!  Topographic Gradient Correlation Tensor(TGCT)
!   8 TGCT-11                                        (part 1)
!   9 TGCT-22                                        (part 1)
!  10 TGCT-12                                        (part 1)
!  11 TGCT-11                                        (part 2)
!  12 TGCT-22                                        (part 2)
!  13 TGCT-12                                        (part 2)
!  14 orography variance                             (part 3)

!   1 fraction of water covered area

      DO JJ=1,NDATY
        READ(31,REC=JJ) CLARRAY
        DO J=1,NDATX
          I8=ICHAR(CLARRAY(J))
          ZVA(J,JJ)=REAL(I8)/100.
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,1),ZVA,ZSLA,ZSLO,ZCLO)

!   2 mean orography

      DO JJ=1,NDATY
        READ(32,REC=JJ) IARRAY16
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY16(J))
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,2),ZVA,ZSLA,ZSLO,ZCLO)

!   7 square mean orography

      DO JJ=1,NDATY
        DO J=1,NDATX
          ZVA(J,JJ)=ZVA(J,JJ)*ZVA(J,JJ)
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,7),ZVA,ZSLA,ZSLO,ZCLO)

!   5 orographical and urbanisation roughness length (part one)

!  Search for local maxima.
      CALL LOCMAXI(NDATY,NDATX,ZVA)
!     CALL LOCMAXP(NDATY,NDATX,ZVA)

      ZCV=RPI/REAL(NDATY)
      ZCM=2*RPI*RA**2/REAL(NDATX)
      DO JJ=1,NDATY
        ZSURF=ZCM*(COS(ZCV*(JJ-1))-COS(ZCV*JJ))
        DO J=1,NDATX
          ZVA(J,JJ)=ZVA(J,JJ)/ZSURF
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,5),ZVA,ZSLA,ZSLO,ZCLO)

!   8 TGCT-11 (part one)

      DO JJ=1,NDATY
        READ(32,REC=JJ) IARRAY16
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY16(J))
        ENDDO
      ENDDO
      CALL GTOPTX2(NDATY,NDATX,ZVA)
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,8),ZVA,ZSLA,ZSLO,ZCLO)

!   9 TGCT-22 (part one)

      DO JJ=1,NDATY
        READ(32,REC=JJ) IARRAY16
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY16(J))
        ENDDO
      ENDDO
      CALL GTOPTY2(NDATY,NDATX,ZVA)
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,9),ZVA,ZSLA,ZSLO,ZCLO)

!  10 TGCT-12 (part one)

      DO JJ=1,NDATY
        READ(32,REC=JJ) IARRAY16
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY16(J))
        ENDDO
      ENDDO
      CALL GTOPTXY(NDATY,NDATX,ZVA)
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,10),ZVA,ZSLA,ZSLO,ZCLO)

!   4 orography standard deviation (part two)

      DO JJ=1,NDATY
        READ(33,REC=JJ) IARRAY16
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY16(J))
          ZVA(J,JJ)=ZVA(J,JJ)*ZVA(J,JJ) 
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,4),ZVA,ZSLA,ZSLO,ZCLO)

!   6 orographical and urbanisation roughness length (part two)

      ZCV=RPI/REAL(NDATY)
      ZCM=2*RPI*RA**2/REAL(NDATX)
      DO JJ=1,NDATY
        ZSURF=ZCM*(COS(ZCV*(JJ-1))-COS(ZCV*JJ))
        READ(34,REC=JJ) CLARRAY
        DO J=1,NDATX
          I8=ICHAR(CLARRAY(J))
          ZVA(J,JJ)=ZVA(J,JJ)*SQRT(REAL(I8)/ZSURF)
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,6),ZVA,ZSLA,ZSLO,ZCLO)

!   3 orographycal and urbanisation roughness length (part three)

      DO JJ=1,NDATY
        READ(35,REC=JJ) CLARRAY
        DO J=1,NDATX
          I8=ICHAR(CLARRAY(J))
          ZVA(J,JJ)=REAL(I8)/100.
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,3),ZVA,ZSLA,ZSLO,ZCLO)

!  13 TGCT-12 (part two)

      DO JJ=1,NDATY
        READ(36,REC=JJ) IARRAY32
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY32(J))/1.E06
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,13),ZVA,ZSLA,ZSLO,ZCLO)

!  11 TGCT-11 (part two)

      DO JJ=1,NDATY
        READ(37,REC=JJ) IARRAY32
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY32(J))/1.E06
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,11),ZVA,ZSLA,ZSLO,ZCLO)

!  12 TGCT-22 (part two)

      DO JJ=1,NDATY
        READ(38,REC=JJ) IARRAY32
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY32(J))/1.E06
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,12),ZVA,ZSLA,ZSLO,ZCLO)

!  14 orography variance (part three) 

      DO JJ=1,NDATY
        READ(39,REC=JJ) IARRAY32
        DO J=1,NDATX
          ZVA(J,JJ)=REAL(IARRAY32(J))
        ENDDO
      ENDDO
      CALL INTER1(NDGL,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND
     & ,ICO,INJQ,INIQ,NLOEN(1),ILENT,ZS(1,14),ZVA,ZSLA,ZSLO,ZCLO)

!     ------------------------------------------------------------------

!     4. CLOSE FILES AND DEALLOCATE SPACE.
!        ---------------------------------

      CLOSE(31)
      CLOSE(32)
      CLOSE(33)
      CLOSE(34)
      CLOSE(35)
      CLOSE(36)
      CLOSE(37)
      CLOSE(38)
      CLOSE(39)

      DEALLOCATE ( ZVA  )

!     ------------------------------------------------------------------

!     5. FINAL CALCULATIONS AND WRITING.
!        -------------------------------

!     5.1 Physical computations on the reduced gaussian grid.

!   1 Land/Sea index (1=land, but only at the end of the routine)
!   2 Orography (times g, idem)
!   3 Standard deviation of orography (times g, idem)
!   4 Anisotropy coefficient of topography
!   5 Direction of the pricipal axis of the topography
!   6 Roughness length of topography (times g, idem)    
!   7 Fraction of land
!   8 Fraction of urbanization (at the end of the routine)

      DO J=1,ILENE
        Z=ZS(J,3)
        ZS(J,3)=ZS(J,7) - ZS(J,2)**2
        ZS(J,7)=Z
        Z1=ZS(J, 8)+ZS(J, 9)
        Z2=ZS(J,11)+ZS(J,12)
        IF (Z1.LT.ZEPS) THEN
          ZS(J, 8)=0.
          ZS(J, 9)=0.
          ZS(J,10)=0.
        ELSE
          ZS(J,8 )=ZS(J, 8)*ZS(J,3)/Z1
          ZS(J,9 )=ZS(J, 9)*ZS(J,3)/Z1
          ZS(J,10)=ZS(J,10)*ZS(J,3)/Z1
        ENDIF
        IF (Z2.GE.ZEPS) THEN
          ZS(J,8 )=ZS(J, 8)+ZS(J,4)*ZS(J,11)/Z2
          ZS(J,9 )=ZS(J, 9)+ZS(J,4)*ZS(J,12)/Z2
          ZS(J,10)=ZS(J,10)+ZS(J,4)*ZS(J,13)/Z2
        ENDIF
      ENDDO

!  Calculation of the degree of anisotropy and principal axis of topography

      CALL GANISO(ILENE,ZS(1,8),ZS(1,9),ZS(1,10),ZS(1,12),ZS(1,13))

      ZDENV=.5*(FENVN-FENVS)
      ZMENV=.5*(FENVN+FENVS)
      DO J=1,ILENE
        ZS(J,6)=ZS(J,6) + SQRT( MAX(0.,ZS(J,5)) )*ZS(J,3)
        ZS(J,3)=SQRT( MAX(0.,ZS(J,3)+ZS(J,4)+ZS(J,14)) )
        ZS(J,2)=ZS(J,2) + (ZDENV*ZMU(J)+ZMENV)*ZS(J,3)*(1.-ZS(J,1))
        ZS(J,8)=ZS(J,7)
        ZS(J,7)=ZS(J,1)
        IF (ZS(J,1).LE.SMASK) THEN
          ZS(J,6)=MAX(FACZ0*ZS(J,6),SZZ0N)
        ELSE
          ZS(J,6)=SZZ0M
        ENDIF
        ZS(J,4)=ZS(J,12)
        ZS(J,5)=ZS(J,13)
      ENDDO

      IF (LNORO) THEN

!  In this case another orography and a new land-sea mask -if asked- is used.
!  It is read on an ARPEGE file and, after checking the *CADRE*, it undergoes
!  a spectral truncation
        LLFIT=.TRUE.
        CALL RELNEW(LNLSM,LLFIT,ILENT,ZS(1,2),ZS(1,1))
      ELSE

!  Spectral fit to the orography.
!  The ZS(.,2) field, still in meters, will be overwritten by its spectrally
!  fitted equivalent. The spectral coefficients are in *XRNM*
        CALL RELSPE(ILENE,ZS(1,1),ZS(1,2),SMASK)
      ENDIF

!  Smoothing of roughness length.
!  The ZS(.,6) field, still in meters, will be overwritten by its smoothed
!  equivalent. Sea values will be preserved during the process.
!  ZBO is overwritten here.
      DO JJ=1,NDGL
        INDICE=MIN(JJ,NDGL+1-JJ)
        INSIGN=SIGN(1,NDGNH-JJ)
        ZBO(JJ)=REAL(INSIGN)*ASIN(RMU(INDICE))
      ENDDO

      DO J=1,NFLIS
        CALL LISLAP(ZS(1,6),NLOEN(1),NDGL,NDLON,ILENE,ZLONG,ZBO,FACDI,
     &   ZS(1,1),SMASK)
      ENDDO

!     5.2 Addition of "polar" values

      INFCF=5
      INCHF=8
!  ILENE and ZS are overwritten
      CALL POLADD(INCHF,INFCF,NDGL,ILENE,ILENT,NLOEN(1),INIP,ZS,SMASK)
!  At the poles, the orography variance is isotropic
      DO J=1,NLOEN(1)
        ZS(J,4)=1.
        ZS(J,5)=0.
        ZS(ILENE-NLOEN(1)+J,4)=1.
        ZS(ILENE-NLOEN(1)+J,5)=0.
      ENDDO

!     5.3 Translation into final units.

      DO J=1,ILENE
        ZS(J,1)=MAX(0.,SIGN(1.,SMASK-ZS(J,1)))
        ZS(J,2)=RG*ZS(J,2)
        ZS(J,3)=RG*ZS(J,3)
        ZS(J,6)=RG*ZS(J,6)
        ZS(J,7)=1.-ZS(J,7)
      ENDDO
      DO J=1,NSEFRE
        XRNM(J)=RG*XRNM(J)
      ENDDO

!     5.4 Final writing on ARPEGE files as results.

!  Field identifiers

      CLPREF( 1)='SURF    '
      CLPREF( 2)='SURF    '
      CLPREF( 3)='SURF    '
      CLPREF( 4)='SURF    '
      CLPREF( 5)='SURF    '
      CLPREF( 6)='SURF    '
      CLPREF( 7)='SURF    '
      CLPREF( 8)='SURF    '
      CLPREF( 9)='SURF    '
      CLPREF( 0)='SPECSURF'
      CLSUFF( 1)='IND.TERREMER'
      CLSUFF( 2)='GEOPOTENTIEL'
      CLSUFF( 3)='ET.GEOPOTENT'
      CLSUFF( 4)='VAR.GEOP.ANI'
      CLSUFF( 5)='VAR.GEOP.DIR'
      CLSUFF( 6)='Z0REL.FOIS.G'
      CLSUFF( 7)='PROP.TERRE  '
      CLSUFF( 8)='PROP.URBANIS'
      CLSUFF( 9)='Z0.FOIS.G   '
      CLSUFF( 0)='GEOPOTEN    '

!  Set-up for ARPEGE files

!  CADRE
      CLNOMC='Const.Clim.Surfa'
      ITYPTR=NSTTYP
      ITRONC=NSMAX
      LLKEEP=.TRUE.

      INOZPA(1)=NMEN(1)
      ZSINLA(1)=1.
      DO J=2,NDGNH+1
        INOZPA(J)=NMEN(J-1)
        ZSINLA(J)=RMU(J-1)
      ENDDO

!  Date
      DO J=1,11
        IDATEF(J)=0
      ENDDO
      IDATEF(1)=1
      IDATEF(2)=1
      IDATEF(3)=15
      IDATEF(6)=1

!  Output file
      INUM=41
      CLNOMF='Const.Clim'
      INIV=0
      IMES=1
      IARP=10
      LLIMST=.TRUE.
      IREP=0
      IARI=0

!  GRIB coding
      IGRIBO=0
      IGRIBC=0
      IBPDG=0
      IBCSP=0
      ITRON=0
      ILAP=0
      IMOD=0

!  Define the CADRE

      CALL FACADE(CLNOMC,ITYPTR,SLAPO,GLOPO,SLOPO,FACDI,
     &            ITRONC,NDGL+2,NDLON,INIP(1),INOZPA(1),ZSINLA(1),
     &            NFLEV,VP00,VALH,VBH,LLKEEP)

!  Open the file and write the date

      CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'NEW',.TRUE.,LLIMST,
     &            IMES,IARP,IARI,CLNOMC)
      CALL FANDAR(IREP,INUM,IDATEF)

!  Get GRIB options

      CALL FAVEUR(IREP,INUM,IGRIBC,IBPDG,IBCSP,ITRON,ILAP,IMOD)

      DO J=1,8
!  Orography is not packed at all, in order to keep the 2 representations of
!  this field in spectral agreement.
        IF (CLPREF(J).EQ.'SURF'.AND.CLSUFF(J).EQ.'GEOPOTENTIEL') THEN
!  Change GRIB level of coding to "none"
          CALL FAGOTE(IREP,INUM,IGRIBO,IBPDG,IBCSP,ITRON,ILAP,IMOD)
!  Grid-point orography
          LLCOSP=.FALSE.
          CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZS(1,J),LLCOSP)
!  Spectral orography
          LLCOSP=.TRUE.
          CALL FAIENC(IREP,INUM,CLPREF(0),INIV,CLSUFF(0),XRNM   ,LLCOSP)
!  Reset previous GRIB options
          CALL FAGOTE(IREP,INUM,IGRIBC,IBPDG,IBCSP,ITRON,ILAP,IMOD)
!  Standard case.
        ELSE
          LLCOSP=.FALSE.
          CALL FAIENC(IREP,INUM,CLPREF(J),INIV,CLSUFF(J),ZS(1,J),LLCOSP)
        ENDIF
      ENDDO
!  At this stage, the roughness length is that of topography
      LLCOSP=.FALSE.
      CALL FAIENC(IREP,INUM,CLPREF(9),INIV,CLSUFF(9),ZS(1,6),LLCOSP)

      CALL LFILAF(IREP,INUM,.TRUE.)
      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INCLI1
