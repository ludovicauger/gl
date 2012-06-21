      SUBROUTINE INCLIC

!**** *INCLIC*

!     PURPOSE
!     -------
!     This routine calculates climatological fields necessary for the
!        soil-vegetation parametrization scheme. It modifies the files
!     created by *INCLIA*.

!**   INTERFACE
!     ---------

!     CALL INCLIC

!     METHOD
!     ------
!     This routine calculates nine fields wich characterize vegetation
!     and soil. Six of them are "fixed" fields:
!         - depth of the soil column
!         - minimum surface resistance
!         - percent clay
!         - percent sand
!         - dominant type of vegetation
!         - a complemetary albedo wich is used to calculate the albedo
!           of vegetation and the albedo of dry soil.
!     The other are "monthly-dependent" fields:
!         - Leaf Area Index
!         - g times roughness length (cinetic)
!         - g times roughness length (thermal)
!         - albedo: wich corresponds to a real albedo
!     The target grid is a Gaussian grid with rotation of the pole,
!     "Schmidt" stretching as well as -if asked- reduction of the number
!     of grid points towards the pole of the final representation.
!     Input data are coming from tapes wich contain a cartography of:
!          - dominant type of vegetation unit n=1
!          - secondary type of vegetation unit=2
!          - type of soil unit n=3
!          - correspondence array for the monthly dependent fields :
!              . leaf index area unit n=7
!              . roughness length of vegetation unit n=8
!          - correspondence array for the "fixed" fields unit n=9
!       from the Arpege files, unit n=11,22

!     Type of vegetation :
!          - 1 : arable cropland, nursery and market garden,
!                cotton, maize.
!          - 2 : temperate meadow and permanent pasture,
!                rough grazing, shrub and tree.
!          - 3 : needleleaf evergreen woodland.
!          - 4 : deciduous needleleaf woodland.
!          - 5 : deciduous broadleaf woodland, shrub.
!          - 6 : evergreen broadleaf cropland, woodland
!                and forest, tropical forest and tree crop.
!          - 7 : tropical grassland, shrub, pasture, savanna,
!                cane sugar.
!          - 8 : sand desert and barren land.
!          - 9 : toundra.
!          -10 : irrigated cropland.
!          -11 : arid and urban zone.
!          -12 : ice.
!          -13 : bog or marsh, paddy rice, mangrove.
!          -14 : inland water.
!          -15 : open water.
!          -16 : evergreen broadleaf shrub, coffee.
!          -17 : deciduous forest woodland and shrub,
!                vineyard, tea.
!          -18 : mixed needleleaf and broadleaf,
!                evergreen and deciduous woodland.

!     Most of the fields are calculated with a mask.
!     The same mask is used for the following fields:
!            - depth of soil column
!            - percent clay
!            - percent sand
!     A mask is applied on the minimum suface resistance.
!     For the roughness length for each month, the same mask is used.
!     On the Leaf Index Area a mask per month is applied.
!     Except for the Arpege files , the values of fields on the
!     subgrid are obtained by a 12-point interpolation operator
!     on a 1*1 degre grid.
!     The values on the Gaussian grid are the averages of the values
!     in the boxes (a box is a part of the subgrid corresponding to
!     a point of the Gaussian grid).
!     The output fields are written on unit n, n=4,15.
!     This program may be used for the operationnal model (OM)
!     or the climate version (CV).

!     EXTERNALS
!     ---------

!     INTER8
!     INTER9
!     INTER10
!     POLADD
!     FAITOU
!     CHIEN
!     FAGOTE
!     FAIENC
!     FACOCH
!     LFILAF
!     FAIRME
!     FACADE
!     ABORT


!     AUTHORS
!     -------

!     P. LE MOIGNE and W. MAUREL  Jan 92

!     MODIFICATIONS
!     -------------
!     Modified by JF Mahfouf: seasonal variability of vegetation and albedo
!     Modified by R. EL Khatib : 94-03-08 comdeck YOMCLC
!     Modified by M. Deque     : 94-09-05 thermal roughness
!     Modified by H. Douville  : 95-01-13 use of compl. albedo
!     Modified by M. Deque     : 95-07-19 12 pt interpolations --> 4 pt inter.
!     Modified by M. Deque     : 96-05-30 cleaning unnecessary tests
!     Modified by M.Hamrud     : 97-01-15 Changed some arrays to allocatable
!                                         to save memory on Fujitsu
!     Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - The climatology read may still have poles or not according to
!           LLFICP.
!         - Call to POLADD + some additional computation of polar values 
!           (5.1.4) and write poles on FA files is still made.



      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLC   , ONLY : NPNPPC
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NFLEV    ,NSMAX
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI      ,RG       ,RV       ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD

      IMPLICIT LOGICAL(L)

      PARAMETER  (JPLHS=180,JPINT=2*JPLHS+4,JPJNT=JPLHS+4,JPNMOIS=12,
     &            JPTYVE=18,JPTYSO=34,JPNFIX=6,JPNMEN=5)

!     JPLHS: Number of latitudes of the original grid.
!     JPNMOIS: Number of months to be processed.
!     JPTYVE: Number of type of vegetation.
!     JPTYSO: Number of type of soil.
!     JPNFIX: Number of fixed fields.
!     JPNMEN: Number of monthly dependent fields.


      INTEGER ITOGO1,INDICE
      INTEGER,ALLOCATABLE :: IVEG(:,:),IVEGS(:,:),
     &        ISOL(:,:)

      INTEGER INIP(NDGL+2),INOZPA(NDGNH+1)
      INTEGER INIP2(NDGL+2),INOZPA2(NDGNH+1)

      REAL,ALLOCATABLE :: ZVEG(:,:,:)
      REAL,ALLOCATABLE :: ZFLD(:,:,:)
      REAL,ALLOCATABLE :: ZLAI(:,:,:)
      REAL,ALLOCATABLE :: ZZ0VEG(:,:,:)
      REAL,ALLOCATABLE :: ZPROF(:,:)
      REAL,ALLOCATABLE :: ZALBS(:,:)
      REAL,ALLOCATABLE :: ZALBV(:,:)
      REAL,ALLOCATABLE :: ZALBSAT(:,:)
      REAL,ALLOCATABLE :: ZRSMIN(:,:)
      REAL,ALLOCATABLE :: ZARG(:,:)
      REAL,ALLOCATABLE :: ZSABL(:,:)

      REAL ZCMP(NDLON*(NDGL+2),JPTYVE),ZZ0REL(NDLON*(NDGL+2)),
     &     ZCEAUS(NDLON*(NDGL+2),JPNMOIS),
     &     ZCALBV(NDLON*(NDGL+2)),ZCALBS(NDLON*(NDGL+2)),
     &     ZRES(NDLON*(NDGL+2),JPNMEN*JPNMOIS+JPNFIX),
     &     ZALBSAT1(NDLON*(NDGL+2)),
     &     ZVPROF(JPTYVE),
     &     ZTALBV(JPTYVE),ZRSM(JPTYVE),ZVZ0(JPTYVE),ZVMAX(JPTYVE),
     &     ZTSABL(0:JPTYSO),ZTARG(0:JPTYSO),ZTALBS(0:JPTYSO),
     &     ZSPROF(0:JPTYSO),ZLAIANN(JPTYVE,JPNMOIS),
     &     ZVEGN(JPTYVE,JPNMOIS),ZMAX(NDGL*NDLON),
     &     ZVEGS(JPTYVE,JPNMOIS),ZSLAC(NDGL*NPNPPC),
     &     ZSLOC(NDLON*NPNPPC,NDGL),ZCOMPT(JPTYVE),
     &     ZCLOC(NDLON*NPNPPC,NDGL),ZBO(NDGL+1),ZLONG(NDGL),
     &     ZIVDOM(NDLON*NDGL),ZCTERR(NDLON*(NDGL+2)),
     &     ZSINLA(NDGNH+1),ZIVDOMS(NDGL*NDLON),ZMAX2(NDGL*NDLON),
     &     ZCMS((NDGL+2)*NDLON,JPTYVE)

      REAL ZSPCM, ZPMAX,ZPOLN,ZPOLS


      CHARACTER CLPRF(JPNFIX+JPNMEN)*4, CLSUF(JPNFIX+JPNMEN)*12,
     &          CLPREF*4, CLSUFF*12, CLSTTU*3, CLNOMF*14,
     &          CLNOMC*16,CLSTTF*4


#include "fcttrm.h"




!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

!*
!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( IVEG (2*JPLHS,JPLHS) )
      ALLOCATE ( IVEGS(2*JPLHS,JPLHS) )
      ALLOCATE ( ISOL (2*JPLHS,JPLHS) )
      ALLOCATE ( ZVEG(2*JPLHS,JPLHS,JPNMOIS) )
      ALLOCATE ( ZFLD(JPINT,JPJNT,JPTYVE) )
      ALLOCATE ( ZLAI(2*JPLHS,JPLHS,JPNMOIS) )
      ALLOCATE ( ZZ0VEG(2*JPLHS,JPLHS,JPNMOIS) )
      ALLOCATE ( ZPROF(2*JPLHS,JPLHS) )
      ALLOCATE ( ZALBS(2*JPLHS,JPLHS) )
      ALLOCATE ( ZALBV(2*JPLHS,JPLHS) )
      ALLOCATE ( ZALBSAT(2*JPLHS,JPLHS) )
      ALLOCATE ( ZRSMIN(2*JPLHS,JPLHS) )
      ALLOCATE ( ZARG(2*JPLHS,JPLHS) )
      ALLOCATE ( ZSABL(2*JPLHS,JPLHS) )

      INIMES=1
      INBARI=30
      INIVAU=0
      INBARP=0
      INGRIB=0
      INBPDG=0
      INBCSP=0
      ISTRON=0
      IPUILA=0
      IDMOPL=0
      INMOIS=JPNMOIS+1

      LLCOSP=.FALSE.
      LLERFA=.FALSE.
      LLNOMM=.TRUE.
      LLIMST=.TRUE.
      LLTOUT=.FALSE.

      CLSTTU='OLD'
      CLSTTF='KEEP'

      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPPC*NPNPPC
      INJQ=NDGL*NPNPPC
      INIQ=NDLON*NPNPPC
      ZEPS=1.E-10
      IINF=-1


!     Threshold defining the masked areas (ZS(.,1).GT.ZSPCM) ;
!     should be 0.5 .
      ZSPCM=.5

      DO JTYVE=1,JPTYVE
        ZCOMPT(JTYVE)=0.
      ENDDO

!     ------------------------------------------------------------------
!*
!     2. DEFINITION OF THE SUBGRID.
!        --------------------------


      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)

!     ZBO = Sine of the boundary latitudes of the NDGL boxes.

      ZBO(1)=1.
      DO JJ=1,NDGL-1
        INDICE=MIN(JJ,NDGL+1-JJ)
        ZBO(JJ+1)=ZBO(JJ)-RW(INDICE)*2.
      ENDDO
      ZBO(NDGL+1)=-1.

!     ZLONG = Cosine of latitude on the computation grid.

      DO JJ=1,NDGL
        INDICE=MIN(JJ,NDGL+1-JJ)
        ZLONG(JJ)=SQRT(1.-RMU(INDICE)**2)
      ENDDO

!     ZSLAC = Sine of the latitudes of the subgrid.
!     ZSLOC = Sine of the longitudes of the subgrid.
!     ZCLOC = Cosine of the longitudes of the subgrid.

      ITOGOS=0

      ZCONOR=1./REAL(NPNPPC)
      INIP(1)=NLOEN(1)
      INIP(NDGL+2)=0

      DO JJ=1,NDGL/2
        INIP(JJ+1)=NLOEN(JJ)
      ENDDO
      DO JJ=NDGL/2+2,NDGL+2
        INIP(JJ)=0
      ENDDO

      DO JJ=1,NDGL
        DO JL=1,NPNPPC
          ZSLAC((JJ-1)*NPNPPC+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPC)

        DO JI=1,NLOEN(JJ)*NPNPPC
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPC)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPC)*0.5))
        ENDDO
      ENDDO

      ITOGO1=ITOGOS

!     ------------------------------------------------------------------

!*
!    3. READING AND PREPARING DATA.
!    ------------------------------


!    3.1 "1*1 degre data" tape

      READ (1,FMT='(I2)')((IVEG(JI,JJ),JI=1,2*JPLHS),JJ=1,JPLHS)
      READ (2,FMT='(I2)')((IVEGS(JI,JJ),JI=1,2*JPLHS),JJ=1,JPLHS)
      READ (3,FMT='(I2)')((ISOL(JI,JJ),JI=1,2*JPLHS),JJ=1,JPLHS)
      READ (10,FMT='(F10.2)')((ZALBSAT(JI,JJ),JI=1,2*JPLHS),JJ=1,JPLHS)

!    3.2 Arpege file

      DO JJ=1,JPLHS
        DO JI=1,JPLHS*2
          II=JI-JPLHS
          IF(II.LE.0) II=II+JPLHS*2
          READ (50,*) ZSABL(II,JJ)
          READ (51,*) ZARG(II,JJ)
          ZSABL(II,JJ)=MAX(1.,100.*ZSABL(II,JJ))
          ZARG(II,JJ)=MAX(1.,100.*ZARG(II,JJ))
        ENDDO
      ENDDO

      INUMER1=11
      CLNOMF='Const.Clim.01'
      CLNOMC='Const.Clim.Surfa'

      ITYPTR=NSTTYP
      ITRONC=NSMAX
      LLGARD=.TRUE.

      INOZPA(1)=0
      ZSINLA(1)=1.

      DO J=2,NDGNH+1
        INOZPA(J)=NMEN(J-1)
        ZSINLA(J)=RMU(J-1)
      ENDDO


      CALL FAITOU (IREP,INUMER1,LLNOMM,CLNOMF,CLSTTU,LLERFA,LLIMST
     &             ,INIMES,INBARP,INBARI,CLNOMC)

      CALL CHIEN (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &            NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &            NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)


      CLPREF='SURF'
      CLSUFF='Z0REL.FOIS.G'
      CALL FACILE (IREP,INUMER1,CLPREF,INIVAU,CLSUFF,ZZ0REL,LLCOSP)

      CLSUFF='PROP.RMAX.EAU'
      CALL FACILE (IREP,INUMER1,CLPREF,INIVAU,CLSUFF,ZCEAUS(1,1),
     &              LLCOSP)

      CLSUFF='IND.TERREMER'
      CALL FACILE (IREP,INUMER1,CLPREF,INIVAU,CLSUFF,ZCTERR,
     &              LLCOSP)

      CLSUFF='PROP.RMAX.EAU'
      DO JM=2,JPNMOIS
        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)')JM
        INUMER=INUMER1+JM-1
        CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTU,LLERFA,LLIMST
     &   ,INIMES,INBARP,INBARI,CLNOMC)
        CALL FACILE (IREP,INUMER,CLPREF,INIVAU,CLSUFF,ZCEAUS(1,JM),
     &   LLCOSP)
        CALL FAIRME(IREP,INUMER,CLSTTF)

      ENDDO

!     3.3 Correspondence array for monthly dependent fields


      DO JI=1,JPTYVE
        READ (7,'(12(F3.1,1X))')(ZLAIANN(JI,JM),JM=1,JPNMOIS)
        READ (8,'(12(F3.2,1X))')(ZVEGN(JI,JM),JM=1,JPNMOIS)
      ENDDO

2000  FORMAT(12(F3.1,1X))

!     3.4 Correspondence array for "fixed" fields


      DO J=1,JPTYVE
        READ (9,'(5(F9.4))')ZVPROF(J),ZTALBV(J),ZVZ0(J),ZVMAX(J),ZRSM(J)
      ENDDO
      DO J=0,JPTYSO
        READ (9,'(4(F9.4))')ZSPROF(J),ZTALBS(J),ZTSABL(J),ZTARG(J)
      ENDDO
      DO JI=1,JPTYVE
        ZVMAX(JI)=1.E-6
        DO JM=1,JPNMOIS
          ZVMAX(JI)=MAX(ZVMAX(JI),ZVEGN(JI,JM))
        ENDDO
      ENDDO


!-----------------------------------------------------------------------
!*
!    4- CALCULATIONS ON THE "1*1 degre" GRID
!    ---------------------------------------


!     4-1 Fixed fields


!    ZPROF : depth of the soil column
!    ZRSMIN: minimum surface resistance
!    ZARG  : clay percent
!    ZSABL : sand percent
!    ZALBV : albedo of vegetation
!    ZALBS : albedo of dry soil


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          ZPROF(JI,JJ)=MAX(ZVPROF(IVEG(JI,JJ)),ZSPROF(ISOL(JI,JJ)))
          ZRSMIN(JI,JJ)=ZRSM(IVEG(JI,JJ))
          ZALBV(JI,JJ)=ZTALBV(IVEG(JI,JJ))
!     ZALBS(JI,JJ)=ZTALBS(ISOL(JI,JJ))
!     l'albedo sol sec est remplace par l'albedo sol nu satellitaire
          ZALBS(JI,JJ)=ZALBSAT(JI,JJ)

        ENDDO
      ENDDO


!     4.2 Monthly dependent fields


!     ZLAI   : Leaf Index Area
!     ZZ0VEG : roughness lenth of vegetation
!     ZVEG   : fraction of vegetation

      DO JM=1,JPNMOIS
        IF (INMOIS.EQ.13) THEN
          IM=1+MOD(JM+5,12)
        ELSE
          IM=JM
        ENDIF
        DO JJ=1,JPLHS
          IF (JJ.LE.JPLHS/2) THEN
            IKM=JM
          ELSE
            IKM=IM
          ENDIF
          DO JI=1,2*JPLHS
            IF (NINT(ZLAIANN(IVEG(JI,JJ),IKM)).EQ.9) THEN
              ZLAI(JI,JJ,JM)=9.
            ELSEIF (NINT(ZLAIANN(IVEGS(JI,JJ),IKM)).EQ.9) THEN
              ZLAI(JI,JJ,JM)=ZLAIANN(IVEG(JI,JJ),IKM)
            ELSE
              ZLAI(JI,JJ,JM)=0.75*ZLAIANN(IVEG(JI,JJ),IKM)+
     &         0.25*ZLAIANN(IVEGS(JI,JJ),IKM)
            ENDIF
            IF (ZVZ0(IVEG(JI,JJ)).GE.9998.) THEN
              ZZ0VEG(JI,JJ,JM)=9999.
            ELSEIF (ZVZ0(IVEGS(JI,JJ)).GE.9998.) THEN
              ZZ0VEG(JI,JJ,JM)=ZVZ0(IVEG(JI,JJ))*ZVEGN(IVEG(JI,JJ),IKM)
     &         /ZVMAX(IVEG(JI,JJ))
            ELSE     
              ZZ0VEG(JI,JJ,JM)=0.75*ZVZ0(IVEG(JI,JJ))*ZVEGN(IVEG(JI,JJ),
     &         IKM)
     &         /ZVMAX(IVEG(JI,JJ))+0.25*ZVZ0(IVEGS(JI,JJ))
     &         *ZVEGN(IVEGS(JI,JJ),IKM)/ZVMAX(IVEGS(JI,JJ))
            ENDIF
            IF (ZVEGN(IVEG(JI,JJ),IKM).LE.0.01) THEN
              ZVEG(JI,JJ,JM)=9.
            ELSEIF (ZVEGN(IVEGS(JI,JJ),IKM).LE.0.01) THEN
              ZVEG(JI,JJ,JM)=ZVEGN(IVEG(JI,JJ),IKM)
            ELSE
              ZVEG(JI,JJ,JM)=0.75*ZVEGN(IVEG(JI,JJ),IKM)+
     &         0.25*ZVEGN(IVEGS(JI,JJ),IKM)
            ENDIF
          ENDDO
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!     5. INTERPOLATION
!     ----------------


!     interpolated fields : ZRES(*,JPS)


!     JPS=1   dominant type of vegetation
!     JPS=2   minimum surface resistance
!     JPS=3   depth of soil column
!     JPS=4   clay percent
!     JPS=5   sand percent
!     JPS=6   complementary albedo

!     JPS=7,18    albedo
!     JPS=19,30   leaf index area
!     JPS=31,42   roughness length times G
!     JPS=43,54   fraction of vegetation


      IF (JPTYVE.LT.INMOIS) THEN
        WRITE(NULOUT,FMT='('' ZFLD ARRAY IS BAD DIMENSIONNED'',//)')
        CALL ABOR1('INCLIC: ABOR1 CALLED')
      ENDIF


!     5.1 Calculation of dominant type of vegetation


!     5.1.1 Interpolation


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          DO JT=1,JPTYVE
            ZFLD(JI+2,JJ+2,JT)=0.
          ENDDO
          ZFLD(JI+2,JJ+2,IVEG(JI,JJ))=1.
        ENDDO
      ENDDO


      IJNT=JPJNT
      IINT=JPINT
      ILEN=NDGL*NDLON
      ILEN1=(NDGL+2)*NDLON
      INFL1=1
      DO JT=1,JPTYVE
        CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JT),ZFLD(1,1,JT),
     &   ZSLAC,ZSLOC,ZCLOC)
      ENDDO


      DO JJ=1,ITOGOS
        ZIVDOM(JJ)=0.
        ZIVDOMS(JJ)=0.
        ZMAX(JJ)=0.
        ZMAX2(JJ)=0.
      ENDDO

      DO JTYPE=1,JPTYVE
        DO JJ=1,ITOGOS
          IF (ZCMP(JJ,JTYPE).GT.ZMAX(JJ)) THEN
            ZMAX(JJ)=ZCMP(JJ,JTYPE)
            ZIVDOM(JJ)=REAL(JTYPE)
          ENDIF
        ENDDO
      ENDDO

      DO JTYPE=1,JPTYVE
        DO JJ=1,ITOGOS
          IF ((ZCMP(JJ,JTYPE).LT.ZMAX(JJ)).AND.
     &     (ZCMP(JJ,JTYPE).GT.ZMAX2(JJ))) THEN
            ZMAX2(JJ)=ZCMP(JJ,JTYPE)
            ZIVDOMS(JJ)=REAL(JTYPE)
          ENDIF
        ENDDO
      ENDDO

!     5.1.3 Adjustment of the dominant type of vegetation
!           and the land/sea index


      DO JJ=1,ITOGOS
        IF ((NINT(ZIVDOM(JJ)).EQ.15).AND.(NINT(ZCTERR(JJ+NLOEN(1)))
     &   .EQ.1)) THEN
          ZIVDOM(JJ)=ZIVDOMS(JJ)
        ENDIF
        IF ((NINT(ZIVDOM(JJ)).EQ.14).AND.(NINT(ZCTERR(JJ+NLOEN(1)))
     &   .EQ.1)) THEN
          ZIVDOM(JJ)=ZIVDOMS(JJ)
        ENDIF
        IF ((NINT(ZIVDOM(JJ)).NE.15).AND.(NINT(ZIVDOM(JJ)).NE.14)) THEN
          IF (NINT(ZCTERR(JJ+NLOEN(1))).EQ.0) THEN
            ZIVDOM(JJ)=15.
          ENDIF
        ENDIF
        IF (NINT(ZIVDOM(JJ)).EQ.0) THEN
!  Alternate research of a neighbour if no secondary veg type and land/sea
!  mask conflict between ARPEGE and interpolated HS 
          JX=1
          JY=JJ+1
          JK=MAX(1,MIN(ITOGOS,JY))
5131      IF ((NINT(ZIVDOM(JK)).NE.15).AND.(NINT(ZIVDOM(JK)).NE.14).AND.
     &     (NINT(ZIVDOM(JK)).NE.0)) GO TO 5133
          JX=SIGN(IABS(JX)+1,-JX)   
          JY=JY+JX
          JK=MAX(1,MIN(ITOGOS,JY))
          GOTO 5131
5133      ZIVDOM(JJ)=ZIVDOM(JK)
          WRITE (NULOUT,FMT=
     &     '('' DOMINANT TYPE OF VEG. FORCED TO'',F3.0,'' J='',I6)')
     &     ZIVDOM(JJ),JJ
        ENDIF

      ENDDO

!     5.1.4 Addition of polar values


      ZPOLS=0.
      ZPOLN=0.

      DO J=1,NLOEN(1)
        ZCOMPT(INT(ZIVDOM(J)))=ZCOMPT(INT(ZIVDOM(J)))+1.
      ENDDO

      ZPMAX=0.
      DO JT=1,JPTYVE
        IF (ZCOMPT(JT).GT.ZPMAX) THEN
          ZPMAX=ZCOMPT(JT)
          ZPOLN=REAL(JT)
        ENDIF
        ZCOMPT(JT)=0.
      ENDDO

      DO J=ITOGOS-NLOEN(NDGL),ITOGOS
        ZCOMPT(INT(ZIVDOM(J)))=ZCOMPT(INT(ZIVDOM(J)))+1.
      ENDDO

      ZPMAX=0.
      DO JT=1,JPTYVE
        IF (ZCOMPT(JT).GT.ZPMAX) THEN
          ZPMAX=ZCOMPT(JT)
          ZPOLS=REAL(JT)
        ENDIF
      ENDDO

      DO J=1,ITOGOS
        ZRES(J+NLOEN(1),1)=ZIVDOM(J)
      ENDDO
      DO J=1,NLOEN(1)
        ZRES(J,1)=ZPOLN
      ENDDO
      DO J=1,NLOEN(NDGL)
        ZRES(J+NLOEN(1)+ITOGOS,1)=ZPOLS
      ENDDO

!     5.2 Depth of soil, clay percent, sand percent


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF (ZPROF(JI,JJ).GE.9998.) THEN
            ZFLD(JI+2,JJ+2,1)=1.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
          ENDIF
          ZFLD(JI+2,JJ+2,2)=ZPROF(JI,JJ)
        ENDDO
      ENDDO
!  Interpolation of soil depth
      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      INFL2=1
      CALL INTER10(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,2),ZCMS(1,2),
     &            ZFLD(1,1,2),ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &            ZCMP(1,1),ZCMP(1,1),ZCMS(1,1),ZSPCM)
!  Interpolation of sand and clay
      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF (ZARG(JI,JJ).GE.9998..OR.ZSABL(JI,JJ).GE.9998.) THEN
            ZFLD(JI+2,JJ+2,1)=1.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
          ENDIF
          ZFLD(JI+2,JJ+2,3)=ZARG(JI,JJ)
          ZFLD(JI+2,JJ+2,4)=ZSABL(JI,JJ)
        ENDDO
      ENDDO
      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      DO JK=3,4
        CALL INTER10(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JK),ZCMS(1,JK),
     &   ZFLD(1,1,JK),ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &   ZCMP(1,1),ZCMP(1,1),ZCMS(1,1),ZSPCM)
      ENDDO

      INCHF=4
      INFCF=0
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)
      ITOGOS=ITOGO1
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMS,ZSPCM)

      DO JJ=1,ITOGOS
        IF ((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15)) THEN
          ZCMP(JJ,2)=0.09
          ZCMP(JJ,3)=0.
          ZCMP(JJ,4)=0.
        ENDIF
        IF (NINT(ZRES(JJ,1)).EQ.12) THEN
          ZCMP(JJ,2)=0.095
          ZCMP(JJ,3)=0.
          ZCMP(JJ,4)=0.
        ENDIF
        IF (ZCMP(JJ,2).GE.9998.) THEN
          ZRES(JJ,3)=ZCMS(JJ,2)
        ELSE
          ZRES(JJ,3)=ZCMP(JJ,2)
        ENDIF
        IF (ZCMP(JJ,3).GE.9998.) THEN
          ZRES(JJ,4)=ZCMS(JJ,3)
        ELSE
          ZRES(JJ,4)=ZCMP(JJ,3)
        ENDIF
        IF (ZCMP(JJ,4).GE.9998.) THEN
          ZRES(JJ,5)=ZCMS(JJ,4)
        ELSE
          ZRES(JJ,5)=ZCMP(JJ,4)
        ENDIF
      ENDDO


      ITOGOS=ITOGO1

!     5.3 Minimum surface resistance


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF (ZRSMIN(JI,JJ).GE.9998.) THEN
            ZFLD(JI+2,JJ+2,1)=1.
            ZFLD(JI+2,JJ+2,2)=9999.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
            ZFLD(JI+2,JJ+2,2)=1./ZRSMIN(JI,JJ)
          ENDIF
        ENDDO
      ENDDO

      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      INFL2=1
      CALL INTER9(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,2),ZFLD(1,1,2),
     &            ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &            ZCMP(1,1),ZCMP(1,1),ZSPCM)

      INCHF=INFL2+1
      INFCF=0
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)

      DO JJ=1,ITOGOS
        IF (ZCMP(JJ,2).LT.9998.) THEN
          ZRES(JJ,2)=1./ZCMP(JJ,2)
        ELSE
          ZRES(JJ,2)=9999.
        ENDIF
        IF ((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15).
     &   OR.(NINT(ZRES(JJ,1)).EQ.12).OR.(NINT(ZRES(JJ,1)).EQ.8)) THEN
          ZRES(JJ,2)=5000.
        ENDIF
        IF (ZRES(JJ,2).GE.9998.) THEN
          ZRES(JJ,2)=ZRSM(INT(ZRES(JJ,1)))
        ENDIF

      ENDDO

      ITOGOS=ITOGO1

!     5-4 Leaf Area Index


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF (NINT(ZLAI(JI,JJ,1)).EQ.9) THEN
            ZFLD(JI+2,JJ+2,1)=1.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
          ENDIF
          ZFLD(JI+2,JJ+2,2)=ZLAI(JI,JJ,1)
        ENDDO
      ENDDO

      DO JM=2,JPNMOIS
        DO JJ=1,JPLHS
          DO JI=1,2*JPLHS
            ZFLD(JI+2,JJ+2,JM+1)=ZLAI(JI,JJ,JM)
          ENDDO
        ENDDO
      ENDDO

      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      INFL2=1
      DO JM=1,JPNMOIS
        CALL INTER10(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JM+1),ZCMS(1,JM+1),
     &   ZFLD(1,1,JM+1),ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &   ZCMP(1,1),ZCMP(1,1),ZCMS(1,1),ZSPCM)
      ENDDO

      INCHF=JPNMOIS+1
      INFCF=0
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)
      ITOGOS=ITOGO1
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMS,ZSPCM)

      DO JM=1,JPNMOIS
        DO JJ=1,ITOGOS
          IF ((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15).OR.
     &     (NINT(ZRES(JJ,1)).EQ.12).OR.(NINT(ZRES(JJ,1)).EQ.8)) THEN
            ZCMP(JJ,JM+1)=0.
          ENDIF
          IF (ZCMP(JJ,JM+1).GE.8.) THEN
            ZRES(JJ,JM+JPNFIX+JPNMOIS)=ZCMS(JJ,JM+1)
          ELSE
            ZRES(JJ,JM+JPNFIX+JPNMOIS)=ZCMP(JJ,JM+1)
          ENDIF
        ENDDO
      ENDDO

      ITOGOS=ITOGO1

!     5.5 Roughness length of vegetation


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF ((ZZ0VEG(JI,JJ,1).GE.9998.).OR.(ZZ0VEG(JI,JJ,1).LT.0.001))
     &     THEN
            ZFLD(JI+2,JJ+2,1)=1.
            ZFLD(JI+2,JJ+2,2)=9999.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
            ZFLD(JI+2,JJ+2,2)=LOG(ZZ0VEG(JI,JJ,1))
          ENDIF
        ENDDO
      ENDDO

      DO JM=2,JPNMOIS
        DO JJ=1,JPLHS
          DO JI=1,2*JPLHS
            IF (ZZ0VEG(JI,JJ,JM).GE.9998..OR.ZZ0VEG(JI,JJ,JM).LT.0.001) 
     &       THEN
              ZFLD(JI+2,JJ+2,JM+1)=9999.
            ELSE
              ZFLD(JI+2,JJ+2,JM+1)=LOG(ZZ0VEG(JI,JJ,JM))
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      IJNT=JPJNT
      IINT=JPINT
      ILEN=NDGL*NDLON
      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      INFL2=1

      DO JM=1,JPNMOIS
        CALL INTER10(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JM+1),ZCMS(1,JM+1),
     &   ZFLD(1,1,JM+1),ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &   ZCMP(1,1),ZCMP(1,1),ZCMS(1,1),ZSPCM)
      ENDDO

      INCHF=JPNMOIS+1
      INFCF=0
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)
      ITOGOS=ITOGO1
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMS,ZSPCM)

      DO JM=1,JPNMOIS
        DO JJ=1,ITOGOS
          IF (ZCMP(JJ,JM+1).LT.9998.) THEN
            ZCMP(JJ,JM+1)=EXP(ZCMP(JJ,JM+1))
          ENDIF
          IF (NINT(ZRES(JJ,1)).EQ.12) THEN
            ZCMP(JJ,JM+1)=0.01
          ENDIF
          IF (NINT(ZRES(JJ,1)).EQ.8) THEN
            ZCMP(JJ,JM+1)=0.
          ENDIF
          IF ((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15)) THEN
            ZCMP(JJ,JM+1)=0.0024
          ENDIF
          IF (ZCMP(JJ,JM+1).GE.9998.) THEN
            ZRES(JJ,JM+JPNFIX+JPNMOIS*2)=ZCMS(JJ,JM+1)
          ELSE
            ZRES(JJ,JM+JPNFIX+JPNMOIS*2)=ZCMP(JJ,JM+1)
          ENDIF
        ENDDO
      ENDDO

      ITOGOS=ITOGO1

!     5.6 Albedo of dry soil, albedo of vegetation


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          ZFLD(JI+2,JJ+2,2)=ZALBV(JI,JJ)
          ZFLD(JI+2,JJ+2,3)=ZALBS(JI,JJ)
        ENDDO
      ENDDO

      INFL1=1
      DO JK=2,3
        CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JK),ZFLD(1,1,JK),
     &   ZSLAC,ZSLOC,ZCLOC)
      ENDDO

      INCHF=3
      INFCF=3
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)

      DO JJ=1,ITOGOS
        ZCALBV(JJ)=ZCMP(JJ,2)
        ZCALBS(JJ)=ZCMP(JJ,3)
      ENDDO

      ITOGOS=ITOGO1

!     5.7 Fraction of vegetation


      DO JJ=1,JPLHS
        DO JI=1,2*JPLHS
          IF (NINT(ZVEG(JI,JJ,1)).EQ.9) THEN
            ZFLD(JI+2,JJ+2,1)=1.
          ELSE
            ZFLD(JI+2,JJ+2,1)=0.
          ENDIF
          ZFLD(JI+2,JJ+2,2)=ZVEG(JI,JJ,1)
        ENDDO
      ENDDO
      DO JM=2,JPNMOIS
        DO JJ=1,JPLHS
          DO JI=1,2*JPLHS
            ZFLD(JI+2,JJ+2,JM+1)=ZVEG(JI,JJ,JM)
          ENDDO
        ENDDO
      ENDDO


      INFL1=1
      CALL INTER8(NDGL,NDLON,IJNT,IINT,INFL1,NPNPPC,ITOGOS,ICO,
     &            INJQ,INIQ,NLOEN(1),ILEN1,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
      INFL2=1

      DO JM=1,JPNMOIS
        CALL INTER10(NDGL,NDLON,IJNT,IINT,INFL2,NPNPPC,ITOGOS,ICO,
     &   INJQ,INIQ,NLOEN(1),ILEN1,ZCMP(1,JM+1),ZCMS(1,JM+1),
     &   ZFLD(1,1,JM+1),ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),
     &   ZCMP(1,1),ZCMP(1,1),ZCMS(1,1),ZSPCM)
      ENDDO

      INCHF=JPNMOIS+1
      INFCF=0
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMP,ZSPCM)
      ITOGOS=ITOGO1
      CALL POLADD (INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP
     &            ,ZCMS,ZSPCM)

      DO JM=1,JPNMOIS
        DO JJ=1,ITOGOS
          IF((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15).OR.
     &     (NINT(ZRES(JJ,1)).EQ.12).OR.(NINT(ZRES(JJ,1)).EQ.8)) THEN
            ZCMP(JJ,JM+1)=0.
          ENDIF
          IF (ZCMP(JJ,JM+1).GE.8.) THEN
            ZRES(JJ,JM+JPNFIX+JPNMOIS*3)=ZCMS(JJ,JM+1)
          ELSE
            ZRES(JJ,JM+JPNFIX+JPNMOIS*3)=ZCMP(JJ,JM+1)
          ENDIF
        ENDDO
      ENDDO

!     5.8 Correction of wrong values


!       Removed because unnecessary

!     ------------------------------------------------------------------

!     6- FINAL CALCULATIONS AND WRITING
!     ---------------------------------


!     6-1 Physical computations on the reduced Gaussian grid


      DO JJ=1,ITOGOS
        ZALBSAT1(JJ)=ZCALBS(JJ)
      ENDDO

      DO JM=1,JPNMOIS
        DO JJ=1,ITOGOS

!     roughness length (cinetic)

          ZRES(JJ,JM+JPNFIX+JPNMOIS*2)=SQRT
     &     ((RG*ZRES(JJ,JM+JPNFIX+JPNMOIS*2))**2 + ZZ0REL(JJ)**2)

!     roughness length (thermal)

          ZRES(JJ,JM+JPNFIX+JPNMOIS*4)=.1* ZRES(JJ,JM+JPNFIX+JPNMOIS*2)

!     albedo

          IF (NINT(ZRES(JJ,1)).EQ.12) THEN
            ZRES(JJ,JM+JPNFIX)=0.75
            ZRES(JJ,JPNFIX)=0.
          ELSEIF ((NINT(ZRES(JJ,1)).EQ.14).OR.(NINT(ZRES(JJ,1)).EQ.15)) 
     &     THEN
            ZRES(JJ,JM+JPNFIX)=ZTALBV(INT(ZRES(JJ,1)))
            ZRES(JJ,JPNFIX)=0.
          ELSE
            ZCALBS(JJ)=ZALBSAT1(JJ)
            ZRES(JJ,JM+JPNFIX)=ZRES(JJ,JM+JPNFIX+3*JPNMOIS)*ZCALBV(JJ)+
     &       (1.-ZRES(JJ,JM+JPNFIX+3*JPNMOIS))*ZCALBS(JJ)
            ZRES(JJ,JPNFIX)=ZCALBS(JJ)
          ENDIF

        ENDDO
      ENDDO

!       Securities against under- and overshoot

      DO JJ=1,ITOGOS
! DOM. VEGETATION TYPE
        ZRES(JJ,1)=MAX(1.,MIN(REAL(JPTYVE),ZRES(JJ,1)))
! MIN. STOMATAL RESISTANCE
        ZRES(JJ,2)=MAX(0.,ZRES(JJ,2))
! SOIL DEPTH
        ZRES(JJ,3)=MAX(0.05,ZRES(JJ,3))
! CLAY
        ZRES(JJ,4)=MAX(3.,MIN(58.,ZRES(JJ,4)))
! SAND
        ZRES(JJ,5)=MAX(6.,MIN(92.,ZRES(JJ,5)))
! CLAY+SAND
        ZSUM=MAX(100.,ZRES(JJ,4)+ZRES(JJ,5))
        ZRES(JJ,4)=ZRES(JJ,4)/ZSUM*100.
        ZRES(JJ,5)=ZRES(JJ,5)/ZSUM*100.
      ENDDO

      DO JM=1,JPNMOIS
        DO JJ=1,ITOGOS
! ALBEDO
          ZRES(JJ,JM+JPNFIX)=MAX(0.07,MIN(0.80,ZRES(JJ,JM+JPNFIX)))
! LAI
          ZRES(JJ,JM+JPNFIX+JPNMOIS)=MAX(0.,ZRES(JJ,JM+JPNFIX+JPNMOIS))
! Z0
          ZRES(JJ,JM+JPNFIX+2*JPNMOIS)=MAX(0.01,
     &     ZRES(JJ,JM+JPNFIX+2*JPNMOIS))
! VEGETATION FRACTION
          ZRES(JJ,JM+JPNFIX+3*JPNMOIS)=MAX(0.,MIN(1.,
     &     ZRES(JJ,JM+JPNFIX+3*JPNMOIS)))
        ENDDO
      ENDDO


!     6.2 Final writing on Arpege File as results



      CLPRF(1)='SURF'
      CLPRF(2)='SURF'
      CLPRF(3)='SURF'
      CLPRF(4)='SURF'
      CLPRF(5)='SURF'
      CLPRF(6)='SURF'
      CLPRF(7)='SURF'
      CLPRF(8)='SURF'
      CLPRF(9)='SURF'
      CLPRF(10)='SURF'
      CLPRF(11)='SURF'
      CLSUF(1)='IND.VEG.DOMIN'
      CLSUF(2)='RESI.STO.MIN'
      CLSUF(3)='EPAIS.SOL'
      CLSUF(4)='PROP.ARGILE'
      CLSUF(5)='PROP.SABLE'
      CLSUF(6)='ALBEDO.COMPL'
      CLSUF(7)='ALBEDO'
      CLSUF(8)='IND.FOLIAIRE'
      CLSUF(9)='Z0.FOIS.G'
      CLSUF(10)='PROP.VEGETATION'
      CLSUF(11)='GZ0.THERM'


      DO JJ=1,JPNFIX
        CALL FAIENC(IREP,INUMER1,CLPRF(JJ),INIVAU,CLSUF(JJ),
     &   ZRES(1,JJ),LLCOSP)
      ENDDO

      DO JM=1,JPNMOIS
        INUMER=10+JM
        WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)')JM
        IF(JM.NE.1) THEN
          CALL FAITOU(IREP,INUMER,LLNOMM,CLNOMF,CLSTTU,LLERFA,
     &     LLIMST,INIMES,INBARP,INBARI,CLNOMC)
          DO JJ=1,JPNFIX
            CALL FACOCH(IREP,INUMER1,INUMER,CLPRF(JJ),INIVAU,
     &       CLSUF(JJ))
          ENDDO
        ENDIF

        DO JK=1,JPNMEN
          CALL FAIENC(IREP,INUMER,CLPRF(JK+JPNFIX),INIVAU,
     &     CLSUF(JK+JPNFIX),
     &     ZRES(1,JPNFIX+(JK-1)*JPNMOIS+JM),LLCOSP)
        ENDDO


        IF (JM.NE.1) THEN
          CALL LFILAF(IREP,INUMER,LLTOUT)
          CALL FAIRME(IREP,INUMER,CLSTTF)
        ENDIF


      ENDDO


      CALL LFILAF(IREP,INUMER1,LLTOUT)
      CALL FAIRME(IREP,INUMER1,CLSTTF)
!*
!         DEALLOCATE TEMPORARY SPACE

      DEALLOCATE ( IVEG  )
      DEALLOCATE ( IVEGS )
      DEALLOCATE ( ISOL  )
      DEALLOCATE ( ZVEG )
      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZLAI )
      DEALLOCATE ( ZZ0VEG )
      DEALLOCATE ( ZPROF )
      DEALLOCATE ( ZALBS )
      DEALLOCATE ( ZALBV )
      DEALLOCATE ( ZALBSAT )
      DEALLOCATE ( ZRSMIN )
      DEALLOCATE ( ZARG )
      DEALLOCATE ( ZSABL )

      RETURN
      END SUBROUTINE INCLIC
