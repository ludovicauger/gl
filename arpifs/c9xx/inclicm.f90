      SUBROUTINE INCLICM


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM
      USE YOMCST   , ONLY : RPI      ,RG

#ifdef DOC
!**** *INCLICM*

!     PURPOSE
!     -------
!     This routine modifies climatological fields necessary for the
!        soil-vegetation parametrization scheme on a limited rectangular
!        domain of the globe. It modifies the files
!        created by *INCLIA* and *INCLIC*.

!**   INTERFACE
!     ---------

!     CALL INCLICM

!     METHOD
!     ------
!     This routine modifies 5 fields wich characterize vegetation and soil :
!         - percentage of vegetation
!         - depth of the soil column
!         - minimum surface resistance
!         - dominant type of vegetation
!         - Leaf Area Index
!     The target grid is a Gaussian grid with rotation of the pole, "Schmidt"
!     stretching as well as reduction of the number of grid points towards the
!     pole of the final representation.
!     Input data are coming from NDVI indices over Europe. The source grid can
!     be any regular rectangular latitude by longitude grid, the first point
!     being at the SW edge, the longitude going eastwards, and the latitude
!     going northwards (the SE edge is before the NW edge).
!     The earth is supposed to be flat, i.e. the periodicity of the longitudes
!     as well as the symmetry of the latitudes is ignored; this program can be
!     used for a global source grid (although it has not been designed for 
!     this task), but the interpolation at the boundaries will not be optimal.
!     Inside the input domain, the variables are averaged in a rectangular
!     latitude x longitude box around each point of the target grid; the size
!     of the box is approximately twice the distance between two points in the
!     target grid.
!     The missing data have a negative value, and it is assumed that the
!     location of missing data is the same for each field.
!     Only two types of vegetation are considered in the input grid:
!     low vegetation (iveg=1) and high vegetation (iveg=3).
!     Outside the domain and over parts where data are missing, the original
!     type is kept. At the boundaries of the domain, a linear combination of
!     the old and new values is performed.

!     EXTERNALS
!     ---------
!       FAITOU
!       CHIEN
!       FAIENC
!       FACILE
!       LFILAF
!       FAIRME

!     AUTHORS
!     -------
!       M. DEQUE E. BAZILE AND D. GIARD July 96

!     MODIFICATIONS
!     -------------
!       Modified 98-08-10 by K. YESSAD:
!        - partial removal of LRPOLE option:
!          * LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!          * The climatology read may still have poles or not according to
!            LLFICP.
!          * Polar values calculations and write poles on FA files are still 
!            made (end of part 3).
!        - removal of GOTO instructions.
!        - removal of 'forbidden' DATA instructions.

#endif
      IMPLICIT LOGICAL(L)

      PARAMETER (JPINT=370,JPJNT=370)
      PARAMETER (PPSWLO=-10.95,PPSWLA=35.05,PPDLO=0.1,PPDLA=0.1)
      PARAMETER (PONDER=.25,JPTYVE=18)

!     JPINT: Number of latitudes of the original grid.
!     JPJNT: Number of longitudes of the original grid.
!     PPSWLO: Longitude (degree) of the South West corner of the domain
!     PPSWLA: Latitude (degree) of the South West corner of the domain
!     PPDLO: Longitude increment (degree) of the original grid.
!     PPDLA: Latitude increment (degree) of the original grid.

      REAL,ALLOCATABLE :: ZVEG0(:,:),ZLAI0(:,:),ZRSMIN0(:,:),
     & ZD20(:,:),ZIVEG0(:,:)
      REAL ZVEG1(NDLON*(NDGL+2)),ZLAI1(NDLON*(NDGL+2)),
     &     ZRSMIN1(NDLON*(NDGL+2)),ZD21(NDLON*(NDGL+2)),
     &     ZIVEG1(NDLON*(NDGL+2)),
     &     ZITM1(NDLON*(NDGL+2)),ZLAND1(NDLON*(NDGL+2)),
     &     ZGZ0V1(NDLON*(NDGL+2)),ZGZ0S1(NDLON*(NDGL+2)),
     &     ZALBV1(NDLON*(NDGL+2)),ZALBS1(NDLON*(NDGL+2))
      REAL ZZ0V(JPTYVE),ZALV(JPTYVE)
      CHARACTER CLSTTU*3, CLNOMF*14,CLNOMC*16,CLSTTF*4

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

      ALLOCATE(ZVEG0(JPJNT,JPINT))
      ALLOCATE(ZLAI0(JPJNT,JPINT))
      ALLOCATE(ZRSMIN0(JPJNT,JPINT))
      ALLOCATE(ZD20(JPJNT,JPINT))
      ALLOCATE(ZIVEG0(JPJNT,JPINT))

      INIMES=1
      INBARI=30
      INIV=0
      INBARP=0

      LLCOSP=.FALSE.
      LLERFA=.FALSE.
      LLNOMM=.TRUE.
      LLIMST=.TRUE.
      LLTOUT=.FALSE.
      LLFICP=.TRUE.

      CLSTTU='OLD'
      CLSTTF='KEEP'

      ZEPS=1.E-10
      ZRMAX=5000.
      ZGZ0N=0.01
      ZALBN=.070
      ZALBX=.800
      IINF=-1

!     Conversion into radians
      ZLOSW=PPSWLO*RPI/180.
      ZLASW=PPSWLA*RPI/180.
      ZDLO=PPDLO*RPI/180.
      ZDLA=PPDLA*RPI/180.
!     number of longitudes in a latitude circle for the source grid
      IPERIO=NINT(360./PPDLO)

!     Threshold defining the masked areas (ZITM.GT.ZSPCM) ;
!     should be 0.5 .
      ZSPCM=.5

!     * ZZ0V
      ZZ0V( 1)=0.15
      ZZ0V( 2)=0.02
      ZZ0V( 3)=2.00 
      ZZ0V( 4)=2.00
      ZZ0V( 5)=2.00
      ZZ0V( 6)=4.00
      ZZ0V( 7)=0.10
      ZZ0V( 8)=0.00
      ZZ0V( 9)=0.05
      ZZ0V(10)=0.02
      ZZ0V(11)=0.05
      ZZ0V(12)=0.01
      ZZ0V(13)=0.05
      ZZ0V(14)=0.0024
      ZZ0V(15)=0.0024
      ZZ0V(16)=0.10
      ZZ0V(17)=0.10
      ZZ0V(18)=2.00

!     * ZALV
      ZALV( 1)=0.200
      ZALV( 2)=0.200
      ZALV( 3)=0.100
      ZALV( 4)=0.110
      ZALV( 5)=0.120
      ZALV( 6)=0.120
      ZALV( 7)=0.200
      ZALV( 8)=0.400
      ZALV( 9)=0.160
      ZALV(10)=0.200
      ZALV(11)=0.250
      ZALV(12)=0.600
      ZALV(13)=0.120
      ZALV(14)=0.060
      ZALV(15)=0.060
      ZALV(16)=0.200
      ZALV(17)=0.200
      ZALV(18)=0.120

!     ------------------------------------------------------------------
!*
!     2. READING THE INPUT FILES.
!        ------------------------


!     0.1*0.1 degre data

      OPEN (1,FILE='veg')
      OPEN (2,FILE='lai')
      OPEN (3,FILE='rsmin')
      OPEN (4,FILE='d2')
      OPEN (5,FILE='iveg')
      READ (1,FMT='(E10.4)')((ZVEG0  (JJ,JI),JJ=1,JPJNT),JI=1,JPINT)
      READ (2,FMT='(E10.4)')((ZLAI0  (JJ,JI),JJ=1,JPJNT),JI=1,JPINT)
      READ (3,FMT='(E10.4)')((ZRSMIN0(JJ,JI),JJ=1,JPJNT),JI=1,JPINT)
      READ (4,FMT='(E10.4)')((ZD20   (JJ,JI),JJ=1,JPJNT),JI=1,JPINT)
      READ (5,FMT='(E10.4)')((ZIVEG0 (JJ,JI),JJ=1,JPJNT),JI=1,JPINT)
      CLOSE(1)
      CLOSE(2)
      CLOSE(3)
      CLOSE(4)
      CLOSE(5)

!     Arpege file

      INUM=11
      CLNOMF='Const.Clim'
      CLNOMC='Const.Clim.Surfa'

      ITYPTR=NSTTYP
      ITRONC=NSMAX
      LLGARD=.TRUE.

      ITOGOS=0
      DO JK=1,NDGL
        ITOGOS=ITOGOS+NLOEN(JK)
      ENDDO

      CALL FAITOU(IREP,INUM,LLNOMM,CLNOMF,CLSTTU,LLERFA,LLIMST,
     &            INIMES,INBARP,INBARI,CLNOMC)

      CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &           NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &           NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)

      CALL FACILE (IREP,INUM,'SURF',INIV,'IND.TERREMER',ZITM1  ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'PROP.VEGETAT',ZVEG1  ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'IND.FOLIAIRE',ZLAI1  ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'EPAIS.SOL   ',ZD21   ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'RESI.STO.MIN',ZRSMIN1,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZIVEG1 ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'PROP.TERRE  ',ZLAND1 ,LLCOSP)

      CALL FACILE (IREP,INUM,'SURF',INIV,'Z0.FOIS.G   ',ZGZ0V1 ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'ALBEDO      ',ZALBV1 ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'Z0REL.FOIS.G',ZGZ0S1 ,LLCOSP)
      CALL FACILE (IREP,INUM,'SURF',INIV,'ALBEDO.COMPL',ZALBS1 ,LLCOSP)

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE ARPEGE GRID.
!        ------------------------


      IF (LLFICP) THEN
        INDIK=NLOEN(1)
      ELSE   
        INDIK=0
      ENDIF   

      DO JK=1,NDGL
        DO JI=1,NLOEN(JK)
          INDIK=INDIK+1

!         * Only land points are considered here :        
          IF (ZITM1(INDIK).GT.ZSPCM) THEN

!           * Only points inside the domain or close to its
!             boundary are considered here.
!             ZZDLA : distance (radian) between two gridpoints in the ARPEGE
!              grid (rough estimate).
!             ICLA : latitude of the nearest point in the input grid 
!             IDLA : latitude radius of the box
!             ICLO : longitude of the nearest point in the input grid
!              (mod IPERIO) 
!             IDLO : longitude radius of the box
            ZZDLA=RPI/(GM(JI+NSTAGP(JK))*REAL(NDGL))
            ZZLAT= GELAT(JI+NSTAGP(JK)) 
            ICLA= NINT((ZZLAT-ZLASW)/ZDLA)+1 
            IDLA=INT(ZZDLA/ZDLA)
            IF (ICLA.GE.(1-IDLA).AND.ICLA.LE.(JPINT+IDLA)) THEN

              ZZLAM=GELAM(JI+NSTAGP(JK))
              ICLO= NINT((ZZLAM-ZLOSW)/ZDLO)+1      
              IDLO=INT(ZZDLA/(ZDLO*COS(ZZLAT)))
              IDLO=MIN(IDLO,JPJNT/4)
!             * I1LO : west edge of the box (mod IPERIO)
!               I2LO : east edge of the box (mod IPERIO)
!               I1LA : south edge of the box
!               I2LA : north edge of the box
              I1LO=MOD(ICLO-IDLO-1+2*IPERIO,IPERIO)+1
              I2LO=MOD(ICLO+IDLO-1+2*IPERIO,IPERIO)+1
              IF (I1LO.LE.JPJNT.OR.I2LO.LT.I1LO) THEN

                I1LA=MAX(1,ICLA-IDLA)
                I2LA=MIN(JPINT,ICLA+IDLA)
                IF (I1LO.GT.JPJNT) I1LO=1
                I2LO=MIN(JPJNT,I2LO)

                ZVEG=0.
                ZLAI=0.
                ZD2 =0.
                ZLSR=0.
                ZIVT1=0.
                ZIVT3=0.
                DO JLA=I1LA,I2LA
                  DO JLO=I1LO,I2LO
!                   * Fraction of vegetation
                    ZVEG=ZVEG+MAX(0.,ZVEG0(JLO,JLA))                   
!                   * Leaf area index
                    ZLAI=ZLAI+MAX(0.,ZLAI0(JLO,JLA))                   
!                   * Soil depth
                    ZD2 =ZD2 +MAX(0.,ZD20(JLO,JLA))                   
!                   * Ratio of Leaf Area Index to Minimal stomatal resistance
                    IF (ZRSMIN0(JLO,JLA).GT.ZEPS) THEN
                      ZLSR=ZLSR+MAX(0.,ZLAI0(JLO,JLA))/ZRSMIN0(JLO,JLA)
                    ENDIF
!                   * Type of vegetation
                    IF (NINT(ZIVEG0(JLO,JLA)).EQ.1) THEN
                      ZIVT1=ZIVT1+1.      
                    ELSEIF (NINT(ZIVEG0(JLO,JLA)).EQ.3) THEN
                      ZIVT3=ZIVT3+1.
                    ENDIF      
!                   * End of the two loops in the rectangular
!                     latitude x longitude box
                  ENDDO
                ENDDO
!               * ZIV : Number of non-missing data in the box
                ZIV=ZIVT1+ZIVT3
!               * ZPTL : Maximum number of land points in the box 
!                 (including the part of the box outside the domain)
                ZPTL=REAL((2*IDLA+1)*(2*IDLO+1))*ZLAND1(INDIK)
                ZPTL=MAX(ZIV,ZPTL)
!               * Choice of the dominant type of vegetation.
!                 The dominant vegetation must exceed 25% of the land part of
!                 the box, otherwise, the old type is kept.
                ZIVEG=ZIVEG1(INDIK)
                ZIVTM=PONDER*ZPTL
                IF (ZIVT1.GE.ZIVTM) THEN
                  ZIVEG=1.
                  ZIVTM=ZIVT1
                ENDIF
                IF (ZIVT3.GE.ZIVTM) THEN
                  ZIVEG=3.
                  ZIVTM=ZIVT3
                ENDIF
                ZIVEG1(INDIK)=ZIVEG
!               * For the other parameters, a linear combination is done with
!                 the weights ZW1 for the input data and ZW2 for the initial
!                 data.
                ZW1=1./ZPTL
                ZW2=1.-ZIV*ZW1
                ZVEG1(INDIK)= ZW1*ZVEG + ZW2*ZVEG1(INDIK)
                ZLAI1(INDIK)= ZW1*ZLAI + ZW2*ZLAI1(INDIK)
                ZD21 (INDIK)= ZW1*ZD2  + ZW2*ZD21 (INDIK)
                ZLSR1= ZW1*ZLSR + ZW2*ZLAI1(INDIK)/ZRSMIN1(INDIK)
                IF (ZLSR1.GT.ZEPS) THEN
                  ZRSMIN1(INDIK)=ZLAI1(INDIK)/ZLSR1
                ELSE
                  ZRSMIN1(INDIK)=ZRMAX
                ENDIF

!               * Correction of albedo and roughness length

                IF (ZW2.LT.PONDER) THEN 
                  IV=NINT(ZIVEG1(INDIK))
                  ZV=ZVEG1(INDIK) 
                  ZGZ0V1XX2=(RG*ZV*ZZ0V(IV))**2 + ZGZ0S1(INDIK)**2
                  ZGZ0V1(INDIK)=SQRT( ZGZ0V1XX2 )
                  ZALBV1(INDIK)=ZV*ZALV(IV) + (1.-ZV)*ZALBS1(INDIK)
                  ZGZ0V1(INDIK)=MAX(ZGZ0N,ZGZ0V1(INDIK))
                  ZALBV1(INDIK)=MAX(ZALBN,MIN(ZALBX,ZALBV1(INDIK)))
                ENDIF

              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!     ADDING THE POLES

      IF (LLFICP.AND.(ZITM1(1).GT.ZSPCM)) THEN
        IJK=1
        DO JI=1,NLOEN(1)
          IF (ZITM1(JI+NLOEN(1)).GT.ZSPCM) IJK=JI+NLOEN(1)
        ENDDO
        DO JI=1,NLOEN(1)
          ZVEG1  (JI)=ZVEG1  (IJK)
          ZLAI1  (JI)=ZLAI1  (IJK)
          ZD21   (JI)=ZD21   (IJK)
          ZRSMIN1(JI)=ZRSMIN1(IJK)
          ZIVEG1 (JI)=ZIVEG1 (IJK)
          ZGZ0V1 (JI)=ZGZ0V1 (IJK)
          ZALBV1 (JI)=ZALBV1 (IJK)
        ENDDO
      ENDIF
      IF (LLFICP.AND.(ZITM1(ITOGOS+2*NLOEN(1)).GT.ZSPCM)) THEN
        IJK=ITOGOS+2*NLOEN(1)
        DO JI=1,NLOEN(1)
          IF (ZITM1(JI+ITOGOS).GT.ZSPCM) IJK=JI+ITOGOS
        ENDDO
        DO JI=1,NLOEN(1)
          ZVEG1  (ITOGOS+NLOEN(1)+JI)=ZVEG1  (IJK)
          ZLAI1  (ITOGOS+NLOEN(1)+JI)=ZLAI1  (IJK)
          ZD21   (ITOGOS+NLOEN(1)+JI)=ZD21   (IJK)
          ZRSMIN1(ITOGOS+NLOEN(1)+JI)=ZRSMIN1(IJK)
          ZIVEG1 (ITOGOS+NLOEN(1)+JI)=ZIVEG1 (IJK)
          ZGZ0V1 (ITOGOS+NLOEN(1)+JI)=ZGZ0V1 (IJK)
          ZALBV1 (ITOGOS+NLOEN(1)+JI)=ZALBV1 (IJK)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------
!*
!     4. WRITING THE ARPEGE FILE.
!        ------------------------


      CALL FAIENC (IREP,INUM,'SURF',INIV,'PROP.VEGETAT',ZVEG1  ,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'IND.FOLIAIRE',ZLAI1  ,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'EPAIS.SOL   ',ZD21   ,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'RESI.STO.MIN',ZRSMIN1,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZIVEG1 ,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'Z0.FOIS.G   ',ZGZ0V1 ,LLCOSP)
      CALL FAIENC (IREP,INUM,'SURF',INIV,'ALBEDO      ',ZALBV1 ,LLCOSP)

      CALL LFILAF(IREP,INUM,LLTOUT)
      CALL FAIRME(IREP,INUM,CLSTTF)

      DEALLOCATE(ZVEG0)
      DEALLOCATE(ZLAI0)
      DEALLOCATE(ZRSMIN0)
      DEALLOCATE(ZD20)
      DEALLOCATE(ZIVEG0)

      RETURN
      END SUBROUTINE INCLICM
