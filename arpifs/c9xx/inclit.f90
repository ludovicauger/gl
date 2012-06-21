      SUBROUTINE INCLIT

!**** *INCLIT*

!     PURPOSE.
!     --------

!      Interpolation of AMIP sea surface temperatures

!**   INTERFACE.
!     ----------

!     CALL INCLIT

!     METHOD.
!     -------

!      The fields are read on unit 3
!      They are interpolated on the gaussian grid.
!      The fields of surface, deep and relaxation temperature are updated
!      on the ocean and sea-ice.
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     INTER2
!     POLADD
!     FACILE
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  FEB 92 .

!     MODIFICATIONS.
!     --------------

!        M. Deque FEB 94 : correction of Gibbs orography
!        Modified by R. EL Khatib : 94-03-08 comdeck YOMCLT
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - The climatology read may still have poles or not according to
!           LLFICP.
!         - Call to POLADD and write poles on FA files is still made.


      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLT   , ONLY : NPNPPT
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMCST   , ONLY : RPI      ,RG       ,RTT
      USE YOMPHY1  , ONLY : TMERGL

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=216,JPLON=432,JPINT=JPLON+4,JPJNT=JPLAT+4,
     &JPNMOI=12)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNMOI: Number of months to be processed.

      REAL ZS((NDGL+2)*NDLON),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZSLAC(NDGL*NPNPPT)
     &,ZSLOC(NDLON*NPNPPT,NDGL),ZCLOC(NDLON*NPNPPT,NDGL)
     &,ZLSM((NDGL+2)*NDLON),ZTSO((NDGL+2)*NDLON)
     &,ZTPR((NDGL+2)*NDLON),ZTRE((NDGL+2)*NDLON)
     &,  ZGEO((NDGL+2)*NDLON)
      INTEGER INIP(NDGL+2)

      REAL,ALLOCATABLE :: ZFLD(:,:)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6,CLCOM*80


!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------


!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( ZFLD(JPINT,JPJNT) )

      IREP=0
      INBARI=0
      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPPT*NPNPPT
      INJQ=NDGL*NPNPPT
      INIQ=NDLON*NPNPPT
      CLNOMC='Const.Clim.Surfa'
      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=1
      LLCOSP=.FALSE.

!     ------------------------------------------------------------------
!*
!     2. DEFINITION OF THE SUBGRID.
!        --------------------------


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

      ZCONOR=1./REAL(NPNPPT)

      DO JJ=1,NDGL
        DO JL=1,NPNPPT
          ZSLAC((JJ-1)*NPNPPT+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPT)

        DO JI=1,NLOEN(JJ)*NPNPPT
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPT)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPT)*0.5))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE MONTH.
!        ------------------


      DO JMOIS=1,JPNMOI

!     3.1 Opens  Arpege files and begins to read Source files


        INUMER=40+JMOIS
        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
        CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &   INIMES,INBARP,INBARI,CLNOMC)
        ZEPS=1.E-10
        IINF=0
        CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &   ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &   ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &   ,ZEPS,LLFICP,NULOUT)
        INIV=0
        CALL FACILE (IREP,INUMER,'SURF',INIV,'GEOPOTENTIEL'
     &   ,ZGEO,LLCOSP)
!       TO AVOID THAT INTERPOLATION OR OROGRAPHY CORRECTION CREATE OR
!       REMOVE SEA-ICE, A SUFFICIENT THRESHOLD (ZEPST) MUST BE USED
!       SINCE AMIP SST ARE CLOSE TO TMERGL OVER THE WHOLE ICE PACK
        ZEPST=2.
        DO JJ=3,JPLAT+2
          READ (3) (ZFLD(JI,JJ),JI=3,JPLON+2)
          DO JI=3,JPLON+2
            IF (ZFLD(JI,JJ).GT.140.) THEN

!               Floating ice : ZFLD is in Kelvin
              ZFLD(JI,JJ)=MIN(ZFLD(JI,JJ),
     &         TMERGL-ZEPST)
            ELSE

!               Sea : ZFLD was in Celsius and is transformed to Kelvin
              ZFLD(JI,JJ)=MAX(ZFLD(JI,JJ)+RTT,
     &         TMERGL+ZEPST)
            ENDIF
          ENDDO
        ENDDO

!        Horizontal interpolation (12 points)

        ILEN=NDGL*NDLON
        ILEN1=(NDGL+2)*NDLON
        IINT=JPINT
        IJNT=JPJNT
        IPNIV=1
        CALL INTER2 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPT,ITOGOS
     &   ,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZS,ZFLD,ZSLAC,ZSLOC,ZCLOC)

!         Addition of "polar" values

        ZSPCM=0.5
        ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
        CALL POLADD(IPNIV,IPNIV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS,
     &   ZSPCM)

!     Reading and writing on Arpege file

        CALL FACILE (IREP,INUMER,'SURF',INIV,'IND.TERREMER'
     &   ,ZLSM,LLCOSP)
        CALL FACILE (IREP,INUMER,'SURF',INIV,'TEMPERATURE'
     &   ,ZTSO,LLCOSP)
        CALL FACILE (IREP,INUMER,'PROF',INIV,'TEMPERATURE'
     &   ,ZTPR,LLCOSP)
        CALL FACILE (IREP,INUMER,'RELA',INIV,'TEMPERATURE'
     &   ,ZTRE,LLCOSP)
        DO JJT=1,ITOGO2
          IF(ZLSM(JJT).LT.ZSPCM)THEN
            ZTSO(JJT)=ZS(JJT) +RDTDZ1/RG*ZGEO(JJT)
          ENDIF
        ENDDO
        CALL FAIENC (IREP,INUMER,'SURF',INIV,'TEMPERATURE'
     &   ,ZTSO,LLCOSP)
        CALL FAIENC (IREP,INUMER,'PROF',INIV,'TEMPERATURE'
     &   ,ZTPR,LLCOSP)
        CALL FAIENC (IREP,INUMER,'RELA',INIV,'TEMPERATURE'
     &   ,ZTRE,LLCOSP)

        IF(JMOIS.EQ.1)THEN
          CALL LFILAF (IREP,INUMER,.TRUE.)
        ELSE
          LLIMST=.FALSE.
        ENDIF
        CALL FAIRME (IREP,INUMER,CLSTTF)

      ENDDO

!*
!     4. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZFLD )

      RETURN
      END SUBROUTINE INCLIT
