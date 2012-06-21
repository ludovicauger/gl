      SUBROUTINE INCLIS2

!**** *INCLIS2*

!     PURPOSE.
!     --------

!      Interpolation climatological fields of wind, temperature
!      moisture and  ozone

!**   INTERFACE.
!     ----------

!     CALL INCLIS2

!     METHOD.
!     -------

!      The climatology fields are read on unit Source (formatted)
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file Alti.Parm

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     FANDAR
!     INTER5
!     INTRV1
!     POLADD
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 95 .

!     MODIFICATIONS.
!     --------------
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - The climatology read may still have poles or not according to
!           LLFICP.
!         - Call to POLADD and write poles on FA files is still made.



      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLS   , ONLY : NPNPPS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RPI
      USE YOMGC    , ONLY : GM       ,GNORDL   ,GNORDM

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=160,JPLON=320,JPINT=JPLON+4,JPJNT=JPLAT+4,
     & JPNIV=30,JPFIEL=5)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNIV : Number of vertical levels in the Source grid
!     JPFIEL: Number of fields

      REAL ZS((NDGL+2)*NDLON,NFLEV),ZBO(NDGL+1),ZLONG(NDGL)
     &, ZU((NDGL+2)*NDLON),ZV((NDGL+2)*NDLON)
     &,ZSLAC(NDGL*NPNPPS)
     &,ZSLOC(NDLON*NPNPPS,NDGL),ZCLOC(NDLON*NPNPPS,NDGL)
      INTEGER INIP(NDGL+2)
      INTEGER IDATEF(11)

      REAL,ALLOCATABLE :: ZFLD(:,:)
      REAL ZCMP(NDGL*NDLON,JPNIV)
      REAL ZPSTD(JPNIV)
      CHARACTER CLNOMC*16, CLSTTF*6,CLCOM*80,CLPREF*4
      CHARACTER CLSUFF (JPFIEL)*20
      CHARACTER CFMT (JPFIEL)*10


!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------


!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( ZFLD(JPINT,JPJNT) )

      ZSPCM=0.5
      INUMC=10
      INUMP=11
      INUMS=12
      IREP=0
      INBARI=0
      INIV=0
      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPPS*NPNPPS
      INJQ=NDGL*NPNPPS
      INIQ=NDLON*NPNPPS
      CLNOMC='Const.Clim.Surfa'
      LLNOMM=.TRUE.
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=1
      LLCOSP=.FALSE.
      CLPREF='S'
      CLSUFF(1)='U-WIND'
      CLSUFF(2)='V-WIND'
      CLSUFF(3)='TEMPERATURE'
      CLSUFF(4)='WATER'
      CLSUFF(5)='OZONE'
      CFMT(1)='(10F8.2)'
      CFMT(2)='(10F8.2)'
      CFMT(3)='(10F8.2)'
      CFMT(4)='(8E10.2)'
      CFMT(5)='(8E10.2)'

!     ------------------------------------------------------------------
!*
!     2. DEFINITION OF THE SUBGRID AND READING.
!        --------------------------------------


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

      ZCONOR=1./REAL(NPNPPS)

      DO JJ=1,NDGL
        DO JL=1,NPNPPS
          ZSLAC((JJ-1)*NPNPPS+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPS)

        DO JI=1,NLOEN(JJ)*NPNPPS
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPS)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPS)*0.5))
        ENDDO
      ENDDO

!     2.1 Opens the files

      OPEN(INUMS,FILE='Source',FORM='FORMATTED',STATUS='OLD')
      CALL FAITOU (IREP,INUMC,LLNOMM,'Const.Clim','OLD',LLERFA,
     &             LLIMST,INIMES,INBARP,INBARI,CLNOMC)
      ZEPS=1.E-10
      IINF=0
      CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)
      CALL FAITOU (IREP,INUMP,LLNOMM,'Alti.Parm','NEW',LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      CALL FADIES (IREP,INUMC,IDATEF)
      CALL FANDAR (IREP,INUMP,IDATEF)

!     2.2 Reads levels

9000  FORMAT(E12.5)
      READ (INUMS,'(3I5)') IPNIV,IPLAT,IPLON
      READ (INUMS,'(10F8.0)')(ZPSTD(JL),JL=1,IPNIV)
      ZPSTD(1)=MIN(ZPSTD(1),STPRE(1))
      ZPSTD(IPNIV)=MAX(ZPSTD(IPNIV),STPRE(NFLEV))
      ILEN=NDGL*NDLON
      ILEN1=(NDGL+2)*NDLON
      IINT=JPINT
      IJNT=JPJNT

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE FIELDS
!        ------------------



      DO JF=1,JPFIEL
        DO JL=1,IPNIV
          DO JJ=3,JPLAT+2
            READ (INUMS,CFMT(JF)) (ZFLD(JI,JJ),JI=3,JPLON+2)
          ENDDO

!        Interpolation of N80 data (12 points)
          CALL INTER2 (NDGL,NDLON,IJNT,IINT,1,NPNPPS,ITOGOS
     &     ,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZCMP(1,JL),ZFLD,ZSLAC,ZSLOC
     &     ,ZCLOC)
        ENDDO

!        Vertical interpolation (linear in pressure)

        CALL INTRV1(ZCMP,ZS,ITOGOS,IPNIV,NFLEV,ZPSTD,STPRE,ILEN,ILEN1)

!         Addition of "polar" values

        ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
        CALL POLADD(NFLEV,NFLEV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS
     &   ,ZSPCM)

!         Writing

        DO JL=1,NFLEV
          CALL FAIENC (IREP,INUMP,CLPREF,JL,CLSUFF(JF)
     &     ,ZS(1,JL),LLCOSP)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     4. ROTATION OF U AND V
!        -------------------



      IF(NSTTYP.NE.1)THEN
        DO JL=1,NFLEV
          CALL FACILE (IREP,INUMP,CLPREF,JL,CLSUFF(1)
     &     ,ZU,LLCOSP)
          CALL FACILE (IREP,INUMP,CLPREF,JL,CLSUFF(2)
     &     ,ZV,LLCOSP)
          INDIK=NLOEN(1)*NDGSA
          DO JK=NDGSA,NDGEN
            DO JI=1,NLOEN(JK)
              INDIK=INDIK+1
              IOFF=JI+NSTAGP(JK)
              ZU(INDIK)= GNORDM(IOFF)*ZU(INDIK)+GNORDL(IOFF)*ZV(INDIK)
              ZV(INDIK)=-GNORDL(IOFF)*ZU(INDIK)+GNORDM(IOFF)*ZV(INDIK)
              ZU(INDIK)=ZU(INDIK)/GM(IOFF)
              ZV(INDIK)=ZV(INDIK)/GM(IOFF)
            ENDDO
          ENDDO
          CALL FAIENC (IREP,INUMP,CLPREF,JL,CLSUFF(1)
     &     ,ZU,LLCOSP)
          CALL FAIENC (IREP,INUMP,CLPREF,JL,CLSUFF(2)
     &     ,ZV,LLCOSP)
        ENDDO
      ENDIF
      CALL LFILAF (IREP,INUMP,.TRUE.)
      CALL FAIRME (IREP,INUMP,CLSTTF)
      CALL FAIRME (IREP,INUMC,CLSTTF)
      CLOSE(INUMS)
!*
!     6. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZFLD )

      RETURN
      END SUBROUTINE INCLIS2
