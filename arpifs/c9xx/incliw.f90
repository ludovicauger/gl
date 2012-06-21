      SUBROUTINE INCLIW

!**** *INCLIW*

!     PURPOSE.
!     --------

!      Interpolation of surface temperature and moisture

!**   INTERFACE.
!     ----------

!     CALL INCLIW

!     METHOD.
!     -------

!      The fields are read on Source (formatted)
!      The Arpege frame is read on Const.Clim (Arpege format) with the LSM
!      They are interpolated on the gaussian grid.
!      Finally they are written on Soil.Parm (Arpege format)

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     FADIES
!     FANDAR
!     INTER2
!     INTER6
!     POLADD
!     FACILE
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 95 .

!     MODIFICATIONS.
!     --------------
!       D. Giard  22/10/1997 : call to INTER6 (one argument suppressed)
!       Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - The climatology read may still have poles or not according to
!           LLFICP.
!         - Call to POLADD and write poles on FA files is still made.


      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLW   , ONLY : NPNPPW
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=160,JPLON=320,JPINT=JPLON+4,JPJNT=JPLAT+4,
     &JPNMOI=12,JPFIEL=6)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNMOI: Number of months to be processed.
!     JPFIEL: Number of fields to be processed per month.

      REAL ZS((NDGL+2)*NDLON),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZLSMS(JPINT,JPJNT),ZLSMC((NDGL+2)*NDLON),ZLSMI((NDGL+2)*NDLON)
     &,ZSLAC(NDGL*NPNPPW)
     &,ZSLOC(NDLON*NPNPPW,NDGL),ZCLOC(NDLON*NPNPPW,NDGL)
      INTEGER INIP(NDGL+2)
      INTEGER IDATEF(11)

      REAL,ALLOCATABLE :: ZFLD(:,:)
      CHARACTER CLNOMC*16, CLSTTF*6,CLCOM*80,CLPREF*4,CLSUFF(JPFIEL)*12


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

      ICO=NPNPPW*NPNPPW
      INJQ=NDGL*NPNPPW
      INIQ=NDLON*NPNPPW
      CLNOMC='Const.Clim.Surfa'
      LLNOMM=.TRUE.
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=1
      LLCOSP=.FALSE.
      CLSUFF(1)='HUMIS'
      CLSUFF(2)='TEMPS'
      CLSUFF(3)='TEMPP'
      CLSUFF(4)='RESRS'
      CLSUFF(5)='RESRN'
      CLSUFF(6)='RESRP'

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

      ZCONOR=1./REAL(NPNPPW)

      DO JJ=1,NDGL
        DO JL=1,NPNPPW
          ZSLAC((JJ-1)*NPNPPW+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPW)

        DO JI=1,NLOEN(JJ)*NPNPPW
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPW)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPW)*0.5))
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
      CALL FAITOU (IREP,INUMP,LLNOMM,'Soil.Parm','NEW',LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      CALL FADIES (IREP,INUMC,IDATEF)
      CALL FANDAR (IREP,INUMP,IDATEF)

!     2.2 Reads Land-sea Masks

9000  FORMAT(E12.5)
      DO JJ=3,JPLAT+2
        READ (INUMS,9000) (ZLSMS(JI,JJ),JI=3,JPLON+2)
      ENDDO
      CALL FACILE (IREP,INUMC,'SURF',INIV,'IND.TERREMER'
     &               ,ZLSMC,LLCOSP)
      ILEN=NDGL*NDLON
      ILEN1=(NDGL+2)*NDLON
      IINT=JPINT
      IJNT=JPJNT
      IPNIV=1
      CALL INTER2 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPW,ITOGOS
     &,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZLSMI,ZLSMS,ZSLAC,ZSLOC,ZCLOC)

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE MONTH.
!        ------------------


      DO JFIEL=1,JPFIEL

        DO JMOIS=1,JPNMOI

          WRITE (UNIT=CLPREF,FMT='(''MO'',I2.2)') JMOIS
          DO JJ=3,JPLAT+2
            READ (INUMS,9000) (ZFLD(JI,JJ),JI=3,JPLON+2)
          ENDDO
!        Interpolation of N80 data with land/sea contrast (12 or 4 points)
          IDEB=NLOEN(0)+1
          CALL INTER6 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPW,ITOGOS
     &     ,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZS,ZFLD
     &     ,ZSLAC,ZSLOC,ZCLOC,ZLSMS,ZLSMC(IDEB),ZSPCM)

!         Addition of "polar" values

          ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
          CALL POLADD(IPNIV,IPNIV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS
     &     ,ZSPCM)

          CALL FAIENC (IREP,INUMP,CLPREF,INIV,CLSUFF(JFIEL)
     &     ,ZS,LLCOSP)

        ENDDO
      ENDDO
      CALL LFILAF (IREP,INUMP,.TRUE.)
      CALL FAIRME (IREP,INUMP,CLSTTF)
      CALL FAIRME (IREP,INUMC,CLSTTF)
      CLOSE(INUMS)
!*
!     4. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZFLD )

      RETURN
      END SUBROUTINE INCLIW
