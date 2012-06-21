      SUBROUTINE INCLIO

!**** *INCLIO*

!     PURPOSE.
!     --------

!      Interpolation of initial ozone data

!**   INTERFACE.
!     ----------

!     CALL INCLIO

!     METHOD.
!     -------

!      The climatology fields are read on unit 14 (O3).
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file unit 20.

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

!         I. ORSOLINI OCT 92.

!     MODIFICATIONS.
!     --------------
!     Modified by R. EL Khatib : 94-03-08 comdeck YOMCLO
!     Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!       - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!         (assumed to be F).
!       - Call to POLADD and write poles on FA files is still made.



      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLO   , ONLY : NPNPPO
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RPI      ,RMD      ,RMO3

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=180,JPLON=360,JPINT=JPLON+4,JPJNT=JPLAT+4,
     &JPNIV=32,JPNCH=1,JPLDAT=11)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNIV : Number of pressure levels of the Source grid.
!     JPNCH : Number of fields
!     JPLDAT: Dimension of the array *IDATEF*

      REAL ZS((NDGL+2)*NDLON,NFLEV),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZCMP(NDGL*NDLON,JPNIV),ZSINLA(NDGL+2),ZSLAC(NDGL*NPNPPO)
     &,ZSLOC(NDLON*NPNPPO,NDGL),ZCLOC(NDLON*NPNPPO,NDGL)
      INTEGER INIP(NDGL+2),INOZPA(NDGL+2)
      INTEGER IDATEF(JPLDAT)
      CHARACTER CLPREF*4

      REAL,ALLOCATABLE :: ZFLD(:,:,:)
      REAL ZP0(JPNIV)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6,CLCOM*2
      CHARACTER CLSUFF (JPNCH)*20


!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

!*
!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( ZFLD(JPINT,JPJNT,JPNIV) )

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
      DO J=1,NDGL
        INIP(J+1)=NLOEN(J)
        INOZPA(J+1)=NMEN(J)
        ZSINLA(J+1)=RMU(J)
      ENDDO
      INIP(1)=NLOEN(1)
      INOZPA(1)=NMEN(1)
      ZSINLA(1)=1.
      INIP(NDGL+2)=NLOEN(NDGL)
      INOZPA(NDGL+2)=NMEN(NDGL)
      ZSINLA(NDGL+2)=-1.

      ICO=NPNPPO*NPNPPO
      INJQ=NDGL*NPNPPO
      INIQ=NDLON*NPNPPO

!     Arpege file :  Field identifiers

      CLPREF='S'
      CLSUFF(1)='EMR.OZONE'
      CLNOMC='Const.Clim.Surfa'
      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=NFLEV*JPNCH
      LLCOSP=.FALSE.
      INUMER=20
      CLNOMF='Clim.EMR'
      CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      ZEPS=1.E-10
      IINF=0
      CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)
      DO JD=1,JPLDAT
        IDATEF(JD)=0
      ENDDO
      IDATEF(1)=1
      IDATEF(2)=7
      IDATEF(3)=15
      IDATEF(6)=1
      CALL FANDAR (IREP,INUMER,IDATEF)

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

      ZCONOR=1./REAL(NPNPPO)

      DO JJ=1,NDGL
        DO JL=1,NPNPPO
          ZSLAC((JJ-1)*NPNPPO+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPO)

        DO JI=1,NLOEN(JJ)*NPNPPO
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPO)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPO)*0.5))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE FIELDS.
!        -------------------


      DO JCH=1,JPNCH
        INSOUR=14
        READ(INSOUR,*)ICH,IPNIV,IPLAT,IPLON
        WRITE(NULOUT,FMT='('' ICH'',I3,'' IPNIV'',I3,'' IPLAT'',I4,
     &   '' IPLON'',I4)')  ICH,IPNIV,IPLAT,IPLON
        READ(INSOUR,*)ZP0
        IF(JCH.EQ.1)THEN
          WRITE(NULOUT,FMT='('' PRESSURE LEVELS'')')
          WRITE(NULOUT,FMT='(10F8.0)')ZP0
        ENDIF
        DO JL=1,IPNIV
          READ (INSOUR,*)((ZFLD(JI,JJ,JL),JJ=3,IPLAT+2),JI=3,IPLON+2)

!     If one wants to use INTER2 or INTER3 ,one must read with JJ=3,IPLAT+2
!     In this case, and if IPLAT is odd, one must replace ZFLD(JJ) by
!     (ZFLD(JJ)+ZFLD(JJ+1))/2 for JJ=3,IPLAT+1 and define JPJNT=IPLAT+3

          DO JI=3,IPLON+2
            DO JJ=3,IPLAT+2
              ZFLD(JI,JJ,JL)=ZFLD(JI,JJ,JL)*RMO3/RMD
            ENDDO
          ENDDO
        ENDDO

!        Horizontal interpolation (12 points)

        ILEN=NDGL*NDLON
        ILEN1=(NDGL+2)*NDLON
        IINT=JPINT
        IJNT=JPJNT
        CALL INTER2 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPO,ITOGOS
     &   ,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)

!        Vertical interpolation (linear in pressure)

        CALL INTRV1(ZCMP,ZS,ITOGOS,IPNIV,NFLEV,ZP0,STPRE,ILEN,ILEN1)

!         Addition of "polar" values

        ZSPCM=0.5
        ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
        CALL POLADD(NFLEV,NFLEV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS,
     &   ZSPCM)

!     Writing on Arpege file

        DO JL=1,NFLEV
          CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFF(JCH),
     &     ZS(1,JL),LLCOSP)
        ENDDO

      ENDDO

      CALL LFILAF (IREP,INUMER,.TRUE.)
      CALL FAIRME (IREP,INUMER,CLSTTF)
!*
!     4. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZFLD )

      RETURN
      END SUBROUTINE INCLIO
