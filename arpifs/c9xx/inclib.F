      SUBROUTINE INCLIB

!**** *INCLIB*

!     PURPOSE.
!     --------

!      Interpolation of the fields used in the linear photochemical
!      parameterization od ozone

!**   INTERFACE.
!     ----------

!     CALL INCLIB

!     METHOD.
!     -------

!      The fields are read on units 11,12,...,22 (one unit per month).
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     FACADE
!     FAITOU
!     CHIEN
!     INTER5
!     INTRV1
!     POLADD
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 91 .

!     MODIFICATIONS.
!     --------------

!        modified by M. Deque 91-06-01 (mixing ratio in mass instead of volume)
!        Modified by R. EL Khatib : 94-03-08 comdeck YOMCLB
!        modified by M. Deque 95-10-30 (new input fields)
!        modified by M. Deque 96-05-02 (new input fields)


      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLB   , ONLY : NPNPPB
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NQUAD    ,LRPOLE
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,TEQREF   ,RNLGINC
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RPI      ,RNAVO    ,RMD      ,RMO3

      IMPLICIT LOGICAL(L)

!     PARAMETER (JPLAT=31,JPLON=2,JPINT=JPLON+4,JPJNT=JPLAT+2,
!    $JPNIV=32,JPNMOI=12,JPNCH=7)
!     PARAMETER (JPLAT=36,JPLON=2,JPINT=JPLON+4,JPJNT=JPLAT+4,
!    $JPNIV=40,JPNMOI=12,JPNCH=7)
      PARAMETER (JPLAT=64,JPLON=2,JPINT=JPLON+4,JPJNT=JPLAT+4,
     &JPNIV=26,JPNMOI=12,JPNCH=7)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER8 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNIV : Number of pressure levels of the Source grid.
!     JPNMOI: Number of months to be processed.
!     JPNCH : Number of fields

      REAL ZS((NDGL+2)*NDLON,NFLEV),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZCMP(NDGL*NDLON,JPNIV),ZSINLA(NDGNH+1),ZSLAC(NDGL*NPNPPB)
     &,ZSLOC(NDLON*NPNPPB,NDGL),ZCLOC(NDLON*NPNPPB,NDGL)
      INTEGER INIP(NDGL+2),INOZPA(NDGL+2)
      CHARACTER CLPREF(NFLEV)*4

      REAL,ALLOCATABLE :: ZFLD(:,:,:)
      REAL ZP0(JPNIV),ZP1(JPINT,JPJNT,JPNIV),ZP(NDGL*NDLON,JPNIV) 
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6,CLCOM*2
      CHARACTER CLSUFF (JPNCH)*20
      LOGICAL LLTOUT,LLIMST,LLCOSP,LLGARD,LLNOMM,LLERFA,LLOLD

#include "namgem.h"

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------


!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( ZFLD(JPINT,JPJNT,JPNIV) )


      IREP=0
      INBARI=0
      CALL POSNAM(NULNAM,'NAMGEM')
      READ(NULNAM,NAMGEM)
      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPPB*NPNPPB
      INJQ=NDGL*NPNPPB
      INIQ=NDLON*NPNPPB
      ZEPS=1.E-06

!     Arpege files :  Field identifiers

      DO JL=1,NFLEV
        WRITE(UNIT=CLPREF(JL),FMT='(''S'',I3.3)')JL
      ENDDO
      DO JC=1,JPNCH
        WRITE(UNIT=CLSUFF(JC),FMT='(''OZONE.A'',I1)')JC
      ENDDO

!        Definition of the "CADRE" of ARPEGE files.

      CLNOMC='Const.Clim.Surfa'
      ITYPTR=NSTTYP
      ITRONC=NSMAX
      LLGARD=.TRUE.

      INOZPA(1)=0
      INIP(1)=NLOEN(1)
      ZSINLA(1)=1.
      DO J=2,NDGNH+1
        INOZPA(J)=NMEN(J-1)
        INIP(J)=NLOEN(J-1)
        ZSINLA(J)=RMU(J-1)
      ENDDO

!     CALL FACADE (CLNOMC,ITYPTR,SLAPO,GLOPO,SLOPO,FACDI,
!    $             ITRONC,NDGL+2,NDLON,INIP(1),INOZPA(1),ZSINLA(1),
!    $             NFLEV,VP00,VALH,VBH,LLGARD)

      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=NFLEV*JPNCH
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

      ZCONOR=1./REAL(NPNPPB)

      DO JJ=1,NDGL
        DO JL=1,NPNPPB
          ZSLAC((JJ-1)*NPNPPB+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPB)

        DO JI=1,NLOEN(JJ)*NPNPPB
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPB)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPB)*0.5))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE MONTH.
!        ------------------


      DO JMOIS=1,JPNMOI

!     3.1 Opens  Arpege files and begins to read Source files


        INSOUR=10+JMOIS
        INUMER=40+JMOIS
        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
        CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &   INIMES,INBARP,INBARI,CLNOMC)
        ZEPS=1.E-10
        IINF=0
        CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &   ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &   ,VP00,VALH,VBH,LRPOLE,NQUAD,IINF,NDGSA,NDGEN
     &   ,ZEPS,LLFICP,NULOUT)

!        Read the header of Source file

        ILCOM=0
311     CLCOM=' '
!      READ(INSOUR)CLCOM
!      ILCOM=ILCOM+1
!      WRITE(NULOUT,FMT='(A80)')CLCOM
!      IF(CLCOM.NE.'**')GO TO 311
        READ(INSOUR)IPNCH
        WRITE(NULOUT,FMT='('' IPNCH '',I3)')IPNCH

!     3.2 Loop on the fields


        DO JCH=1,IPNCH

          READ(INSOUR)ICH,IPNIV,IPLAT,IPLON
          WRITE(NULOUT,FMT='('' ICH'',I3,'' IPNIV'',I3,'' IPLAT'',I4,
     &     '' IPLON'',I4)')  ICH,IPNIV,IPLAT,IPLON
          WRITE(NULOUT,FMT='('' ICH'',I3,'' JPNIV'',I3,'' JPLAT'',I4,
     &     '' JPLON'',I4)')  ICH,JPNIV,JPLAT,JPLON
          IF(IPNIV.NE.JPNIV.OR.IPLAT.NE.JPLAT.OR.IPLON.NE.JPLON) THEN
            WRITE(NULOUT,FMT='('' ERROR: BAD SIZE OF INPUT FIELDS'')')
            CALL ABOR1('INCLIB: ABOR1 CALLED')
          ENDIF
!     READ(INSOUR)ZP0
          READ (INSOUR)((ZP1(3,JJ,JL),JJ=3,IPLAT+2),JL=1,JPNIV)
          IF(JCH.EQ.1.AND.JMOIS.EQ.1)THEN
            WRITE(NULOUT,FMT='('' PRESSURE LEVELS'')')
!        WRITE(NULOUT,FMT='(10F8.0)')(ZP0(JL),JL=1,JPNIV)
            WRITE(NULOUT,FMT='(10F8.0)')(ZP1(3,3,JL),JL=1,JPNIV)
          ENDIF
          DO JL=1,IPNIV
!        READ (INSOUR)((ZFLD(JI,JJ,JL),JJ=2,IPLAT+1),JI=3,IPLON+2)
            READ (INSOUR)((ZFLD(JI,JJ,JL),JJ=3,IPLAT+2),JI=3,IPLON+2)

            DO JI=3,IPLON+2
!        DO 325 JJ=2,IPLAT+1
              DO JJ=3,IPLAT+2
                IF(JCH.EQ.1.OR.JCH.EQ.2.OR.JCH.EQ.5)THEN
                  ZFLD(JI,JJ,JL)=ZFLD(JI,JJ,JL)*RMO3/RMD
                ELSEIF(JCH.EQ.6)THEN
                  ZFLD(JI,JJ,JL)=ZFLD(JI,JJ,JL)*RMO3*10./RNAVO
                ELSEIF(JCH.EQ.7)THEN
                  ZFLD(JI,JJ,JL)=ZFLD(JI,JJ,JL)*.1*RNAVO/RMD
                ENDIF
              ENDDO
              DO JJ=3,IPLAT+2
                ZP1(4,JJ,JL)=ZP1(3,JJ,JL)
              ENDDO
            ENDDO
          ENDDO

!        Horizontal interpolation (4 points)

          ILEN=NDGL*NDLON
          ILEN1=(NDGL+2)*NDLON
          IINT=JPINT
          IJNT=JPJNT
!     CALL INTER5 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPB,ITOGOS
          CALL INTER8 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPB,ITOGOS
     &     ,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)
          IF(JCH.EQ.1.AND.JMOIS.EQ.1)THEN
            CALL INTER8 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPB,ITOGOS
     &       ,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZP,ZP1,ZSLAC,ZSLOC,ZCLOC)
          ENDIF

!        Vertical interpolation (linear in pressure)

!     CALL INTRV1(ZCMP,ZS,ITOGOS,IPNIV,NFLEV,ZP0,STPRE,ILEN,ILEN1)
          CALL INTRV2(ZCMP,ZS,ITOGOS,IPNIV,NFLEV,ZP, STPRE,ILEN,ILEN1)

!         Addition of "polar" values

          ZSPCM=0.5
          ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
          CALL POLADD(NFLEV,NFLEV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS,
     &     ZSPCM)

!     Writing on Arpege file

          DO JL=1,NFLEV
            CALL FAIENC (IREP,INUMER,CLPREF(JL),JL,CLSUFF(JCH),
     &       ZS(1,JL),LLCOSP)
          ENDDO

        ENDDO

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
      END SUBROUTINE INCLIB
