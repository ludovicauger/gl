      SUBROUTINE INCLIR

!**** *INCLIR*

!     PURPOSE.
!     --------

!      Interpolation of aerosol fields

!**   INTERFACE.
!     ----------

!     CALL INCLIR

!     METHOD.
!     -------

!      The fields are read on unit 3
!      They are interpolated on the gaussian grid.
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     INTER2
!     POLADD
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  AUG 94 .

!     MODIFICATIONS.
!     --------------
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - Call to POLADD and write poles on FA files is still made.



      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLR   , ONLY : NPNPPR
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=32,JPLON=64,JPINT=JPLON+4,JPJNT=JPLAT+4,
     &JPNMOI=12,JPFIEL=4)

!     JPLAT : Number of latitudes of the Source grid.
!     JPLON : Number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNMOI: Number of months to be processed.
!     JPFIEL: Number of fields to be processed.

      REAL ZS((NDGL+2)*NDLON,JPFIEL),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZSLAC(NDGL*NPNPPR)
     &,ZSLOC(NDLON*NPNPPR,NDGL),ZCLOC(NDLON*NPNPPR,NDGL)
     &,ZZLA(JPLAT),ZZLO(JPLON)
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
      INIV=0
      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPPR*NPNPPR
      INJQ=NDGL*NPNPPR
      INIQ=NDLON*NPNPPR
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

      ZCONOR=1./REAL(NPNPPR)

      DO JJ=1,NDGL
        DO JL=1,NPNPPR
          ZSLAC((JJ-1)*NPNPPR+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPR)

        DO JI=1,NLOEN(JJ)*NPNPPR
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPR)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPR)*0.5))
        ENDDO
      ENDDO

!     2.1 Reads the source file

      READ(3,9901)ZZLA
      READ(3,9901)ZZLO
9901  FORMAT(5F15.4)
      DO JFI=1,JPFIEL
        DO JJ=3,JPLAT+2
          READ (3,9902) (ZFLD(JI,JJ),JI=3,JPLON+2)
          DO JI=3,JPLON+2
            ZFLD(JI,JJ)=ZFLD(JI,JJ)/100.
          ENDDO
        ENDDO
9902    FORMAT(12F6.2)

!        Horizontal interpolation (12 points)

        ILEN=NDGL*NDLON
        ILEN1=(NDGL+2)*NDLON
        IINT=JPINT
        IJNT=JPJNT
        IPNIV=1
        CALL INTER2 (NDGL,NDLON,IJNT,IINT,IPNIV,NPNPPR,ITOGOS
     &   ,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZS(1,JFI),ZFLD,ZSLAC,ZSLOC,ZCLOC)

!         Addition of "polar" values

        ZSPCM=0.5
        ITOGO2=ITOGOS
!         ITOGO2 and ZS are overwritten
        CALL POLADD(IPNIV,IPNIV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS(1,
     &   JFI)
     &   ,ZSPCM)
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. LOOP ON THE MONTH.
!        ------------------


      DO JMOIS=1,JPNMOI

!     3.1 Opens  Arpege file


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

!     Writing on Arpege file

        CALL FAIENC (IREP,INUMER,'SURF',INIV,'AEROS.SEA'
     &   ,ZS(1,1),LLCOSP)
        CALL FAIENC (IREP,INUMER,'SURF',INIV,'AEROS.LAND'
     &   ,ZS(1,2),LLCOSP)
        CALL FAIENC (IREP,INUMER,'SURF',INIV,'AEROS.URBAN'
     &   ,ZS(1,3),LLCOSP)
        CALL FAIENC (IREP,INUMER,'SURF',INIV,'AEROS.DESERT'
     &   ,ZS(1,4),LLCOSP)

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
      END SUBROUTINE INCLIR
