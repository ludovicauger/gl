      SUBROUTINE INCLIP

!**** *INCLIP*

!     PURPOSE.
!     --------

!      Interpolation of MARS sea surface temperatures

!**   INTERFACE.
!     ----------

!     CALL INCLIP

!     METHOD.
!     -------

!      The fields are read on unit 3
!      They are interpolated on the gaussian grid.
!      The SST anomaly is calculated for the month of the current forecast M.
!      The fields of surface, deep and relaxation temperature are updated
!      on the ocean and sea-ice with a constant anomaly for month M-1 to M+2
!      Finally they are written on Arpege files.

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

!         M. DEQUE  JULY 92 .

!     MODIFICATIONS.
!     --------------
!     Modified by R. EL Khatib : 94-03-08 comdeck YOMCLP
!     Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!       - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!         (assumed to be F).
!       - The climatology read may still have poles or not according to
!         LLFICP.
!       - Call to POLADD and write poles on FA files is still made.



      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLP   , ONLY : NPNPPP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI

      IMPLICIT LOGICAL(L)

      PARAMETER (JPLAT=320,JPLON=640,JPINT=JPLON+4,JPJNT=JPLAT+4
     &,JPNM1=-1,JPNM2=2)

!     JPLAT : Maximum number of latitudes of the Source grid.
!     JPLON : Maximum number of longitudes of the Source grid.
!     JPINT : Number of longitudes +4 for interpolation
!     JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                 +2 when INTER4 or INTER5 (odd JPLAT)
!     JPNM1,JPNM2 : The months IMOIS+JPNM1 to IMOIS+JPNM2 are processed

      REAL ZS((NDGL+2)*NDLON,3),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZSLAC(NDGL*NPNPPP)
     &,ZSLOC(NDLON*NPNPPP,NDGL),ZCLOC(NDLON*NPNPPP,NDGL)
     &,ZLSM((NDGL+2)*NDLON),ZTSO((NDGL+2)*NDLON)
     &,ZTPR((NDGL+2)*NDLON),ZTRE((NDGL+2)*NDLON)
      INTEGER INIP(NDGL+2),INIP0(JPLAT)

      REAL,ALLOCATABLE :: ZM(:),ZZ(:)
      REAL,ALLOCATABLE :: ZFLD(:)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6,CLCOM*80


!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------


!         ALLOCATE TEMPORARY SPACE

      ALLOCATE ( ZFLD(JPINT*JPJNT*3) )
      ALLOCATE ( ZM  (JPLON*JPLAT  ) )
      ALLOCATE ( ZZ  (JPLON*JPLAT  ) )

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

      ICO=NPNPPP*NPNPPP
      INJQ=NDGL*NPNPPP
      INIQ=NDLON*NPNPPP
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

      ZCONOR=1./REAL(NPNPPP)

      DO JJ=1,NDGL
        DO JL=1,NPNPPP
          ZSLAC((JJ-1)*NPNPPP+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPPP)

        DO JI=1,NLOEN(JJ)*NPNPPP
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPPP)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPPP)*0.5))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. SST ANOMALY.
!        ------------


!     3.1 Reads the Source file

      READ(3)IDAT1,IDAT2,IPLAT,(INIP0(J),J=1,MIN(JPLAT,IPLAT))
      IF(IPLAT.GT.JPLAT)THEN
        WRITE(6,FMT='('' JPLAT TOO SMALL '')')
        CALL ABOR1('INCLIP: ABOR1 CALLED')
      ENDIF
      READ(3)INPT,(ZZ(J),J=1,INPT)
      READ(3)INPT,(ZM(J),J=1,INPT)
      IMOIS=MOD(IDAT2/10000-1,100)+1
      IPLON=INIP0(IPLAT/2)
      IPJNT=IPLAT+4
      IPINT=IPLON+4
      INPTT=IPINT*IPJNT

!     3.2 Interpolation (12 pts)


      INDEX0=0
      INDEX1=2*IPINT+2
      DO JJ=1,IPLAT
        ZIM=REAL(INIP0(JJ))/REAL(IPLON)
        DO JI=1,IPLON
          IIPP=NINT(1.+REAL(JI-1)*ZIM)
          IIPP=1+MOD(IIPP-1,INIP0(JJ))
          ZFLD(INDEX1+JI)=ZM(INDEX0+IIPP)
          ZFLD(INDEX1+JI+INPTT)=ZZ(INDEX0+IIPP)
          ZFLD(INDEX1+JI+2*INPTT)=ZM(INDEX0+IIPP)*ZZ(INDEX0+IIPP)
        ENDDO
        INDEX0=INDEX0+INIP0(JJ)
        INDEX1=INDEX1+IPINT
      ENDDO
      ILEN=NDGL*NDLON
      ILEN1=(NDGL+2)*NDLON
      IPNIV=3
      CALL INTER2 (NDGL,NDLON,IPJNT,IPINT,IPNIV,NPNPPP,ITOGOS
     &,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZS,ZFLD,ZSLAC,ZSLOC,ZCLOC)

      ZSPCM=0.5
      ITOGO2=ITOGOS
!     ITOGO2 and ZS are overwritten
      CALL POLADD(IPNIV,IPNIV,NDGL,ITOGO2,ILEN1,NLOEN(1),INIP,ZS,ZSPCM)

!     3.4 Opens  Arpege file


      INUMER=40+IMOIS
      WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') IMOIS
      CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      ZEPS=1.E-10
      IINF=0
      CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)

!     3.5 Masked values


      INIV=0
      CALL FACILE (IREP,INUMER,'SURF',INIV,'IND.TERREMER'
     &               ,ZLSM,LLCOSP)
      DO JIPT=1,ITOGO2
        ZLFR=ZS(JIPT,1)
        ZST= ZS(JIPT,2)
        ZLST=ZS(JIPT,3)
        ZSFR=1-ZLFR
        ZSST=ZST-ZLST
        IF(ZLSM(JIPT).LT.ZSPCM)THEN
!            Sea on the target grid
          IF(ZSFR.LT..10)THEN
            ZS(JIPT,1)=ZLST/ZLFR
          ELSE
            ZS(JIPT,1)=ZSST/ZSFR
          ENDIF
        ELSE
!            Land on the target grid
          IF(ZLFR.LT..10)THEN
            ZS(JIPT,1)=ZSST/ZSFR
          ELSE
            ZS(JIPT,1)=ZLST/ZLFR
          ENDIF
        ENDIF
      ENDDO

!     3.6 Anomaly


      CALL FACILE (IREP,INUMER,'SURF',INIV,'TEMPERATURE'
     &               ,ZTSO,LLCOSP)
      DO JIPT=1,ITOGO2
        ZS(JIPT,1)=ZS(JIPT,1)-ZTSO(JIPT)
      ENDDO
      CALL FAIRME (IREP,INUMER,CLSTTF)

!     ------------------------------------------------------------------
!*
!     4. SST MODIFICATIONS
!        -----------------


      DO JMOIS=IMOIS+JPNM1,IMOIS+JPNM2
        IJMOIS=1+MOD(JMOIS+11,12)
        INUMER=40+IJMOIS
        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') IJMOIS
        CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &   INIMES,INBARP,INBARI,CLNOMC)
        CALL FACILE (IREP,INUMER,'SURF',INIV,'TEMPERATURE'
     &   ,ZTSO,LLCOSP)
        CALL FACILE (IREP,INUMER,'PROF',INIV,'TEMPERATURE'
     &   ,ZTPR,LLCOSP)
        CALL FACILE (IREP,INUMER,'RELA',INIV,'TEMPERATURE'
     &   ,ZTRE,LLCOSP)
        DO JIPT=1,ITOGO2
          IF(ZLSM(JIPT).LT.ZSPCM)THEN
            ZTSO(JIPT)=ZTSO(JIPT)+ZS(JIPT,1)
            ZTPR(JIPT)=ZTSO(JIPT)
            ZTRE(JIPT)=ZTSO(JIPT)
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

!     5. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZFLD )
      DEALLOCATE ( ZM   )
      DEALLOCATE ( ZZ   )

      RETURN
      END SUBROUTINE INCLIP
