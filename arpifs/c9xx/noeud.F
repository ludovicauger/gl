      SUBROUTINE NOEUD

!**** *NOEUD*  - Routine which controls the job at configuration 926

!     Purpose.
!     --------
!           Control of the job in configuration 926. There one goes from
!       original ARPEGE file to final ARPEGE file with different
!       geometries - possible another truncation, pole of rotation,
!       stretching, definition of collocation grid, definition of
!       vertical levels,options for orography.
!           This configuration should also produce file ARPEGE/ALADIN
!       according to geometry of ALADIN.

!**   Interface.
!     ----------
!        *CALL* *NOEUD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMCT0
!        YOMCST
!        YOMLUN
!        YOMGEM
!        YOMLEG
!        YOMLAP
!        YOMOP
!        YOMPHY
!        YOEPHY
!        YOM926
!        YOMRGRI

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        CHIEN
!        DJINN
!        SAC
!        GAC
!        CORDON
!        GAIN

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 91-11-19
!        Modified : 92-09-17 R. El Khatib (file identificator in option)
!        Modified : 92-11-20 R. El Khatib (Cleanings)
!        Modified : 92-11-26 M. Hortal  ECMWF (NCLIMA=2 option added)
!        Modified : 96-06-04 M. Deque (cleaning NFLEVG)
!     ------------------------------------------------------------------

      USE PARDIM   , ONLY : JPMXLE   ,JPMXGL
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NFLEVG   ,NSMAX    ,NCMAX
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LMLTSK   ,LSLAG    ,
     &            LRPOLE   ,LELAM
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NINISH   ,NINIGG   ,
     &            NULCL1   ,NULCL2   ,NULUSR1  ,NULUSR2  ,NULUSR3
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLEG   , ONLY : RMU
      USE YOMOP    , ONLY : CFNISH
      USE YOMPHY   , ONLY : LMPHYS   ,LREASUR
      USE YOEPHY   , ONLY : LEPHYS
      USE YOM926   , ONLY : CFNORO   ,CIDEN    ,NJOB     ,NSEGM    ,
     &            NCLIMA   ,NOROG    ,RCORD    ,WSMAX2   ,WDMAX2   ,
     &            WCMAX2   ,LSPCH    ,LNEIG1   ,LNEIG2   ,LANISO
      USE YOMVV1   , ONLY : VVP00    ,DVALH    ,DVBH
      USE YOMRGRI  , ONLY : NRGRI    ,RALIAS

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!*    Local arrays.

      CHARACTER*16 CLNOMCA, CLFN926, CLNGRCA, CLGR926
      CHARACTER*16 CLFA1, CLSTAT, CLOROCA
      CHARACTER*16 CLCLI1,  CLCLI2, CLCAD1,  CLCAD2
      CHARACTER*4  CLMONTH
      CHARACTER*8  CLIDEN

      INTEGER INLOPA(0:641),INOZPA(0:641)
      INTEGER IDATEF(11),   ILMO(12)

      INTEGER I2NLOP(0:NDGNH),I2NOZP(0:NDGNH)

      REAL    ZVALH(0:100),ZVAH(0:100),ZVBH(0:100)
      REAL    ZSINLA(0:641)

      REAL    Z2SINLA(0:NDGNH)

      REAL    ZCLAT(NDGL*NDLON),  ZCLONG(NDGL*NDLON)

!     ------------------------------------------------------------------

!     Job Split:
!                       IJOB = 0    Preliminary Job:
!                                                    prepare *NAMELIST1*

!                       IJOB = 1    Job Noeud 1    :
!                                                    produce *FA1 GRID*

!                       IJOB = 2    Job Noeud 2    :
!                                                    produce *FA2*

!     ------------------------------------------------------------------

!*       1.    Initialize the job.
!              -------------------


      WRITE(NULOUT,*) ' AHOJ, TADY KLICKA'

      CALL SU926
      IJOB=NJOB
      IF (NCLIMA.EQ.2.AND.NOROG.NE.0) THEN
        WRITE (NULOUT,*) ' THE COMBINATION NCLIMA=2 AND NOROG#0 IS '
        WRITE (NULOUT,*) ' FORBIDEN '
        CALL ABOR1('NOEUD: ABOR1 CALLED')
      ENDIF

      CLNGRCA = 'CADRE.NOEUD.1'
      CLGR926 = 'CN926'//CNMEXP(1:4)//'INIT'//'GRF'

      CLNOMCA = 'CADRE.NOEUD.2'
      CLFN926 = 'CN926'//CNMEXP(1:4)//'INIT'//'SPF'



!     ------------------------------------------------------------------

!*       2.    Open and Check Corresponding Arpege Files.
!              ------------------------------------------


      IF(IJOB.EQ.0) THEN

! *** Learn Geometry *FA1*

        CLFA1 = 'KUK'
        INBARI=0
        CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLFA1)

        CALL  FADIES(IREP,NINISH,IDATEF)
        WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &   IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)

        INIVER = 100
        IDGSA  = 0
        IDGEN  = 641
        IINF   = 1
        ZEPS   = 1E-6
        LLPOLE = LRPOLE

        CALL CHIEN(CLFA1,ITYPTR,ZSLAPO,ZLOCEN,
     &   ZCODIL,ITRONC,IDGL,INXLON,INLOPA,INOZPA,ZSINLA,
     &   IHTYP,INIVER,ZREF,ZVALH,ZVBH,LLPOLE,IQUAD,IINF,
     &   IDGSA,IDGEN,ZEPS,LLFICP,NULOUT)

        WRITE(NULOUT,*) 'SOME CHARACTERISTICS'
        WRITE(NULOUT,*) 'NUMBER OF VERTICAL LEVELS: '
        WRITE(NULOUT,*) INIVER
        WRITE(NULOUT,204) ZREF
 204    FORMAT(//'REFERENCE PRESSURE',F15.4)
        WRITE(NULOUT,*) 'VERTICAL COEFFICIENTS'
        WRITE(NULOUT,205) (ZVALH(J),ZVBH(J),J=0,INIVER)
 205    FORMAT(/' ALPHA = ',F15.5,'    B = ',F15.5)
        WRITE(NULOUT,*) 'FULL CHECK OF INLOPA'
        WRITE(NULOUT,206) (INLOPA(J),J=0,IDGL+1)
 206    FORMAT(/10I6/10I6)

        IF((ITYPTR.NE.1.OR.NSTTYP.NE.1).AND.LEPHYS) THEN
          WRITE (NULOUT,*) 'HOW DO YOU WANT TO USE EW-NS-NWSE-NESW'
          WRITE (NULOUT,*) 'VAR OF OROG IF YOU ARE IN A TILTED SYSTEM'
          WRITE (NULOUT,*) 'EITHER AT THE BEGINNING OR AT THE END'
          WRITE (NULOUT,*) 'YOU SILLY PERSON ????????????????????? '
          WRITE (NULOUT,*) 'FOR MORE INFORMATION CONTACT THE SECTION'
          WRITE (NULOUT,*) '"PARAMETERIZATION" AT ECMWF !!!!!!!!!!'
          CALL ABOR1('NOEUD: ABOR1 CALLED')
        ENDIF

! *** Overwrite *NAMELIST2*

        NJOB=2
        LSLAG =.TRUE.
        LMLTSK=.FALSE.
        LMPHYS=.TRUE.
        LELAM =.FALSE.
        DO JLEV=NFLEVG+1, JPMXLE
          DVALH(JLEV)=0.
          DVBH (JLEV)=1.
        ENDDO
        CALL DJINN(NULNAM,NULUSR2)

! *** Overwrite *NAMELIST1*

        NJOB=1
        LRPOLE=LLFICP
        NSTTYP=ITYPTR
        RMUCEN=ZSLAPO
        RLOCEN=ZLOCEN
        RSTRET=ZCODIL
        NSMAX =ITRONC
        NCMAX =INT(ITRONC*ZCODIL*1.15)
        NDGL  =IDGL
        NDLON =INXLON
        NHTYP =IHTYP
        NFLEVG =INIVER
        VVP00  =ZREF
        NQUAD =IQUAD
        DO JLEV=0,INIVER
          DVALH(JLEV)=ZVALH(JLEV)*ZREF
          DVBH (JLEV)=ZVBH (JLEV)
        ENDDO
        DO JLEV=INIVER+1, JPMXLE
          DVALH(JLEV)=0.
          DVBH (JLEV)=1.
        ENDDO
        IF (IHTYP.EQ.2) THEN
          IF(IDGL.GE.JPMXGL)THEN
            WRITE(NULOUT,*) 'NOT ENOUGH ROWS IN PARAMETER !!!'
            WRITE(NULOUT,*) 'PLEASE INCREASE JPMXGL IN YOMRGRI'
            CALL ABOR1('NOEUD: ABOR1 CALLED')
          ENDIF
          RALIAS=-4.
          DO JGL=1,IDGL
            NRGRI(JGL)=INLOPA(JGL)
          ENDDO
          DO JGL=IDGL+1,JPMXGL
            NRGRI(JGL)=0
          ENDDO
        ENDIF
        CALL DJINN(NULNAM,NULUSR1)
      ENDIF

!*       2.1   Learn Geometry From the Given Namelist


      IF(IJOB.EQ.1.OR.IJOB.EQ.2) THEN

        I2TYPTR  = NSTTYP
        Z2SLAPO  = RMUCEN
        Z2CLOPO  = COS(RLOCEN)
        Z2SLOPO  = SIN(RLOCEN)
        Z2STRET  = RSTRET
        I2SMAX   = NSMAX
        I2DGL    = NDGL
        I2DLON   = NDLON
        I2FLEV   = NFLEVG
        IF(LRPOLE) THEN
          DO J=0,NDGNH
            I2NLOP(J)=NLOEN(J)
            I2NOZP(J)=NMEN(J)
            Z2SINLA(J)=RMU(J)
          ENDDO
        ELSE
          DO J=1,NDGNH
            I2NLOP(J)=NLOEN(J)
            I2NOZP(J)=NMEN(J)
            Z2SINLA(J)=RMU(J)
          ENDDO
        ENDIF

      ENDIF

!*       2.2   Open *FA1* and *FA1 GRID*, Define *FA1 GRID* Cadre


      IF(IJOB.EQ.1) THEN

        CLFA1='KUK'
        INBARI=0
        CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLFA1)

        CALL  FADIES(IREP,NINISH,IDATEF)
        WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &   IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)

        IF(LRPOLE) THEN
          CALL FACADE(CLNGRCA,I2TYPTR,Z2SLAPO,Z2CLOPO,Z2SLOPO,
     &     Z2STRET,I2SMAX,I2DGL+2,I2DLON,I2NLOP,I2NOZP,Z2SINLA,
     &     I2FLEV,VP00,VALH,VBH,.TRUE.)
        ELSE
          CALL FACADE(CLNGRCA,I2TYPTR,Z2SLAPO,Z2CLOPO,Z2SLOPO,
     &     Z2STRET,I2SMAX,I2DGL,I2DLON,I2NLOP(1),I2NOZP(1),
     &     Z2SINLA(1),I2FLEV,VP00,VALH,VBH,.TRUE.)
        ENDIF

        INBARI=0
        CALL FAITOU(IREP,NINIGG,.TRUE.,CLGR926,'UNKNOWN',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLNGRCA)

        CALL FANDAR(IREP,NINIGG,IDATEF)

!*       2.3   Open *FA1 GRID* and *FA2*, Define *FA2* Cadre


      ELSEIF(IJOB.EQ.2) THEN

! ***   Learn geometry *FA1 GRID*

        CLFA1='KUK'
        INBARI=0
        CALL FAITOU(IREP,NINIGG,.TRUE.,CLGR926,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLFA1)

        CALL  FADIES(IREP,NINIGG,IDATEF)
        WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &   IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)

        INIVER = 100
        IDGSA  = 0
        IDGEN  = 641
        IINF   = 1
        ZEPS   = 1E-6
        LLPOLE = LRPOLE

        CALL CHIEN(CLFA1,ITYPTR,ZSLAPO,ZLOCEN,
     &   ZCODIL,ITRONC,IDGL,INXLON,INLOPA,INOZPA,ZSINLA,
     &   IHTYP,INIVER,ZREF,ZVALH,ZVBH,LLPOLE,IQUAD,IINF,
     &   IDGSA,IDGEN,ZEPS,LLFICP,NULOUT)


        WRITE(NULOUT,*) 'SOME CHARACTERISTICS'
        WRITE(NULOUT,*) 'NUMBER OF VERTICAL LEVELS: '
        WRITE(NULOUT,*) INIVER
        WRITE(NULOUT,204) ZREF
        WRITE(NULOUT,*) 'VERTICAL COEFFICIENTS'
        WRITE(NULOUT,205) (ZVALH(J),ZVBH(J),J=0,INIVER)
        WRITE(NULOUT,*) 'FULL CHECK OF INLOPA'
        WRITE(NULOUT,206) (INLOPA(J),J=0,IDGL+1)

! *** Define Cadre *FA2*

        IF(LRPOLE) THEN
          CALL FACADE(CLNOMCA,I2TYPTR,Z2SLAPO,Z2CLOPO,Z2SLOPO,
     &     Z2STRET,I2SMAX,I2DGL+2,I2DLON,I2NLOP,I2NOZP,Z2SINLA,
     &     I2FLEV,VP00,VALH,VBH,.TRUE.)
        ELSE
          CALL FACADE(CLNOMCA,I2TYPTR,Z2SLAPO,Z2CLOPO,Z2SLOPO,
     &     Z2STRET,I2SMAX,I2DGL,I2DLON,I2NLOP(1),I2NOZP(1),
     &     Z2SINLA(1),I2FLEV,VP00,VALH,VBH,.TRUE.)
        ENDIF

        INBARI=0
        CALL FAITOU(IREP,NINISH,.TRUE.,CLFN926,'UNKNOWN',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLNOMCA)

        CALL FANDAR(IREP,NINISH,IDATEF)

        CALL FAUTIF(IREP,NINISH,CIDEN)

      ENDIF

      IF(NCLIMA.EQ.1.AND.IJOB.EQ.2) THEN


!     ------------------------------------------------------------------

!*       3.    Open and check the climatological files
!              ---------------------------------------


        IF(IDATEF(6).EQ.1) THEN
          WRITE(NULOUT,*) 'RANGE IN HOURS: ',IDATEF(7)
        ELSEIF(IDATEF(6).EQ.2) THEN
          WRITE(NULOUT,*) 'RANGE IN DAYS:  ',IDATEF(7)
          IDATEF(7) = IDATEF(7)*24
        ELSE
          WRITE(NULOUT,*) 'WRONG IDATEF(6) IN *FA1* !'
          CALL ABOR1('NOEUD: ABOR1 CALLED')
        ENDIF

        IF(IDATEF(7).GT.0) THEN
          IINC=INT((IDATEF(4)+IDATEF(7))/24)
          IDAY=IDATEF(3)
          IMONTH=IDATEF(2)
          IYEAR=IDATEF(1)
          CALL UPDCAL(IDAY,IMONTH,IYEAR,IINC,INEWD,INEWM,INEWY,ILMO,
     &     NULOUT)
          WRITE(UNIT=CLMONTH,FMT='(I2.2)') INEWM
        ELSE
          WRITE(UNIT=CLMONTH,FMT='(I2.2)') IDATEF(2)
        ENDIF

        CLCLI1  = 'Const.Clim.'//CLMONTH(1:2)//'_1'
        CLCLI2  = 'Const.Clim.'//CLMONTH(1:2)//'_2'
        CLCAD1  = 'HALLO1'
        CLCAD2  = 'HALLO2'

        IF(NCLIMA.EQ.1) THEN
          INBARI=0
          CALL FAITOU(IREP,NULCL1,.TRUE.,CLCLI1,'UNKNOWN',.TRUE.,
     &     .TRUE.,1,1,INBARI,CLCAD1)

          IINF=-1
          ICDGSA=0
          ICDGEN=IDGL+1
          ZEPS   = 1E-6

          CALL CHIEN(CLCAD1,ITYPTR,ZSLAPO,ZLOCEN,
     &     ZCODIL,ITRONC,IDGL,INXLON,INLOPA,INOZPA,ZSINLA,
     &     IHTYP,INIVER,ZREF,ZVALH,ZVBH,LLPOLE,IQUAD,IINF,
     &     ICDGSA,ICDGEN,ZEPS,LLPOLC,NULOUT)

        ENDIF
        INBARI=0
        CALL FAITOU(IREP,NULCL2,.TRUE.,CLCLI2,'UNKNOWN',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLCAD2)

        IINF=-1

        CALL CHIEN(CLCAD2,NSTTYP,RMUCEN,RLOCEN,
     &   RSTRET,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,
     &   NHTYP,NFLEVG,VP00,VALH,VBH,LRPOLE,NQUAD,IINF,
     &   NDGSA,NDGEN,ZEPS,LLPOLC,NULOUT)

      ENDIF

      IF(NOROG.EQ.2.AND.IJOB.EQ.2) THEN

        CLOROCA = 'ANAPURNA'

        INBARI=0
        CALL FAITOU(IREP,NULUSR3,.TRUE.,CFNORO,'UNKNOWN',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLOROCA)

        IINF=-1
        ZEPS   = 1E-6

        CALL CHIEN(CLOROCA,NSTTYP,RMUCEN,RLOCEN,
     &   RSTRET,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,
     &   NHTYP,NFLEVG,VP00,VALH,VBH,LRPOLE,NQUAD,IINF,
     &   NDGSA,NDGEN,ZEPS,LLFIOR,NULOUT)

      ENDIF


!     ------------------------------------------------------------------

!*       4.    Spectral Arrays Handling.
!              -------------------------


      IF(IJOB.EQ.1) THEN
        CALL SAC
        IF (LREASUR) CALL GAC
        CLSTAT='UNKNOWN'
        CALL FAIRME(IREP,NINISH,CLSTAT)
        CALL FAIRME(IREP,NINIGG,CLSTAT)
      ENDIF


!     ------------------------------------------------------------------

! *      5.    Grid Point Arrays Handling.
!              ---------------------------


      IF(IJOB.EQ.2) THEN
        ZCLOPO=COS(ZLOCEN)
        ZSLOPO=SIN(ZLOCEN)

        CALL CORDON(IDGL,IDGSA,IDGEN,INXLON,INLOPA,ZSINLA,
     &   ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,
     &   I2DGL,NDGSA,NDGEN,I2DLON,NLOEN,RMU,
     &   I2TYPTR,Z2SLAPO,Z2CLOPO,Z2SLOPO,Z2STRET,
     &   ZCLAT,ZCLONG,ICLEN)


        DO JLEV = 0,INIVER
          ZVAH(JLEV) = ZVALH(JLEV)*ZREF
        ENDDO

        ILEVD=MAX(NFLEVG,INIVER)
        CALL GAIN(IDGL,IDGSA,IDGEN,INXLON,INLOPA,ZSINLA,
     &   LLFICP,ZCLAT,ZCLONG,ICLEN,NSEGM,ZVAH,
     &   ZVBH,INIVER,NCLIMA,NOROG,LLFIOR,RCORD,ILEVD,
     &   WSMAX2,WDMAX2,WCMAX2,LSPCH,LNEIG1,LNEIG2,
     &   LANISO)

!     ------------------------------------------------------------------

        CALL LFILAF(IREP,NINISH,.TRUE.)
        CLSTAT='UNKNOWN'
        CALL FAIRME(IREP,NINISH,CLSTAT)
        CALL FAIRME(IREP,NINIGG,CLSTAT)
        IF(NCLIMA.EQ.1) THEN
          CALL FAIRME(IREP,NULCL1,CLSTAT)
          CALL FAIRME(IREP,NULCL2,CLSTAT)
        ENDIF
        IF(NCLIMA.EQ.2) THEN
          CALL FAIRME(IREP,NULCL2,CLSTAT)
        ENDIF
        IF(NOROG.EQ.2) THEN
          CALL FAIRME(IREP,NULUSR3,CLSTAT)
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE NOEUD
