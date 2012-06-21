      SUBROUTINE ECHIEN(CDNAMC,KNUM,KTYPTR,LDMAP,
     &            KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,
     &            PBETA,KFLEV,PREF,PVALH,PVBH,KINF,
     &            PEPS,KULOUT)

!**** *ECHIEN*  - CHeck Input ENvironment:   LAM case

!     Purpose.
!     --------
!           It controls coherence between defined geometry and ALADIN
!       file. In the case of inconsistency it calls ABORT. This
!       routine could be also used in order to simply get full
!       information from the cadre.

!**   Interface.
!     ----------
!        *CALL* *ECHIEN(CDNAMC,KNUM,KTYPTR,LDMAP,
!    S            KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,
!    S            PBETA,KFLEV,PREF,PVALH,PVBH,KINF,
!    S            PEPS,KULOUT)

!        Explicit arguments :
!        --------------------
!        Input - Output(if KINF = 1):
!        ----------------------------

!        CDNAMC        ...   Name of the cadre

!        Determination of reference geometry:

!        KTYPTR        ...   Truncation NMSMAX
!        LDMAP         ...   .TRUE. : Map projection calculated by EGGX
!                      ...   .FALSE.: Biperiodic experiment file, EGGX
!                                     routine not called
!        KTRONC        ...   Truncation NSMAX
!        KDGL          ...   Number of latitudes without poles
!        KNXLON        ...   Max. number of longitudes at a parallel
!        KNLOPA        ...   Limited Area characteristics
!        KNOZPA        ...   Subtruncations ... not checked
!        PSINLA        ...   Horizontal geometry characteristics
!        PBETA         ...   Map orientation characteristic
!        KFLEV         ...   Number of vertical levels
!        PREF          ...   Reference pressure
!        PVALH         ...   "A" coefficients of vertical system
!        PVBH          ...   "B" coefficients of vertical system

!   -----------------------------------------------------------------
!        Input :
!        -------

!        KNUM          ...   Number of logical unit to be assigned
!        PEPS          ...   Precision of the tests on real variables
!        KINF          ...   Key:
!                            -1 ==> Minimum checks for climate file
!                            and call abort; if O.K. it
!                            gives back LDFICP
!                            0 ==> Check and call abort; if O.K. it
!                            gives back LDFICP
!                            1 ==> Simply gives back full information
!        KULOUT        ...   Output file unit
!   -----------------------------------------------------------------

!        Implicit arguments :
!        --------------------
!        YOMCST

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FACIES
!        Called by SUSPEC SUGRIDF RDTRA SUSPECB UPDCLISM/DM NOEUD

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.
!        Document 'Control of coherence between namelist and Arpege File'
!        by R. El Khatib

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Remark.
!     -------
!******  This routine is a small christmas gift for our friend
!******  Ryad El Khatib **************************************
! (hopefully without too many bugs)

!     Modifications.
!     --------------
!        Original : 91-12-10
!        Modification : 92-02-07  R El Khatib
!        Modification : 92-06-01  R El Khatib (option KINF=-1)
!        Modification : 92-06-21  R Bubnova   (LAM: ECHIEN * )
!        Modification : 94-07-20  R El Khatib (No test on truncation
!           if at least one of the two geometry is fully gridpoint)
!        Modification : 96-04-03  R El Khatib (Test on truncation only
!                       when both geometries are spectral)
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RPI

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------


      CHARACTER*16 CDNAMC*16

      INTEGER KNLOPA((KDGL+1)/2),KNOZPA((KDGL+1)/2)

      REAL PVALH(0:KFLEV),PVBH(0:KFLEV)
      REAL PSINLA((KDGL+1)/2)

!* Local arrays:

      INTEGER INLOPA(322),INOZPA(322)

      REAL    ZVALH(0:100),ZVBH(0:100)
      REAL    ZSINLA(322)

!     ------------------------------------------------------------------

!*       1.    Initialize the job.
!              -------------------


      WRITE(KULOUT,*) ' HAF, HAF : CADRE : ',CDNAMC

!     ------------------------------------------------------------------

!*       2.    Attach the original file and read its characteristics
!              -----------------------------------------------------


      CALL FACIES(CDNAMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,
     & ITRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH,
     & ZVBH,.FALSE.)

!              Test - Climate file or not

      IF(CDNAMC.EQ.'Const.Clim.Surfa') THEN
        LLCLIM = .TRUE.
      ELSE
        LLCLIM = .FALSE.
      ENDIF
!     ------------------------------------------------------------------

!*       3.    Checklist
!              ---------


      IF((KINF.EQ.0).OR.(KINF.EQ.-1)) THEN


!*       3.1  Dimension of working arrays

        IF(ITYPTR.GE.0) THEN
          WRITE(KULOUT,*) ' THIS IS NOT A LAM FILE ! '
          CALL ABOR1('ECHIEN: ABOR1 CALLED')
        ENDIF
        ITYPTR = - ITYPTR
        IF(ITRONC.NE.KTRONC) THEN
          IF(INLOPA(2).EQ.1.AND.KNLOPA(2).EQ.1) THEN
            WRITE(KULOUT,*) ' TRUNCATION NSMAX IS NOT THE SAME ! '
            WRITE(KULOUT,*) ITRONC, KTRONC
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF
        ELSEIF(ITYPTR.NE.KTYPTR) THEN
          IF(INLOPA(2).EQ.1.AND.KNLOPA(2).EQ.1) THEN
            WRITE(KULOUT,*) ' TRUNCATION NMSMAX IS NOT THE SAME ! '
            WRITE(KULOUT,*) ITYPTR, KTYPTR
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF
        ELSEIF(INIVER.NE.KFLEV) THEN
          IF (KINF.EQ.0) THEN
            WRITE(KULOUT,*) ' NUMBER OF LEVELS IS NOT THE SAME ! '
            WRITE(KULOUT,*) INIVER, KFLEV
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF
        ELSEIF(INXLON.NE.KNXLON) THEN
          WRITE(KULOUT,*)
     &     ' MAXIMUM NUMBER OF X-POINTS IS NOT THE SAME ! '
          WRITE(KULOUT,*) INXLON, KNXLON
          CALL ABOR1('ECHIEN: ABOR1 CALLED')
        ELSEIF(INLATI.NE.KDGL) THEN
          WRITE(KULOUT,*)
     &     ' MAXIMUM NUMBER OF Y-POINTS IS NOT THE SAME ! '
          WRITE(KULOUT,*) INLATI, KDGL
          CALL ABOR1('ECHIEN: ABOR1 CALLED')
        ENDIF

!*       3.2  Geometry of ALADIN and Domain CHaracteristics


!               Horizontal Geometry

        IF(LDMAP) THEN
          IF(ZCODIL.LT.0) THEN
            WRITE(KULOUT,*) ' YOU READ AN EXPERIMENTAL FILE !'
            WRITE(KULOUT,*) ' INCONSISTENT WITH LMAP = ',LDMAP
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF
          IROTEQ1 = NINT(ZSINLA(1))
          IROTEQ2 = NINT(PSINLA(1))
          IF(IROTEQ1.NE.IROTEQ2) THEN
            WRITE(KULOUT,*) ' OPTION NROTEQ IS NOT THE SAME !'
     &       ,IROTEQ1, IROTEQ2
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          Z2PI = 2.*RPI
          ZDIFF=ABS(MOD(ZSINLA(2)-PSINLA(2),Z2PI))
          ZDIFF2 = ABS(ZDIFF - Z2PI)
          ZEPS=ABS(0.5*(ZSINLA(2)+PSINLA(2))*PEPS)
          IF(ZDIFF.GT.ZEPS.AND.ZDIFF2.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LONGITUDE ELONR IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELONR : ', ZSINLA(2), PSINLA(2)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(3)-PSINLA(3))
          ZEPS=ABS(0.5*(ZSINLA(3)+PSINLA(3))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LATITUDE  ELATR IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELATR : ', ZSINLA(3), PSINLA(3)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(MOD(ZSLAPO-PBETA,Z2PI))
          ZDIFF2 = ABS(ZDIFF - Z2PI)
          ZEPS=ABS(0.5*(ZSLAPO+PBETA)*PEPS)
          IF(ZDIFF.GT.ZEPS.AND.ZDIFF2.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' EBETA ANGLE IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' EBETA : ', ZSLAPO, PBETA
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(MOD(ZSINLA(4)-PSINLA(4),Z2PI))
          ZDIFF2 = ABS(ZDIFF - Z2PI)
          ZEPS=ABS(0.5*(ZSINLA(4)+PSINLA(4))*PEPS)
          IF(ZDIFF.GT.ZEPS.AND.ZDIFF2.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LONGITUDE ELON1 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELON1 : ', ZSINLA(4), PSINLA(4)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(5)-PSINLA(5))
          ZEPS=ABS(0.5*(ZSINLA(5)+PSINLA(5))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LATITUDE  ELAT1 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELAT1 : ', ZSINLA(5), PSINLA(5)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(MOD(ZSINLA(6)-PSINLA(6),Z2PI))
          ZDIFF2 = ABS(ZDIFF - Z2PI)
          ZEPS=ABS(0.5*(ZSINLA(6)+PSINLA(6))*PEPS)
          IF(ZDIFF.GT.ZEPS.AND.ZDIFF2.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LONGITUDE ELON2 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELON2 : ', ZSINLA(6), PSINLA(6)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(7)-PSINLA(7))
          ZEPS=ABS(0.5*(ZSINLA(7)+PSINLA(7))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LATITUDE  ELAT2 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELAT2 : ', ZSINLA(7), PSINLA(7)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(MOD(ZSINLA(8)-PSINLA(8),Z2PI))
          ZDIFF2 = ABS(ZDIFF - Z2PI)
          ZEPS=ABS(0.5*(ZSINLA(8)+PSINLA(8))*PEPS)
          IF(ZDIFF.GT.ZEPS.AND.ZDIFF2.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LONGITUDE ELON0 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELON0 : ', ZSINLA(8), PSINLA(8)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(9)-PSINLA(9))
          ZEPS=ABS(0.5*(ZSINLA(9)+PSINLA(9))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LATITUDE  ELAT0 IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELAT0 : ', ZSINLA(9), PSINLA(9)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(10)-PSINLA(10))
          ZEPS=ABS(0.5*(ZSINLA(10)+PSINLA(10))*PEPS)
          IF(ZSINLA(10).GT.0.OR.PSINLA(10).GT.0) THEN
            IF(ZDIFF.GT.ZEPS) THEN
              WRITE(KULOUT,*) ' PROJECTION IS NOT THE SAME ! '
              WRITE(KULOUT,*) ' ERPK  : ', ZSINLA(10), PSINLA(10)
              CALL ABOR1('ECHIEN: ABOR1 CALLED')
            ENDIF
          ENDIF

          ISOTRP1 = NINT(ZSINLA(11))
          ISOTRP2 = NINT(PSINLA(11))
          IF(ISOTRP1.NE.ISOTRP2) THEN
            WRITE(KULOUT,*) ' ISOTROPY OPTION IS NOT THE SAME !'
     &       ,ISOTRP1, ISOTRP2
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          IGIV01 = NINT(ZSINLA(12))
          IGIV02 = NINT(PSINLA(12))
          IF(IGIV01.NE.IGIV02) THEN
            WRITE(KULOUT,*) ' CHOICE OF NGIV0 IS NOT THE SAME !'
     &       ,IGIV01, IGIV02
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

!         Domain Characteristics

          IF(INLOPA(2).NE.KNLOPA(2)) THEN
            WRITE(KULOUT,*) ' KDOM KEY IS NOT THE SAME !'
            WRITE(KULOUT,*)  INLOPA(2), KNLOPA(2)
            IF(KNLOPA(2).EQ.1) THEN
              IF(INLOPA(2).EQ.0) THEN
                WRITE(KULOUT,*) ' ONLY C+I ZONES ARE IN THE FILE AND'
                WRITE(KULOUT,*) ' OROGRAPHY IS NOT SPECTRALLY FITTED'
              ELSE
                WRITE(KULOUT,*) ' OROGRAPHY IS NOT SPECTRALLY FITTED!'
              ENDIF
              CALL ABOR1('ECHIEN: ABOR1 CALLED')
            ELSEIF(INLOPA(2).EQ.1) THEN
              WRITE(KULOUT,*) ' WARNING !'
              WRITE(KULOUT,*) ' YOU READ SPECTRALLY FITTED DATA !!!'
            ELSE
              WRITE(KULOUT,*) ' WARNING!!! YOU MIGHT HAVE NAMELIST/'
              WRITE(KULOUT,*) ' FILE DOMAIN SIZE INCONSISTENCY !!!'
            ENDIF
          ENDIF

          IF(INLOPA(3).NE.KNLOPA(3)) THEN
            WRITE(KULOUT,*) ' NDLUN INDEX NOT THE SAME !'
     &       ,INLOPA(3), KNLOPA(3)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          IF(INLOPA(4).NE.KNLOPA(4)) THEN
            WRITE(KULOUT,*) ' NDLUX INDEX NOT THE SAME !'
     &       ,INLOPA(4), KNLOPA(4)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          IF(INLOPA(5).NE.KNLOPA(5)) THEN
            WRITE(KULOUT,*) ' NDGUN INDEX NOT THE SAME !'
     &       ,INLOPA(5), KNLOPA(5)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          IF(INLOPA(6).NE.KNLOPA(6)) THEN
            WRITE(KULOUT,*) ' NDGUX INDEX NOT THE SAME !'
     &       ,INLOPA(6), KNLOPA(6)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          IF(INLOPA(7).NE.KNLOPA(7)) THEN
            WRITE(KULOUT,*) ' NBZONL INDEX NOT THE SAME '
     &       ,' (WARNING ONLY) '
     &       ,INLOPA(7), KNLOPA(7)
!      SIZE OF COUPLING ZONE IRRELEVANT: NAMELIST OVERRIDES FILE
            INLOPA(7) =  KNLOPA(7)
          ENDIF

          IF(INLOPA(8).NE.KNLOPA(8)) THEN
            WRITE(KULOUT,*) ' NBZONG INDEX NOT THE SAME '
     &       ,' (WARNING ONLY) '
     &       ,INLOPA(8), KNLOPA(8)
!      SIZE OF COUPLING ZONE IRRELEVANT: NAMELIST OVERRIDES FILE
            INLOPA(8) =  KNLOPA(8)
          ENDIF

        ELSE
          IF(ZCODIL.GE.0) THEN
            WRITE(KULOUT,*) ' YOU READ A STANDARD REAL DATA FILE !'
            WRITE(KULOUT,*) ' INCONSISTENT WITH LMAP = ',LDMAP
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF
          ZDIFF=ABS(ZSINLA(13)-PSINLA(13))
          ZEPS=ABS(0.5*(ZSINLA(13)+PSINLA(13))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LENGTH ELX IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELX   : ', ZSINLA(13), PSINLA(13)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

          ZDIFF=ABS(ZSINLA(14)-PSINLA(14))
          ZEPS=ABS(0.5*(ZSINLA(14)+PSINLA(14))*PEPS)
          IF(ZDIFF.GT.ZEPS) THEN
            WRITE(KULOUT,*) ' LENGTH ELY IS NOT THE SAME ! '
            WRITE(KULOUT,*) ' ELY   : ', ZSINLA(14), PSINLA(14)
            CALL ABOR1('ECHIEN: ABOR1 CALLED')
          ENDIF

        ENDIF

!                Vertical levels

        IF (KINF.EQ.0) THEN
          DO JFLEV = 0,KFLEV
            ZDIFF=ABS(ZVALH(JFLEV)*ZREF-PVALH(JFLEV)*PREF)
            ZEPS=ABS(0.5*(ZVALH(JFLEV)*ZREF+PVALH(JFLEV)*PREF)*PEPS)
            IF(ZDIFF.GT.ZEPS) THEN
              WRITE(KULOUT,*)
     &        ' VERTICAL FUNCTION *A* IS NOT THE SAME !',
     &        JFLEV, ZVALH(JFLEV), PVALH(JFLEV)
              WRITE(KULOUT,*) ' REFERENCE PRESSURE : ', ZREF, PREF
              CALL ABOR1('ECHIEN: ABOR1 CALLED')
            ENDIF
            ZDIFF=ABS(ZVBH(JFLEV)-PVBH(JFLEV))
            ZEPS=ABS(0.5*(ZVBH(JFLEV)+PVBH(JFLEV))*PEPS)
            IF(ZDIFF.GT.ZEPS) THEN
              WRITE(KULOUT,*)
     &        ' VERTICAL FUNCTION *B* IS NOT THE SAME !',
     &        JFLEV, ZVBH(JFLEV), PVBH(JFLEV)
              CALL ABOR1('ECHIEN: ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDIF

!         Packing characteristics

        IF(INLOPA(1).NE.KNLOPA(1)) THEN
          WRITE(KULOUT,*) ' PACKING PARAMETER IS NOT THE SAME !'
     &     ,INLOPA(1), KNLOPA(1)
          CALL ABOR1('ECHIEN: ABOR1 CALLED')
        ENDIF


!     ------------------------------------------------------------------

!*       4.    Bring back information on file
!              ------------------------------


      ELSE
        IF(ITYPTR.GE.0) THEN
          WRITE(KULOUT,*) ' THIS IS NOT A LAM FILE ! '
          WRITE(KULOUT,*) ' CALL CHIEN WITH KINF=1 *** ! '
          CALL ABOR1('ECHIEN: ABOR1 CALLED')
        ENDIF

!*       4.1  Truncation, number of levels, ref. pressure, coef. A, B

        KTYPTR = - ITYPTR
        LDMAP  = .TRUE.
        IF(ZCODIL.LT.0) LDMAP = .FALSE.
        KTRONC = ITRONC
        KFLEV  = INIVER
        PREF   = ZREF
        DO JLEV = 0,KFLEV
          PVALH(JLEV) = ZVALH(JLEV)
          PVBH(JLEV)  = ZVBH(JLEV)
        ENDDO

!*       4.2  Geometrical characteristics

        KNXLON = INXLON
        KDGL = INLATI
        PBETA = ZSLAPO
        IDGNH = (INLATI+1)/2
        DO JL= 1, IDGNH
          PSINLA(JL) = ZSINLA(JL)
          KNLOPA(JL) = INLOPA(JL)
          KNOZPA(JL) = INOZPA(JL)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE ECHIEN
