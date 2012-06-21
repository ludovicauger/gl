      SUBROUTINE CHIEN(CDNAMC,KTYPTR,PSLAPO,PLOCEN,
     &           PCODIL,KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,
     &           KHTYP,KFLEV,PREF,PVALH,PVBH,LDPOLE,KQUAD,KINF,
     &           KDGSA,KDGEN,PEPS,LDFICP,KULOUT)

!**** *CHIEN*  - CHeck Input ENvironment

!     Purpose.
!     --------
!           It controls coherence between defined geometry and ARPEGE
!       file. In the case of inconsistency it calls ABORT. This
!       routine could be also used in order to simply get full
!       information from the cadre.

!**   Interface.
!     ----------
!        *CALL* *CHIEN(CDNAMC,KTYPTR,PSLAPO,PLOCEN,
!    S           PCODIL,KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,
!    S           KHTYP,KFLEV,PREF,PVALH,PVBH,LDPOLE,KQUAD,KINF,
!    S           KDGSA,KDGEN,PEPS,LDFICP,KULOUT)

!        Explicit arguments :
!        --------------------

!        Input - Output(if KINF = 1):
!        ----------------------------

!        CDNAMC        ...   Name of the cadre

!        Determination of reference geometry:

!        KTYPTR        ...   Type of Schmidt transform
!                            1  ===>  Pole is at geog. North Pole
!                            and stretching is equal to 1
!                            2  ===>  General case
!        PSLAPO        ...   Sinus latitude of pole of dilatation
!        PLOCEN        ...   Longitude of pole of dilatation
!        PCODIL        ...   Stretching factor
!        KTRONC        ...   Truncation
!        KDGL          ...   Number of latitudes without poles
!        KNXLON        ...   Max. number of longitudes at a parallel
!        KNLOPA        ...   Number of longitudes at a parallel
!        KNOZPA        ...   Max. wave number at a parallel
!        KHTYP         ...   Type of collocation grid
!                            0 ==>   regular grid
!                            1 ==>   reduced grid towards the poles
!                            2 ==>   reduced grid towards the poles
!                                    ECMWF grid
!        KFLEV         ...   Number of vertical levels
!        PREF          ...   Reference pressure
!        PVALH         ...   "A" coefficients of vertical system
!        PVBH          ...   "B" coefficients of vertical system
!        LDPOLE        ...   .TRUE.  if model computes the poles
!        KQUAD         ...   Quadrature ( 1 : Gauss ; 2 : Lobatto)
!        LDFICP        ...   .TRUE.  if file contains the poles
!   -----------------------------------------------------------------
!        Input :
!        -------

!        KDGSA         ...   First row of arrays KNLOPA and KNOZPA
!        KDGEN         ...   Last row of arrays KNLOPA and KNOZPA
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

!        Output:
!        ----------------------------

!        PSINLA        ...   Sinus of latitudes

!   -----------------------------------------------------------------

!        Implicit arguments :
!        --------------------
!        None.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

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
! (hopefully without too much bugs)

!     Modifications.
!     --------------
!        Original : 91-12-10
!        Modification : 92-02-07  R El Khatib
!        Modification : 92-06-01  R El Khatib (option KINF=-1)
!        Modification : 92-10-01  M Hamrud (NHTYP=2)
!        Modification : 93-03-03  R El Khatib (NHTYP=2 recoded)
!        Modification : 93-05-04  R El Khatib (KNOZPA NOT tested when KINF=-1)
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------


      CHARACTER*16 CDNAMC

      INTEGER KNLOPA(KDGSA:KDGEN),KNOZPA(KDGSA:KDGEN)

      REAL PVALH(0:KFLEV),PVBH(0:KFLEV)
      REAL PSINLA(KDGSA:KDGEN)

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

!              Test - type of collocation grid

      IF(INLOPA(1).EQ.INLOPA(INT(INLATI/2))) THEN
        IHTYP = 0
        WRITE(KULOUT,*) 'FILE HAS REGULAR GRID '
      ELSE
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(KULOUT,*) 'FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(KULOUT,*) 'FILE HAS REDUCED GRID - ECMWF '
        ENDIF
      ENDIF

!              Test - are the poles at file

      ZMUNPOL = 1. - PEPS
      IF(ZSINLA(1).GE.ZMUNPOL) THEN
        WRITE(KULOUT,*) ' FILE CONTAINS THE POLES '
        LDFICP = .TRUE.
        IDGL = INLATI - 2
        IDGNH = (IDGL+1)/2
      ELSE
        WRITE(KULOUT,*) ' FILE DOES NOT CONTAINS THE POLES '
        LDFICP = .FALSE.
        IDGL = INLATI
        IDGNH = (IDGL+1)/2
      ENDIF

!              Test - Gaussian or Lobatto truncation

      IF(LDFICP) THEN
        ZX1 = 1. - ZSINLA(2)
        ZX2 = ZSINLA(2) - ZSINLA(3)
        IF(ZX1.GT.ZX2) THEN
          IQUADF = 2
          WRITE(KULOUT,*) 'FILE HAS LOBATTO QUADRATURE'
          IF(MOD(INLATI,2).EQ.0) THEN
            WRITE(KULOUT,*) ' WARNING !! INLATI IS EVEN !'
          ENDIF
        ELSE
          IQUADF = 1
          WRITE(KULOUT,*) 'FILE HAS GAUSSIAN QUADRATURE'
          IF(MOD(INLATI,2).EQ.1) THEN
            WRITE(KULOUT,*) ' WARNING !! INLATI IS ODD !'
          ENDIF
        ENDIF
      ELSE
        IQUADF = 1
        WRITE(KULOUT,*) 'FILE HAS GAUSSIAN QUADRATURE'
        IF(MOD(INLATI,2).EQ.1) THEN
          WRITE(KULOUT,*) ' WARNING !! INLATI IS ODD !'
        ENDIF
      ENDIF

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

        IF(ITRONC.NE.KTRONC) THEN
          WRITE(KULOUT,*) ' TRUNCATION IS NOT THE SAME ! '
          WRITE(KULOUT,*) ITRONC, KTRONC
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ELSEIF(INIVER.NE.KFLEV) THEN
          IF (KINF.EQ.0) THEN
            WRITE(KULOUT,*) ' NUMBER OF LEVELS IS NOT THE SAME ! '
            WRITE(KULOUT,*) INIVER, KFLEV
            CALL ABOR1('CHIEN: ABOR1 CALLED')
          ENDIF
        ELSEIF(INXLON.NE.KNXLON) THEN
          WRITE(KULOUT,*)
     &     ' MAXIMUM NUMBER OF LONGITUDES IS NOT THE SAME ! '
          WRITE(KULOUT,*) INXLON, KNXLON
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF
        IF(INLATI.EQ.(KDGL+2)) THEN
          IF(.NOT.LDFICP) THEN
            WRITE(KULOUT,*)
     &       'NUMBER OF LATITUDE INCONSISTENCY BETWEEN FILE AND MODEL !'
            WRITE(KULOUT,*) 'INLATI AND KDGL ARE ',INLATI,KDGL
            CALL ABOR1('CHIEN: ABOR1 CALLED')
          ENDIF
        ELSEIF((INLATI.EQ.KDGL).AND..NOT.LLCLIM) THEN
          IF (LDFICP) THEN
            WRITE(KULOUT,*)
     &      ' NUMBER OF LATITUDE INCONSISTENCY BETWEEN FILE AND MODEL !'
            WRITE(KULOUT,*) 'INLATI AND KDGL ARE ',INLATI,KDGL
            WRITE(KULOUT,*) 'INLATI SHOULD BE KDGL+2'
            CALL ABOR1('CHIEN: ABOR1 CALLED')
          ENDIF
        ELSE
          WRITE(KULOUT,*)
     &     ' NUMBER OF LATITUDE INCONSISTENCY BETWEEN FILE AND MODEL !'
          WRITE(KULOUT,*) 'INLATI AND KDGL ARE ',INLATI,KDGL
          WRITE(KULOUT,*) 'INLATI SHOULD BE KDGL+2'
          IF(.NOT.LLCLIM) WRITE(KULOUT,*) ' OR INLATI SHOULD BE KDGL'
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

!*       3.2  Definition of the transformed sphere

!                 Collocation grid
        IF(IHTYP.NE.KHTYP) THEN
          WRITE(KULOUT,*) ' GRID IS NOT THE SAME !'
          WRITE(KULOUT,*) IHTYP, KHTYP
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF


!               Horizontal transformation
        IF(ITYPTR.NE.KTYPTR) THEN
          WRITE(KULOUT,*) ' TRANSFORMATION IS NOT THE SAME !',
     &     ITYPTR, KTYPTR
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

        ZDIFF=ABS(PSLAPO-ZSLAPO)
        ZEPS=ABS(0.5*(PSLAPO+ZSLAPO)*PEPS)
        IF(ZDIFF.GT.ZEPS) THEN
          WRITE(KULOUT,*) ' POLE IS NOT THE SAME ! '
          WRITE(KULOUT,*) ' SINE OF LATITUDE : ', ZSLAPO, PSLAPO
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

        ZCOSLO=COS(PLOCEN)
        ZDIFF=ABS(ZCOSLO-ZCLOPO)
        ZEPS=ABS(0.5*(ZCOSLO+ZCLOPO)*PEPS)
        IF(ZDIFF.GT.ZEPS) THEN
          WRITE(KULOUT,*) ' POLE IS NOT THE SAME ! '
          WRITE(KULOUT,*) ' COSINE OF LONGITUDE : ', ZCLOPO, ZCOSLO
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

        ZSINLO=SIN(PLOCEN)
        ZDIFF=ABS(ZSINLO-ZSLOPO)
        ZEPS=ABS(0.5*(ZSINLO+ZSLOPO)*PEPS)
        IF(ZDIFF.GT.ZEPS) THEN
          WRITE(KULOUT,*) ' POLE IS NOT THE SAME ! '
          WRITE(KULOUT,*) ' SINE OF LONGITUDE : ', ZSLOPO, ZSINLO
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

        ZDIFF=ABS(ZCODIL-PCODIL)
        ZEPS=ABS(0.5*(ZCODIL+PCODIL)*PEPS)
        IF(ZDIFF.GT.ZEPS) THEN
          WRITE(KULOUT,*) ' STRETCHING IS NOT THE SAME !',
     &     ZCODIL,PCODIL
          CALL ABOR1('CHIEN: ABOR1 CALLED')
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
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
            ZDIFF=ABS(ZVBH(JFLEV)-PVBH(JFLEV))
            ZEPS=ABS(0.5*(ZVBH(JFLEV)+PVBH(JFLEV))*PEPS)
            IF(ZDIFF.GT.ZEPS) THEN
              WRITE(KULOUT,*)
     &        ' VERTICAL FUNCTION *B* IS NOT THE SAME !',
     &        JFLEV, ZVBH(JFLEV), PVBH(JFLEV)
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDIF

!         Number of longitude and maximum wave number for each latitude

        IF(LDFICP) THEN
          IF(KDGSA.LE.0.AND.LDPOLE) THEN
            IF(KNLOPA(0).NE.INLOPA(1)) THEN
              WRITE(KULOUT,*) ' INLOPA INCONSISTENCY ON POLE !',
     &         KNLOPA(0), INLOPA(1)
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
            IF (KINF.EQ.0) THEN
              IF(KNOZPA(0).NE.INOZPA(1)) THEN
                WRITE(KULOUT,*) ' INOZPA INCONSISTENCY ON POLE ! ',
     &           KNOZPA(0), INOZPA(1)
                WRITE(KULOUT,*) 'YOU MUST BE USING AN OLD FILE...'
                WRITE(KULOUT,*) 'IF NO WAY OUT, SUPRESS THIS ABORT'
                CALL ABOR1('CHIEN: ABOR1 CALLED')
              ENDIF
            ENDIF
          ELSE
!        The following test ensures that the fields of the file
!        will be read properly :
            IF(INLOPA(1).NE.INLOPA(2)) THEN
              WRITE(KULOUT,*) ' WARNING !! '
              WRITE(KULOUT,*) ' INLOPA ON THE POLE AND INLOPA ',
     &         'OF THE FIRST LATIDUDE ARE NOT ',
     &         'THE SAME : ',INLOPA(1), INLOPA(2)
              WRITE(KULOUT,*) ' THE FILE CANNOT BE READ PROPERLY'
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
          ENDIF
          DO JLAT = 1, IDGNH
            IF(KNLOPA(JLAT).NE.INLOPA(JLAT+1)) THEN
              WRITE(KULOUT,*) ' INLOPA INCONSISTENCY ! ',
     &         JLAT, KNLOPA(JLAT), INLOPA(JLAT+1)
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
            IF (KINF.EQ.0) THEN
              IF(KNOZPA(JLAT).NE.INOZPA(JLAT+1)) THEN
                WRITE(KULOUT,*) ' INOZPA INCONSISTENCY ! ',
     &                         JLAT, KNOZPA(JLAT), INOZPA(JLAT+1)
                WRITE(KULOUT,*) 'YOU MUST BE USING AN OLD FILE...'
                WRITE(KULOUT,*) 'IF NO WAY OUT, SUPRESS THIS ABORT'
                CALL ABOR1('CHIEN: ABOR1 CALLED')
              ENDIF
            ENDIF
          ENDDO
        ELSE
          DO JLAT = 1, IDGNH
            IF(KNLOPA(JLAT).NE.INLOPA(JLAT)) THEN
              WRITE(KULOUT,*) ' INLOPA INCONSISTENCY ! ',
     &         JLAT, KNLOPA(JLAT), INLOPA(JLAT)
              CALL ABOR1('CHIEN: ABOR1 CALLED')
            ENDIF
            IF (KINF.EQ.0) THEN
              IF(KNOZPA(JLAT).NE.INOZPA(JLAT)) THEN
                WRITE(KULOUT,*) ' INOZPA INCONSISTENCY ! ',
     &           JLAT, KNOZPA(JLAT), INOZPA(JLAT)
                WRITE(KULOUT,*) 'YOU MUST BE USING AN OLD FILE...'
                WRITE(KULOUT,*) 'IF NO WAY OUT, SUPRESS THIS ABORT'
                CALL ABOR1('CHIEN: ABOR1 CALLED')
              ENDIF
            ENDIF
          ENDDO
        ENDIF


!        Quadrature

        IF(KQUAD.NE.IQUADF) THEN
          WRITE(KULOUT,*) ' IT IS NOT THE SAME QUADRATURE !',
     &     KQUAD, IQUADF
          CALL ABOR1('CHIEN: ABOR1 CALLED')
        ENDIF

!     ------------------------------------------------------------------

!*       4.    Bring back information on file
!              ------------------------------


      ELSE

!*       4.1  Pole of dilatation, stretching, truncation, coef. A, B

        KHTYP  = IHTYP
        KQUAD  = IQUADF
        KTYPTR = ITYPTR
        PCODIL = ZCODIL
        PSLAPO = ZSLAPO
        PLOCEN = SIGN(1.,ZSLOPO)*ACOS(ZCLOPO)
        KTRONC = ITRONC
        KFLEV  = INIVER
        PREF   = ZREF
        DO JLEV = 0,KFLEV
          PVALH(JLEV) = ZVALH(JLEV)
          PVBH(JLEV)  = ZVBH(JLEV)
        ENDDO

!*       4.2  Latitudes and longitudes.

        KNXLON = INXLON
        IF(LDFICP) THEN
          KDGL = IDGL
          DO JL= 0, IDGNH
            PSINLA(JL) = ZSINLA(JL+1)
            KNLOPA(JL) = INLOPA(JL+1)
            KNOZPA(JL) = INOZPA(JL+1)
          ENDDO
          DO JL=0, IDGNH
            PSINLA(KDGL+1 - JL) =  - ZSINLA(JL+1)
            KNLOPA(KDGL+1 - JL) = INLOPA(JL+1)
            KNOZPA(KDGL+1 - JL) = INOZPA(JL+1)
          ENDDO
        ELSE
          KDGL = IDGL
          DO JL= 1, IDGNH
            PSINLA(JL) = ZSINLA(JL)
            KNLOPA(JL) = INLOPA(JL)
            KNOZPA(JL) = INOZPA(JL)
          ENDDO
          DO JL=1, IDGNH
            PSINLA(KDGL - JL + 1) =  - ZSINLA(JL)
            KNLOPA(KDGL - JL + 1) = INLOPA(JL)
            KNOZPA(KDGL - JL + 1) = INOZPA(JL)
          ENDDO
          PSINLA(0) = 1.
          PSINLA(KDGL+1) =  - 1.
          KNLOPA(0) = INLOPA(1)
          KNLOPA(KDGL+1) = INLOPA(1)
          KNOZPA(0) = INOZPA(1)
          KNOZPA(KDGL+1) = INOZPA(1)
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE CHIEN


