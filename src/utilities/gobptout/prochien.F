      SUBROUTINE PROCHIEN(CDNAMC,KTYPTR,PSLAPO,PLOCEN,                  &
     &           PCODIL,KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,        &
     &           KHTYP,KFLEV,PREF,PVALH,PVBH,LDPOLE,KQUAD,KINF,         &
     &           KDGSA,KDGEN,PEPS,LDFICP,KULOUT)

!**** PRO .....CHIEN*  - CHeck Input ENvironment
!          ceci est une copie de CHIEN JMA 22/9/98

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
!        Modification : 97-07-22  R El Khatib (Deep cleanup)
!        ------------------------
!        Modification : 2010-03-24  JMA limite automatique

      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE SDL_MOD   , ONLY : SDL_SRLABORT

!     ------------------------------------------------------------------
!      IMPLICIT LOGICAL(L)
      IMPLICIT NONE
!     ------------------------------------------------------------------

      INTEGER(KIND=JPIM) :: KTYPTR
      INTEGER(KIND=JPIM) :: KTRONC
      INTEGER(KIND=JPIM) :: KDGL
      INTEGER(KIND=JPIM) :: KNXLON
      INTEGER(KIND=JPIM) :: KHTYP
      INTEGER(KIND=JPIM) :: KFLEV
      INTEGER(KIND=JPIM) :: KQUAD
      INTEGER(KIND=JPIM) :: KDGEN
      INTEGER(KIND=JPIM) :: KDGSA
      INTEGER(KIND=JPIM) :: KINF
      INTEGER(KIND=JPIM) :: KULOUT
      REAL(KIND=JPRB) :: PSLAPO
      REAL(KIND=JPRB) :: PLOCEN
      REAL(KIND=JPRB) :: PCODIL
      REAL(KIND=JPRB) :: PREF
      REAL(KIND=JPRB) :: PEPS
      LOGICAL :: LDPOLE
      LOGICAL :: LDFICP
      CHARACTER(LEN=16) :: CDNAMC

      INTEGER(KIND=JPIM) :: KNLOPA(KDGSA:KDGEN),KNOZPA(KDGSA:KDGEN)

      REAL(KIND=JPRB) :: PVALH(0:KFLEV),PVBH(0:KFLEV)
      REAL(KIND=JPRB) :: PSINLA(KDGSA:KDGEN)

!* Local arrays:

      INTEGER(KIND=JPIM),ALLOCATABLE,DIMENSION(:) :: INLOPA
      INTEGER(KIND=JPIM),ALLOCATABLE,DIMENSION(:) :: INOZPA
      REAL(KIND=JPRB),ALLOCATABLE,DIMENSION(:) :: ZVALH,ZVBH
      REAL(KIND=JPRB),ALLOCATABLE,DIMENSION(:) :: ZSINLA
      INTEGER(KIND=JPIM) :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON
      LOGICAL :: LLGARD
      
      INTEGER(KIND=JPIM) :: IDGL,IDGNH,IERR,IERRA,IHTYP
      INTEGER(KIND=JPIM) :: INIVER,INLATI,INXLON
      INTEGER(KIND=JPIM) :: IQUADF,ISTROW,ITRONC,ITYPTR
      INTEGER(KIND=JPIM) :: JFLEV,JL,JLAT,JLEV
      REAL(KIND=JPRB) :: ZCLOPO,ZCODIL,ZEPS,ZMUNPOL,ZREF
      REAL(KIND=JPRB) :: ZSLAPO,ZSLOPO,ZX1,ZX2
      LOGICAL :: LLPOLE

!     ------------------------------------------------------------------
!      0.0      Limite Size truncature ..
!               ---------------------

       CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)
       ALLOCATE(INLOPA(IMAXGL))
       ALLOCATE(INOZPA(IMAXGL))
       ALLOCATE(ZSINLA(IMAXGL))
       ALLOCATE(ZVALH(0:IMAXLEV))
       ALLOCATE(ZVBH(0:IMAXLEV))



!*       1.    Read file characteristics
!              -------------------------

      WRITE(KULOUT,*) ' HAF, HAF : CADRE : ',CDNAMC
      CALL FACIES(CDNAMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,     &
     &            INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH, &
     &            ZVBH,LLGARD)


!*       2.    Preliminary tests
!              -----------------

!              Test - type of file

      IF(ITYPTR.LT.0) THEN
        WRITE(KULOUT,*) 'YOU ARE USING A FILE ALADIN ',                 &
     &   'WHILE THE MODEL EXPECTS A FILE ARPEGE'
        CALL SDL_SRLABORT
      ENDIF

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

!              Poles story

      LLPOLE=KDGSA.LE.0.AND.LDPOLE

      ZMUNPOL = 1.0_JPRB - PEPS
      IF(ZSINLA(1).GE.ZMUNPOL) THEN
        WRITE(KULOUT,*) ' FILE CONTAINS THE POLES '
        LDFICP = .TRUE.
        IDGL = INLATI - 2
        IDGNH = (IDGL+1)/2
        IF(.NOT.LLPOLE) THEN
!         The following test ensures that the fields of the file
!         will be read properly :
          IF(INLOPA(1).NE.INLOPA(2)) THEN
            WRITE(KULOUT,*) ' FILE ROWS #1 AND #2 DO NOT HAVE THE ',    &
     &      'SAME NUMBER OF LONGITUDES'
            WRITE(KULOUT,*) ' THIS MAKES THE MODEL UNABLE TO READ THE ' &
     &      ,'FILE PROPERLY'
            CALL SDL_SRLABORT
          ENDIF
        ENDIF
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
        IF (ZX1.GT.ZX2) THEN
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



      IF ((KINF.EQ.0).OR.(KINF.EQ.-1)) THEN


!*       3.    Checklist
!              ---------

        IERR=0


!*      3.1  Spectral dimensions

        IF(ITRONC.NE.KTRONC) THEN
          WRITE(KULOUT,*) ' TRUNCATION MISMATCH : '                     &
     &    ,'FILE = ',ITRONC, ' ; ARGUMENT = ',KTRONC
          IERR=1
        ENDIF

!*      3.2  Spectral-related dimensions

        IF(INXLON.NE.KNXLON) THEN
          WRITE(KULOUT,*) ' MAX. NUMBER OF LONGITUDES MISMATCH : '      &
     &    ,'FILE = ',INXLON, ' ; ARGUMENT = ',KNXLON
          IERR=1
        ENDIF
        IF (LDFICP) THEN
          IF(INLATI.NE.(KDGL+2)) THEN
            WRITE(KULOUT,*) 'MAX. NUMBER OF LATITUDES MISMATCH : '      &
     &      ,'FILE = ',INLATI, ' INCLUDING POLES ; ARGUMENT = ',KDGL
            IERR=1
          ELSE
            IF(LLPOLE) THEN
              ISTROW=0
            ELSE
              ISTROW=1
            ENDIF
            DO JLAT = ISTROW, (INLATI-1)/2
              IF(KNLOPA(JLAT).NE.INLOPA(JLAT+1)) THEN
                WRITE(KULOUT,*) ' NUMBER OF LONGITUDES MISMATCH ON ',   &
     &           'ROW ',JLAT,' : ',                                     &
     &           'FILE = ',INLOPA(JLAT+1), ' ; ARGUMENT = ',KNLOPA(JLAT)
                IERR=1
              ENDIF
              IF (KINF.EQ.0) THEN
                IF(KNOZPA(JLAT).NE.INOZPA(JLAT+1)) THEN
                  WRITE(KULOUT,*) ' WAVES NUMBER MISMATCH ON ',         &
     &           'ROW ',JLAT,' : ',                                     &
     &           'FILE = ',INOZPA(JLAT+1), ' ; ARGUMENT = ',KNOZPA(JLAT)
                  IERR=1
                ENDIF
              ENDIF
            ENDDO
          ENDIF
        ELSE
          IF(INLATI.NE.(KDGL)) THEN
            WRITE(KULOUT,*) 'NUMBER OF LATITUDES MISMATCH : '           &
     &      ,'FILE = ',INLATI, ' (NO POLES) ; ARGUMENT = ',KDGL
            IERR=1
          ELSE
            DO JLAT = 1, (INLATI+1)/2
              IF(KNLOPA(JLAT).NE.INLOPA(JLAT)) THEN
                WRITE(KULOUT,*) ' NUMBER OF LONGITUDES MISMATCH ON ',   &
     &           'ROW ',JLAT,' : ',                                     &
     &           'FILE = ',INLOPA(JLAT), ' ; ARGUMENT = ',KNLOPA(JLAT)
                IERR=1
              ENDIF
              IF (KINF.EQ.0) THEN
                IF(KNOZPA(JLAT).NE.INOZPA(JLAT)) THEN
                  WRITE(KULOUT,*) ' WAVES NUMBER MISMATCH ON ',         &
     &           'ROW ',JLAT,' : ',                                     &
     &           'FILE = ',INOZPA(JLAT), ' ; ARGUMENT = ',KNOZPA(JLAT)
                  IERR=1
                ENDIF
              ENDIF
            ENDDO
          ENDIF
        ENDIF


!*      3.3  Horizontal geometry

        IF(IHTYP.NE.KHTYP) THEN
          WRITE(KULOUT,*) ' HORIZONTAL GRID MISMATCH : '                &
     &    ,'FILE = ',IHTYP, ' ; ARGUMENT = ',KHTYP
          IERR=1
        ENDIF
        IF(ITYPTR.NE.KTYPTR) THEN
          WRITE(KULOUT,*) ' TRANSFORMATION MISMATCH : '                 &
     &    ,'FILE = ',ITYPTR, ' ; ARGUMENT = ',KTYPTR
          IERR=1
        ENDIF
        IF(ABS(PSLAPO-ZSLAPO).GT.PEPS) THEN
          WRITE(KULOUT,*) ' SINE OF LATITUDE OF POLE MISMATCH  : '      &
     &    ,'FILE = ',ZSLAPO, ' ; ARGUMENT = ',PSLAPO
          IERR=1
        ENDIF
        IF(ABS(COS(PLOCEN)-ZCLOPO).GT.PEPS) THEN
          WRITE(KULOUT,*) ' COSINE OF LONGITUDE OF POLE MISMATCH : '    &
     &    ,'FILE = ',ZCLOPO, ' ; ARGUMENT = ',COS(PLOCEN)
          IERR=1
        ENDIF
        IF(ABS(SIN(PLOCEN)-ZSLOPO).GT.PEPS) THEN
          WRITE(KULOUT,*) ' SINE OF LONGITUDE OF POLE MISMATCH : '      &
     &    ,'FILE = ',ZSLOPO, ' ; ARGUMENT = ',SIN(PLOCEN)
          IERR=1
        ENDIF
        IF(ABS(ZCODIL-PCODIL).GT.PEPS) THEN
          WRITE(KULOUT,*) ' STRETCHING MISMATCH : '                     &
     &    ,'FILE = ',ZCODIL, ' ; ARGUMENT = ',PCODIL
          IERR=1
        ENDIF
        IF(KQUAD.NE.IQUADF) THEN
          WRITE(KULOUT,*) ' QUADRATURE MISMATCH : ',                    &
     &    'FILE = ',IQUADF, ' ; ARGUMENT = ',KQUAD
          IERR=1
        ENDIF


!*      3.4  Vertical levels

        IF (KINF.EQ.0) THEN
          IF(INIVER.NE.KFLEV) THEN
            WRITE(KULOUT,*) ' NUMBER OF LEVELS MISMATCH : '             &
     &      ,'FILE = ',INIVER, ' ; ARGUMENT = ',KFLEV
            IERR=1
          ELSE
            ZEPS=PEPS*10.0_JPRB*MAX(ZREF,PREF)
            IERRA=0
            DO JFLEV = 0,KFLEV
              IF(ABS(ZVALH(JFLEV)*ZREF-PVALH(JFLEV)*PREF).GT.ZEPS) THEN
                WRITE(KULOUT,*) ' VERTICAL FUNCTION *A* MISMATCH ON ',  &
     &                          'LEVEL ',JFLEV,' : ',                   &
     &           'FILE = ',ZVALH(JFLEV), ' ; ARGUMENT = ',PVALH(JFLEV)
                IERRA=1
                IERR=1
              ENDIF
              IF(ABS(ZVBH(JFLEV)-PVBH(JFLEV)).GT.PEPS) THEN
                WRITE(KULOUT,*) ' VERTICAL FUNCTION *B* MISMATCH ON ',  &
     &                          'LEVEL ',JFLEV,' : ',                   &
     &           'FILE = ',ZVBH(JFLEV), ' ; ARGUMENT = ',PVBH(JFLEV)
                IERR=1
              ENDIF
            ENDDO
            IF (IERRA.NE.0) THEN
              WRITE(KULOUT,*) ' REFERENCE PRESSURE : ',                 &
     &                        'FILE = ',ZREF, ' ; ARGUMENT = ',PREF
            ENDIF
          ENDIF
        ENDIF


        IF(IERR.NE.0) THEN
          CALL SDL_SRLABORT
        ENDIF


      ELSEIF(KINF.EQ.1) THEN


!*       4.    Bring back information from file


!*      4.1  Pole of dilatation, stretching, truncation, coef. A, B

        KHTYP  = IHTYP
        KQUAD  = IQUADF
        KTYPTR = ITYPTR
        PCODIL = ZCODIL
        PSLAPO = ZSLAPO
        PLOCEN = SIGN(1.0_JPRB,ZSLOPO)*ACOS(ZCLOPO)
        KTRONC = ITRONC
        KFLEV  = INIVER
        PREF   = ZREF
        DO JLEV = 0,KFLEV
          PVALH(JLEV) = ZVALH(JLEV)
          PVBH(JLEV)  = ZVBH(JLEV)
        ENDDO

!*      4.2  Latitudes and longitudes.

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

      ELSE
        WRITE(KULOUT,*) 'INTERNAL ERROR : KINF=',KINF
        CALL SDL_SRLABORT
      ENDIF
! deallocate
       DEALLOCATE(INLOPA)
       DEALLOCATE(INOZPA)
       DEALLOCATE(ZSINLA)
       DEALLOCATE(ZVALH)
       DEALLOCATE(ZVBH)

      RETURN
      END SUBROUTINE PROCHIEN
