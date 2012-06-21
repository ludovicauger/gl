SUBROUTINE ECHIEN(CDNAMC,KNUM,KTYPTR,LDMAP,&
            &KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,&
            &PBETA,KFLEV,PREF,PVALH,PVBH,KINF,&
            &PEPS,KULOUT)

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
!                            -1 ==> Checks for climate file
!                            and call abort at "warning" mismatch.
!                            0 ==> Checks for all files 
!                            and call abort at "warning" mismatch.
!                            -2 ==> Checks for all files
!                            and call abort at "fatal" mismatch.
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
!        Modification : 97-07-17  R El Khatib (Remove test on NSOTRP since
!          all actual four corners are controlled)                    
!        Modification : 97-07-22  R El Khatib (Deep cleanup+KINF=-2/-3)
!        Modification : 97-09-17  R El Khatib + J.-F. Estrade (Bugfix on 
!                                 arrays  dimensionnings)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of some obsolete comments about poles.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGL
INTEGER_M :: KFLEV
INTEGER_M :: KINF
INTEGER_M :: KNUM
INTEGER_M :: KNXLON
INTEGER_M :: KTRONC
INTEGER_M :: KTYPTR
INTEGER_M :: KULOUT

!     DUMMY LOGICAL SCALARS
LOGICAL LDMAP

!     DUMMY REAL SCALARS
REAL_B :: PBETA
REAL_B :: PEPS
REAL_B :: PREF


!     ------------------------------------------------------------------





!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMXXLAT
INTEGER_M :: JPMXXLEV
INTEGER_M :: JPXGEO
INTEGER_M :: JPXIND
INTEGER_M :: JPXPAH

PARAMETER(JPMXXLEV=100,JPMXXLAT=322)
PARAMETER(JPXGEO=18, JPXPAH=8,JPXIND=1)
CHARACTER*16 CDNAMC*16

INTEGER_M :: KNLOPA(JPXPAH),KNOZPA(JPXIND)
REAL_B :: PVALH(0:KFLEV),PVBH(0:KFLEV),PSINLA(JPXGEO)

!* Local arrays:

INTEGER_M :: INLOPA(JPMXXLAT),INOZPA(JPMXXLAT)
REAL_B ::    ZVALH(0:JPMXXLEV),ZVBH(0:JPMXXLEV)
REAL_B ::    ZSINLA(JPMXXLAT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IERRA, II, INIVER, INLATI, INXLON,&
             &ITRONC, ITYPTR, JFLEV, JL, JLEV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLMAP

!     LOCAL REAL SCALARS
REAL_B :: Z2PI, ZCLOPO, ZCODIL, ZDIFF, ZREF, ZSLAPO, ZSLOPO


!     ------------------------------------------------------------------


!*       1.    Read file characteristics
!              -------------------------

WRITE(KULOUT,*) ' HAF, HAF : CADRE : ',CDNAMC
CALL FACIES(CDNAMC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
            &INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,ZVALH,&
            &ZVBH,.FALSE.)

!     ------------------------------------------------------------------


!*       2.    Preliminary test
!              ----------------
! 
IF(ITYPTR > 0) THEN
  WRITE(KULOUT,*) 'YOU ARE USING A FILE ARPEGE ',&
   &'WHILE THE MODEL EXPECTS A FILE ALADIN'
  CALL ABOR1('ECHIEN: ABOR1 CALLED')
ELSE
  ITYPTR = - ITYPTR
  LLMAP=ZCODIL >= _ZERO_
ENDIF



IF((KINF == 0).OR.(KINF == -1).OR.(KINF == -2).OR.(KINF == -3)) THEN


!*       3.    Checklist
!              ---------

  Z2PI = _TWO_*RPI
  IERR=0

!*      3.1  Spectral dimensions

  IF(INLOPA(2) == 1.AND.KNLOPA(2) == 1) THEN
    IF(ITRONC /= KTRONC) THEN
      WRITE(KULOUT,*) ' TRUNCATION NSMAX MISMATCH : '&
       &,'FILE = ',ITRONC, ' ; ARGUMENT = ',KTRONC
      IERR=1
    ENDIF
    IF(ITYPTR /= KTYPTR) THEN
      WRITE(KULOUT,*) ' TRUNCATION NMSMAX MISMATCH : '&
       &,'FILE = ',ITYPTR, ' ; ARGUMENT = ',KTYPTR
      IERR=1
    ENDIF
  ENDIF
  IF ((INLOPA(2) /= 0.AND.KNLOPA(2) /= 0).OR.&
   &(.NOT.LLMAP.AND..NOT.LDMAP)) THEN
    IF(INXLON /= KNXLON) THEN
      WRITE(KULOUT,*) ' NUMBER OF LONGITUDES MISMATCH : '&
       &,'FILE = ',INXLON, ' ; ARGUMENT = ',KNXLON
      IERR=1
    ENDIF
    IF(INLATI /= KDGL) THEN
      WRITE(KULOUT,*) ' NUMBER OF LATITUDES MISMATCH : '&
       &,'FILE = ',INLATI, ' ; ARGUMENT = ',KDGL
      IERR=1
    ENDIF
  ENDIF


!*      3.3  Horizontal geometry

  IF((LDMAP.AND..NOT.LLMAP).OR.(LLMAP.AND..NOT.LDMAP)) THEN

    WRITE(KULOUT,*) ' HORIZONTAL REPRESENTATION LMAP MISMATCH : '&
     &,'FILE = ',LLMAP, ' ; ARGUMENT = ',LDMAP
    IERR=1

  ELSEIF(LLMAP.AND.LDMAP) THEN

    IF(NINT(ZSINLA(1)) /= NINT(PSINLA(1))) THEN
      WRITE(KULOUT,*) ' ROTATION PARAMETER MISMATCH : '&
       &,'FILE = ',NINT(ZSINLA(1)), ' ; ARGUMENT = ',NINT(PSINLA(1))
      IERR=1
    ENDIF

    ZDIFF=ABS(MOD(ZSINLA(2)-PSINLA(2),Z2PI))
    IF(ZDIFF > PEPS.AND.(Z2PI-ZDIFF) > PEPS) THEN
      WRITE(KULOUT,*) ' ROTATION REFERENCE LONGITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(2), ' ; ARGUMENT = ',PSINLA(2)
      CALL ABOR1('ECHIEN: ABOR1 CALLED')
      IERR=1
    ENDIF

    IF(ABS(ZSINLA(3)-PSINLA(3)) > PEPS) THEN
      WRITE(KULOUT,*) ' ROTATION REFERENCE LATITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(3), ' ; ARGUMENT = ',PSINLA(3)
      IERR=1
    ENDIF

    ZDIFF=ABS(MOD(ZSLAPO-PBETA,Z2PI))
    IF(ZDIFF > PEPS.AND.(Z2PI-ZDIFF) > PEPS) THEN
      WRITE(KULOUT,*) ' EBETA ANGLE MISMATCH : '&
       &,'FILE = ',ZSLAPO, ' ; ARGUMENT = ',PBETA
      CALL ABOR1('ECHIEN: ABOR1 CALLED')
      IERR=1
    ENDIF

    ZDIFF=ABS(MOD(ZSINLA(4)-PSINLA(4),Z2PI))
    IF(ZDIFF > PEPS.AND.(Z2PI-ZDIFF) > PEPS) THEN
      WRITE(KULOUT,*) ' SOUTH WEST LONGITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(4), ' ; ARGUMENT = ',PSINLA(4)
      IERR=1
    ENDIF

    IF(ABS(ZSINLA(5)-PSINLA(5)) > PEPS) THEN
      WRITE(KULOUT,*) ' SOUTH WEST LATITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(5), ' ; ARGUMENT = ',PSINLA(5)
      IERR=1
    ENDIF

    ZDIFF=ABS(MOD(ZSINLA(6)-PSINLA(6),Z2PI))
    IF(ZDIFF > PEPS.AND.(Z2PI-ZDIFF) > PEPS) THEN
      WRITE(KULOUT,*) ' NORTH EAST LONGITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(6), ' ; ARGUMENT = ',PSINLA(6)
      IERR=1
    ENDIF

    IF(ABS(ZSINLA(7)-PSINLA(7)) > PEPS) THEN
      WRITE(KULOUT,*) ' NORTH EAST LATITUDE MISMATCH : '&
       &,'FILE = ',ZSINLA(7), ' ; ARGUMENT = ',PSINLA(7)
      IERR=1
    ENDIF

    IF(SIGN(_ONE_,ZSINLA(10)) > 0.OR.SIGN(_ONE_,PSINLA(10)) > _ZERO_) THEN
      IF(ABS(ZSINLA(10)-PSINLA(10)) > PEPS) THEN
        WRITE(KULOUT,*) ' PROJECTION PARAMETER MISMATCH :'&
         &,' FILE = ',ZSINLA(10), ' ; ARGUMENT = ',PSINLA(10)
        IERR=1
      ENDIF
    ENDIF

    IF(NINT(ZSINLA(12)) /= NINT(PSINLA(12))) THEN
      WRITE(KULOUT,*) ' CHOICE OF PROJECTION REFERENCE POINT '&
       &,'MISMATCH : '&
       &,' FILE = ',ZSINLA(12), ' ; ARGUMENT = ',PSINLA(12)
      IERR=1
    ENDIF

    ZDIFF=ABS(MOD(ZSINLA(8)-PSINLA(8),Z2PI))
    IF(ZDIFF > PEPS.AND.(Z2PI-ZDIFF) > PEPS) THEN
      WRITE(KULOUT,*) ' PROJECTION REFERENCE LONGITUDE MISMATCH :'&
       &,' FILE = ',ZSINLA(8), ' ; ARGUMENT = ',PSINLA(8)
      IERR=1
    ENDIF

    IF(ABS(ZSINLA(9)-PSINLA(9)) > PEPS) THEN
      WRITE(KULOUT,*) ' PROJECTION REFERENCE LATITUDE MISMATCH :'&
       &,' FILE = ',ZSINLA(9), ' ; ARGUMENT = ',PSINLA(9)
      IERR=1
    ENDIF

    IF(INLOPA(2) == 0) THEN
      IF(KNLOPA(2) /= 0) THEN
!             Abort when extension zone in argument is NOT null
        IF ((KNLOPA(4)-KNLOPA(3)+1 /= KNXLON).OR.&
         &(KNLOPA(6)-KNLOPA(5)+1 /= KDGL)) THEN
          IF(KINF == 0.OR.KINF == -1) THEN
            WRITE(KULOUT,*) 'HORIZONTAL DOMAIN INDICATOR (NDOM) ',&
             &'MISMATCH : ',&
             &'FILE = ',INLOPA(2), ' (C+I) ; ARGUMENT = ',KNLOPA(2),&
             &' (C+I+E)'
            WRITE(KULOUT,*) ' PROPER INITIALIZATION OF (E) '&
             &,'IS EXPECTED IN THE CALLING SUBROUTINE'
            IF(KINF == 0) THEN
              II=-2
            ELSE
              II=-3
            ENDIF
            WRITE(KULOUT,*) ' WHEN THIS IS OK, SET KINF=',II,&
             &' IN THE CALLING SUBROUTINE TO ANIHILATE THIS ABORT'
            IERR=1
          ENDIF
        ENDIF
      ENDIF
    ELSE
      IF(KNLOPA(2) == 0) THEN
!             Warning when extension zone in file is NOT null
        IF ((INLOPA(4)-INLOPA(3)+1 /= INXLON).OR.&
         &(INLOPA(6)-INLOPA(5)+1 /= INLATI)) THEN
          IF(KINF == 0.OR.KINF == -1) THEN
            WRITE(KULOUT,*) 'HORIZONTAL DOMAIN INDICATOR (NDOM) ',&
             &'MISMATCH : ',&
             &'FILE = ',INLOPA(2), ' (C+I+E) ; ARGUMENT = ',&
             &KNLOPA(2),' (C+I)'
            WRITE(KULOUT,*) ' PROPER INITIALIZATION OF (E) '&
             &,'IS EXPECTED IN THE CALLING SUBROUTINE'
            IF(KINF == 0) THEN
              II=-2
            ELSE
              II=-3
            ENDIF
            WRITE(KULOUT,*) ' WHEN THIS IS OK, SET KINF=',II,&
             &' IN THE CALLING SUBROUTINE TO ANIHILATE THIS ABORT'
            IERR=1
          ENDIF
        ENDIF
      ELSEIF(INLOPA(2) == 1.AND.KNLOPA(2) == -1) THEN
        WRITE(KULOUT,*) ' CAUTION : FILE CONTAINS SPECTRALLY ','FITTED DATA'
      ELSEIF(INLOPA(2) == -1.AND.KNLOPA(2) == 1) THEN
        WRITE(KULOUT,*) ' CAUTION : FILE CONTAINS UNFITTED DATA'
      ENDIF
    ENDIF

    IF(INLOPA(3) /= KNLOPA(3)) THEN
      WRITE(KULOUT,*) ' START INDEX FOR C+I IN X DIRECTION '&
       &,'(NDLUN) MISMATCH : '&
       &,' FILE = ',INLOPA(3), ' ; ARGUMENT = ',KNLOPA(3)
      IERR=1
    ENDIF

    IF(INLOPA(4) /= KNLOPA(4)) THEN
      WRITE(KULOUT,*) ' END INDEX FOR C+I IN X DIRECTION '&
       &,'(NDLUX) MISMATCH : '&
       &,' FILE = ',INLOPA(4), ' ; ARGUMENT = ',KNLOPA(4)
      IERR=1
    ENDIF

    IF(INLOPA(5) /= KNLOPA(5)) THEN
      WRITE(KULOUT,*) ' START INDEX FOR C+I IN Y DIRECTION '&
       &,'(NDGUN) MISMATCH : '&
       &,' FILE = ',INLOPA(5), ' ; ARGUMENT = ',KNLOPA(5)
      IERR=1
    ENDIF

    IF(INLOPA(6) /= KNLOPA(6)) THEN
      WRITE(KULOUT,*) ' END INDEX FOR C+I IN Y DIRECTION '&
       &,'(NDGUX) MISMATCH : '&
       &,' FILE = ',INLOPA(6), ' ; ARGUMENT = ',KNLOPA(6)
      IERR=1
    ENDIF

    IF(INLOPA(7) /= KNLOPA(7)) THEN
      WRITE(KULOUT,*) 'CAUTION : LENGTH OF I ZONE IN X DIRECTION '&
       &,'(NBZONL) MISMATCH : '&
       &,' FILE = ',INLOPA(7), ' ; ARGUMENT = ',KNLOPA(7)
    ENDIF

    IF(INLOPA(8) /= KNLOPA(8)) THEN
      WRITE(KULOUT,*) 'CAUTION : LENGTH OF I ZONE IN Y DIRECTION '&
       &,'(NBZONG) MISMATCH : '&
       &,' FILE = ',INLOPA(8), ' ; ARGUMENT = ',KNLOPA(8)
    ENDIF

  ELSE

    IF(ABS(ZSINLA(13)-PSINLA(13)) > PEPS) THEN
      WRITE(KULOUT,*) ' WAVE LENGTH IN X DIRECTION  MISMATCH : '&
       &,'FILE = ',ZSINLA(13), ' ; ARGUMENT = ',PSINLA(13)
      IERR=1
    ENDIF

    IF(ABS(ZSINLA(14)-PSINLA(14)) > PEPS) THEN
      WRITE(KULOUT,*) ' WAVE LENGTH IN Y DIRECTION  MISMATCH : '&
       &,'FILE = ',ZSINLA(14), ' ; ARGUMENT = ',PSINLA(14)
      IERR=1
    ENDIF

  ENDIF


!*      3.4  Vertical levels

  IF (KINF == 0.OR.KINF == -2) THEN
    IF(INIVER /= KFLEV) THEN
      WRITE(KULOUT,*) ' NUMBER OF LEVELS MISMATCH : '&
       &,'FILE = ',INIVER, ' ; ARGUMENT = ',KFLEV
      IERR=1
    ELSE
      IERRA=0
      DO JFLEV = 0,KFLEV
        IF(ABS(ZVALH(JFLEV)*ZREF-PVALH(JFLEV)*PREF) > PEPS) THEN
          WRITE(KULOUT,*) ' VERTICAL FUNCTION *A* MISMATCH ON ',&
           &'LEVEL ',JFLEV,' : ',&
           &'FILE = ',ZVALH(JFLEV), ' ; ARGUMENT = ',PVALH(JFLEV)
          IERRA=1
          IERR=1
        ENDIF
        IF(ABS(ZVBH(JFLEV)-PVBH(JFLEV)) > PEPS) THEN
          WRITE(KULOUT,*) ' VERTICAL FUNCTION *B* MISMATCH ON ',&
           &'LEVEL ',JFLEV,' : ',&
           &'FILE = ',ZVBH(JFLEV), ' ; ARGUMENT = ',PVBH(JFLEV)
          IERR=1
        ENDIF
      ENDDO
      IF (IERRA /= 0) THEN
        WRITE(KULOUT,*) ' REFERENCE PRESSURE : ',&
         &'FILE = ',ZREF, ' ; ARGUMENT = ',PREF
      ENDIF
    ENDIF
  ENDIF


!*      3.5  Packing characteristics (fatal ???)

  IF(INLOPA(1) /= KNLOPA(1)) THEN
    WRITE(KULOUT,*) ' PACKING PARAMETER MISMATCH : '&
     &,'FILE = ',INLOPA(1), ' ; ARGUMENT = ',KNLOPA(1)
    IERR=1
  ENDIF



  IF(IERR /= 0) THEN
    CALL ABOR1('ECHIEN: ABOR1 CALLED')
  ENDIF


!     ------------------------------------------------------------------

!*       4.    Bring back information on file
!              ------------------------------


ELSEIF(KINF == 1) THEN

!*       4.1  Truncation, number of levels, ref. pressure, coef. A, B

  KTYPTR = ITYPTR
  LDMAP  = ZCODIL >= _ZERO_
  KTRONC = ITRONC
  KFLEV  = INIVER
  PREF   = ZREF
  DO JLEV = 0,KFLEV
    PVALH(JLEV) = ZVALH(JLEV)
    PVBH (JLEV) = ZVBH (JLEV)
  ENDDO

!*      4.2  Geometrical characteristics

  KNXLON = INXLON
  KDGL   = INLATI
  PBETA  = ZSLAPO
  DO JL= 1, JPXGEO
    PSINLA(JL) = ZSINLA(JL)
  ENDDO
  DO JL= 1, JPXPAH
    KNLOPA(JL) = INLOPA(JL)
  ENDDO

ELSE
  WRITE(KULOUT,*) 'INTERNAL ERROR : KINF = ',KINF
  CALL ABOR1('ECHIEN: ABOR1 CALLED')
ENDIF

RETURN
END SUBROUTINE ECHIEN
