SUBROUTINE OPENFA (YDGEOMETRY,YDRIP,KFILE, KUNTIN, YDML_LBC, KDEB2, KFIN, KINDEX,&
                 & KDATE, CDFILE, CDNOMC, KINITMONTH)

!**** *OPENFA*  - Open a file Arpege

!     Purpose.
!     --------
!           To open a file Arpege/Aladin and test compatibility with model

!**   Interface.
!     ----------
!        *CALL* *OPENFA(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KFILE   - file identifier
!                 0 = historical file
!                 1 = minimization file
!                 2 = reference file
!                 3 = bias file for incremental DFI
!                 4 = reference file for blending
!                 5 = preprocessing file
!                 6 = background low resolution file
!                 7 = analysis low resolution
!                 8 = Surface analysis
!                 9 = coupling file (assumes LELAM=T)

!                10 = source climatology file (unique)
!                13 = SURFEX init data
!                14 = SURFEX clim data
!                17 = source climatology file #1
!                18 = source climatology file #2
!                19 = climatology file
!                11 = avarc reference file 

!                30 = cumulated fluxes file

!                40 = instantaneous fluxes file
!               -11 = Jk global analysis in lam geom. file
!                15 = analysis for IAU
!                16 = background for IAU 

!           90+pert = Surfex historical data for EKF pertubations
!          KINITMONTH : month of the initial file ; used to control the climatology, if provided in the interface

!        OUTPUT:
!         KUNTIN  - file unit number
!         KDEB2   - first latitude to be read from file
!         KFIN    - last latitude to be read from file
!         KINDEX  - First gridpoint to be read on a field
!         KDATE   - date in file

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls 'FA' and LFI routines.
!        Calls CHIEN and CCHIEN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE* from SUGRCLIA etc 
!      ORIGINAL : 97-11-17

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G. Desroziers and K. Yessad (sept 2005):
!       - adapt option LTRAJHR to METEO-FRANCE configurations.
!         => new KFILE=50 for high resolution trajectory files.
!         => new KFILE=51 for background files.
!      R. ElKhatib   24-Oct-2008 Merge YEMOP and YOMOPH
!      K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      P.Marguinaud 11-Sep-2012 Refactor using OPENFAINFO
!      B. Bochenek (Oct 2013): cubic LBC interpolation
!      P. Brousseau (feb-2014) reading analysis (kfile=15) and background
!      (kfile=16) for IAU 
!      K. Yessad (July 2014): Move some variables. 
!     ------------------------------------------------------------------

USE YEMLBC_MODEL , ONLY : TELBC_MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM     ,JPRB
USE YOMHOOK      , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN       , ONLY : NULOUT
USE YOMCST       , ONLY : RDAY
USE YOMVERT      , ONLY : VP00
USE YOMCT0       , ONLY : NQUAD, LELAM, NCONF, LINFLAT
USE YOMRIP0      , ONLY : NINDAT, NSSSSS
USE YOMRIP       , ONLY : TRIP
USE YOMCT1       , ONLY : LRFILAF
USE YOMCT3       , ONLY : NSTEP
USE YOMINI       , ONLY : LBIAS
USE YOMVAR       , ONLY : L3DFGAT
USE YEMLBC_INIT  , ONLY : LCCPL
USE YOMOPH0      , ONLY : LBCRESTART
USE YOMCT2       , ONLY : NSTAR2
USE YOMCT3       , ONLY : NSTEP 

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN),    TARGET   :: YDGEOMETRY
TYPE(TRIP)        , INTENT(IN)              :: YDRIP
INTEGER(KIND=JPIM), INTENT(IN)              :: KFILE
INTEGER(KIND=JPIM), INTENT(OUT)             :: KUNTIN
TYPE(TELBC_MODEL) , INTENT(IN),    OPTIONAL :: YDML_LBC
INTEGER(KIND=JPIM), INTENT(OUT),   OPTIONAL :: KDEB2
INTEGER(KIND=JPIM), INTENT(OUT),   OPTIONAL :: KFIN
INTEGER(KIND=JPIM), INTENT(OUT),   OPTIONAL :: KINDEX
INTEGER(KIND=JPIM), INTENT(OUT),   OPTIONAL :: KDATE(11)
CHARACTER(LEN=*)  , INTENT(IN),    OPTIONAL :: CDFILE
CHARACTER(LEN=*)  , INTENT(OUT),   OPTIONAL :: CDNOMC
INTEGER(KIND=JPIM), INTENT(IN),    OPTIONAL :: KINITMONTH

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IAN, IJOUR, IMOI, INBARI, IREP, ISSS, ISTEP, ITEST
INTEGER(KIND=JPIM) :: IDATE(11)

LOGICAL :: LLFICP, LLEXIST, LLFIRST

REAL(KIND=JPRB) :: ZEPS, ZFTIME, ZMTIME, ZMTIME1

CHARACTER (LEN=7)   :: CLSTTU
CHARACTER (LEN=200) :: CLFILE
CHARACTER (LEN=200) :: CLMESS
CHARACTER (LEN=16)  :: CLLEC
CHARACTER (LEN=16)  :: CLIDEN
LOGICAL :: LLERR
LOGICAL :: LLFIL

TYPE(GEOMETRY), POINTER :: YLGEOMETRY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "chien.h"

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "openfainfo.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OPENFA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, &
 & YDEGEO=>YDGEOMETRY%YREGEO)
ASSOCIATE(NDGENG=>YDDIM%NDGENG, NDGLG=>YDDIM%NDGLG, NDGSAG=>YDDIM%NDGSAG, &
 & NDLON=>YDDIM%NDLON, NSMAX=>YDDIM%NSMAX, &
 & NIOLEVG=>YDDIMV%NIOLEVG, &
 & LMAP=>YDEGEO%LMAP, &
 & NHTYP=>YDGEM%NHTYP, NLOENG=>YDGEM%NLOENG, NMENG=>YDGEM%NMENG, &
 & NSTTYP=>YDGEM%NSTTYP, RLOCEN=>YDGEM%RLOCEN, RMUCEN=>YDGEM%RMUCEN, &
 & RSTRET=>YDGEM%RSTRET, &
 & TSTEP=>YDRIP%TSTEP)
!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

CALL OPENFAINFO(KFILE,TSTEP,KUNTIN,CLFILE,CLLEC,ITEST,CLMESS,LLERR)

WRITE (NULOUT, '("OPENFA:")', ADVANCE = 'NO')
WRITE (NULOUT, *) TRIM (CLMESS)
IF (LLERR) CALL ABOR1('OPENFA : ABOR1 CALLED')


LLFIL = .TRUE.
IF (PRESENT (CDFILE)) THEN
  IF ((CDFILE /= '') .AND. (CDFILE /= CLFILE)) THEN
    WRITE (NULOUT, '("OPENFA:")', ADVANCE = 'NO')
    WRITE (NULOUT, *) KFILE, TRIM (CLFILE)//' -> '//TRIM(CDFILE)
    CLFILE = CDFILE
    LLFIL = .FALSE.
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    OPEN AND CHECK FILE.
!           --------------------

!*    2.1  CHECK FILE EXISTENCE
 
INQUIRE(FILE=CLFILE,EXIST=LLEXIST)
IF (.NOT.LLEXIST) THEN
  IF (KFILE == 4 .OR. KFILE == 17 .OR. KFILE == 18) THEN
    KUNTIN=-999
    IF (LHOOK) CALL DR_HOOK('OPENFA',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
ENDIF

!*    2.2   OPEN FILE.

INBARI=0
CLSTTU='OLD'

IF (LLFIL) THEN
  WRITE (NULOUT, '("OPENFA:")', ADVANCE = 'NO')
  WRITE (NULOUT, *) KFILE, TRIM (CLFILE)
ENDIF

CALL FAITOU(IREP,KUNTIN,.TRUE.,CLFILE,CLSTTU,.TRUE.,.TRUE.,1,1,INBARI,CLLEC)
CALL LFIMST(IREP,KUNTIN,.FALSE.)
IF (LRFILAF) THEN
  CALL LFILAF(IREP,KUNTIN,.FALSE.)
ENDIF

!*    2.3   READ AND TEST DATE AND IDENTIFICATOR

CALL FADIES(IREP,KUNTIN,IDATE)
CALL FALSIF(IREP,KUNTIN,CLIDEN)

IMOI=NMM(NINDAT)
IAN=NCCAA(NINDAT)
IJOUR=NDD(NINDAT)

IF (KFILE == 10) THEN
! Tests for climatology files of post-processing
  WRITE(NULOUT,*)' YOU READ CLIMATOLOGY FOR THE MONTH : ',IDATE(2)
  IF (PRESENT(KINITMONTH)) THEN
    WRITE(NULOUT,*) ' MONTH OF THE INITIAL FILE : ',KINITMONTH
    IF (IDATE(2) /= KINITMONTH) THEN
      WRITE(NULOUT,*)'SOURCE CLIM. AND INITIAL FILE DISAGREE ON MONTH'
      CALL ABOR1('OPENFA : ABOR1 CALLED')
    ENDIF
  ELSE
    WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
    IF (IDATE(2) /= IMOI) THEN
      WRITE(NULOUT,*)'SOURCE CLIMATOLOGY AND MODEL DISAGREE ON MONTH'
      CALL ABOR1('OPENFA : ABOR1 CALLED')
    ENDIF
  ENDIF
ELSEIF (KFILE == 14) THEN ! No date test for SURFEX PGD
ELSEIF (KFILE == 19) THEN
! Minimum tests for climatology files
  IF (IDATE(2) /= IMOI) THEN
    WRITE(NULOUT,*)' DIFFERENCE OF MONTH BETWEEN FILE AND MODEL'
    CALL ABOR1('OPENFA: ABOR1 CALLED')
  ENDIF
ELSEIF (KFILE == 17.OR.KFILE == 18) THEN
! "Canari" => no tests for climatology files here
  WRITE(NULOUT,*)' YOU READ FIELDS FOR THE MONTH : ',IDATE(2)
  WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
ELSE
! Normal cases
  IF (CLIDEN(1:3) == 'CLI') THEN
!   This is for deadstart
    WRITE(NULOUT,*)' YOU READ DEADSTART FIELDS FOR THE MONTH : ',IDATE(2)
    WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
    IF (IDATE(2) /= IMOI) THEN
      WRITE(NULOUT,*)' DIFFERENCE OF MONTH BETWEEN FILE AND MODEL'
      CALL ABOR1('OPENFA : ABOR1 CALLED')
    ENDIF
  ELSE
!   Normal start
    WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATE(3),' ',&
     & IDATE(2),' ',IDATE(1)  
    WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATE(4),'  ',IDATE(5)
    IF (IDATE(6) == 1) THEN
      WRITE(NULOUT,*) ' FORECAST RANGE IN HOURS : ',IDATE(7)
    ELSEIF (IDATE(6) == 2) THEN
      WRITE(NULOUT,*) ' FORECAST RANGE IN DAYS : ',IDATE(7)
      IDATE(7)=IDATE(7)*24
      WRITE(NULOUT,*) ' EQUIVALENCE IN DAYS : ',IDATE(7)
    ELSE
      WRITE(NULOUT,*) ' ERROR IN IDATE(6) : ',IDATE(6)
      IF (KFILE == 50) THEN
        ! ky: no ABOR1 for the time being but some more severe ABOR1
        !     can be coded in the future when optimising this case.
        WRITE(NULOUT,*)'OPENFA : HIGH RESOLUTION TRAJECTORY FILES'
        WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
        WRITE(NULOUT,*)'         EXECUTION CONTINUING'
      ELSEIF (KFILE == 51) THEN
        ! ky: no ABOR1 for the time being but some more severe ABOR1
        !     can be coded in the future when optimising this case.
        WRITE(NULOUT,*)'OPENFA : BACKGROUND FILES'
        WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
        WRITE(NULOUT,*)'         EXECUTION CONTINUING'
      ELSE
        CALL ABOR1('OPENFA : ABOR1 CALLED')
      ENDIF
    ENDIF
!   Test time range
    WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',IMOI,' ',IAN
    WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
    WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
    ISTEP=MAX(NSTEP,0)
    IF (ISTEP > 0) THEN
      WRITE(NULOUT,*) ' + ',ISTEP, ' STEPS'
    ENDIF
    ISSS=IDATE(7)*3600+IDATE(4)*3600+IDATE(5)*60
    ZFTIME=RTIME(IDATE(1),IDATE(2),IDATE(3),ISSS,RDAY)
    IF (KFILE == 9 .AND. .NOT.LBIAS) THEN
      ZMTIME=RTIME(IAN,IMOI,IJOUR,NSSSSS,RDAY)+ISTEP*TSTEP+YDML_LBC%TEFRCL
    ELSEIF(KFILE == 11) THEN
      ZMTIME=RTIME(IAN,IMOI,IJOUR,NSSSSS,RDAY)+ISTEP*TSTEP
    ELSE
      ZMTIME=RTIME(IAN,IMOI,IJOUR,NSSSSS,RDAY)
    ENDIF 
    LLFIRST = .FALSE.
    IF (KFILE == 9) THEN
      IF (NSTEP <= 0) THEN
        LLFIRST = .TRUE.
      ELSEIF (LBCRESTART) THEN
        LLFIRST = NSTEP == NSTAR2
      ENDIF
    ENDIF
    IF (LLFIRST) THEN
      ZMTIME1=ZMTIME-YDML_LBC%TEFRCL
    ELSE
      ZMTIME1=ZMTIME
    ENDIF
    IF ( (ZMTIME > ZFTIME+1800.0_JPRB.OR.ZMTIME <= ZFTIME-1800.0_JPRB)&
       & .AND.(ZMTIME1 > ZFTIME+1800.0_JPRB.OR.ZMTIME1 <= ZFTIME-1800.0_JPRB)) THEN  
      WRITE(NULOUT,*) ' DATE INCOHERENCE BETWEEN FILE AND MODEL'
      IF (L3DFGAT) THEN
         WRITE(NULOUT,*)'OPENFA : L3DFGAT : PAS D ABORT'
      ELSEIF((KFILE > 100000).AND.(KFILE < 200000)) THEN
         WRITE(NULOUT,*) 'OPENFA : READING ENSEMBLE MEMBERS, NO ABORT'
      ELSE
        IF (KFILE == 4) THEN
          WRITE(NULOUT,*) ' *** ABORT BLENDING ***'
          CALL FAIRME(IREP,KUNTIN,'UNKNOWN')
          KUNTIN=-999
          IF (LHOOK) CALL DR_HOOK('OPENFA',1,ZHOOK_HANDLE)
          RETURN
        ELSEIF (KFILE == 9) THEN
          IF (LMAP.AND.(.NOT.LCCPL)) THEN
            IF (.NOT. LBCRESTART) THEN
              WRITE(NULOUT,*) 'DIFFER. SHOULD BE 1 LBC RANGE!'
              CALL ABOR1('OPENFA : ABOR1 CALLED')
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' *** LMAP=.FALSE. or LCCPL-.TRUE. => NO ABORT ***'
          ENDIF
        ELSEIF (KFILE == 15) THEN
          ! pb: no ABOR1 for the time being but some more severe ABOR1
          !     can be coded in the future when optimising this case.
          WRITE(NULOUT,*)'OPENFA : ANALYSIS FILE FOR IAU'
          WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
          WRITE(NULOUT,*)'         EXECUTION CONTINUING'
        ELSEIF (KFILE == 16) THEN
          ! pb: no ABOR1 for the time being but some more severe ABOR1
          !     can be coded in the future when optimising this case.
          WRITE(NULOUT,*)'OPENFA : BACKGROUND FILE FOR IAU'
          WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
          WRITE(NULOUT,*)'         EXECUTION CONTINUING'
        ELSEIF (KFILE == 20) THEN
          ! pb: no ABOR1 for the time being but some more severe ABOR1
          !     can be coded in the future when optimising this case.
          WRITE(NULOUT,*)'OPENFA : ENSEMBLE MEMBERS'
          WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
          WRITE(NULOUT,*)'         EXECUTION CONTINUING'
        ELSEIF (KFILE == 50) THEN
          ! ky: no ABOR1 for the time being but some more severe ABOR1
          !     can be coded in the future when optimising this case.
          WRITE(NULOUT,*)'OPENFA : HIGH RESOLUTION TRAJECTORY FILES'
          WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
          WRITE(NULOUT,*)'         EXECUTION CONTINUING'
        ELSEIF (KFILE == 51) THEN
          ! ky: no ABOR1 for the time being but some more severe ABOR1
          !     can be coded in the future when optimising this case.
          WRITE(NULOUT,*)'OPENFA : BACKGROUND FILES'
          WRITE(NULOUT,*)'         NO ABORT FOR THE TIME BEING'
          WRITE(NULOUT,*)'         EXECUTION CONTINUING'
        ELSE
#ifdef HIRLAM_SPTD
          IF(NCONF==801.OR.LFORCENL) THEN
            WRITE(NULOUT,*)' BEWARE: CONF 801 OR LFORCENL BYPASSES THIS CONFLICT '
          ELSE
            IF(.NOT.LINFLAT) CALL ABOR1('OPENFA : ABOR1 CALLED')
          ENDIF
#endif
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*    2.4   READ AND TEST FRAME

ZEPS=EPSILON(1.0_JPRB)*10000.0_JPRB
YLGEOMETRY => YDGEOMETRY
IF (.NOT.LELAM) THEN
  CALL CHIEN(CLLEC,YLGEOMETRY%YRGEM%NSTTYP,YLGEOMETRY%YRGEM%RMUCEN,YLGEOMETRY%YRGEM%RLOCEN,&
           &YLGEOMETRY%YRGEM%RSTRET,YLGEOMETRY%YRDIM%NSMAX,YLGEOMETRY%YRDIM%NDGLG,&
           &YLGEOMETRY%YRDIM%NDLON,YLGEOMETRY%YRGEM%NLOENG,YLGEOMETRY%YRGEM%NMENG,YLGEOMETRY%YRGEM%NHTYP,&
     & YLGEOMETRY%YRDIMV%NIOLEVG,VP00,YLGEOMETRY%YVABIO%VALH,&
   & YLGEOMETRY%YVABIO%VBH,NQUAD,ITEST,NDGSAG,NDGENG,ZEPS,LLFICP,&
   & NULOUT)  
  IF (LLFICP) THEN
    WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
  ELSE
    WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
  ENDIF
ELSE
  CALL CCHIEN(YLGEOMETRY,CLLEC,KUNTIN,ITEST)
  LLFICP=.FALSE.
ENDIF

IF (PRESENT (KDEB2))  KDEB2=1
IF (PRESENT (KFIN))   KFIN=NDGLG
IF (PRESENT (KDATE))  KDATE=IDATE
IF (PRESENT (CDNOMC)) CDNOMC = CLLEC

IF (PRESENT (KINDEX)) THEN
  IF (LLFICP) THEN
    KINDEX=NLOENG(1)
  ELSE
    KINDEX=0
  ENDIF
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('OPENFA',1,ZHOOK_HANDLE)
END SUBROUTINE OPENFA

