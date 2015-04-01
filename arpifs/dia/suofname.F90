SUBROUTINE SUOFNAME(KSTEP,KDIGITS,CDLABEL,CDOFNAME,CDINC)

!**** *SUOFNAME*  - Setup an output filename

!     Purpose.
!     --------
!           To compute an output filename

!     Explicit arguments :
!     --------------------

!           KSTEP    : (input) time step
!           KDIGITS  : (input optional) number of digits for timestamp if timestep >= 0
!           CDLABEL  : (input) file label
!           CDOFNAME : (output) filename (including timestamp)
!           CDINC    : (output optional) timestamp

!     Externals.
!     ----------

!     Author.
!     -------
!        Ryad EL KHATIB *METEO-FRANCE*
!        Original : 23-Oct-2008 from inifaout and others

!     Modifications.
!     --------------
!        P.Marguinaud: 26-Apr-2012 : Add minutes in filename
!        H.Varella   : 25-July-2012: Introduction of the LWRIBVEC_FULL key
!        P.Marguinaud: 10-Oct-2013 : More minutes in filename
!        K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMOPH   , ONLY : YROPH
USE YOMCT0   , ONLY : CNMEXP, LINFLAT
USE YOMRIP   , ONLY : YRRIP
USE YOMVAR   , ONLY : MBGVEC, LWRIBVEC_FULL
USE YOMLUN   , ONLY : NULOUT
USE QACTEX   , ONLY : LAEINC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)            :: KSTEP
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL  :: KDIGITS
CHARACTER(LEN=*)  ,INTENT(IN)            :: CDLABEL
CHARACTER(LEN=*)  ,INTENT(OUT)           :: CDOFNAME
CHARACTER(LEN=*)  ,INTENT(OUT), OPTIONAL :: CDINC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IINC, ILENINC, ILENOFNAME, IDIGITS, IST
CHARACTER(LEN=5)   :: CLSTEP
CHARACTER(LEN=16)  :: CLINC
CHARACTER(LEN=5)   :: CLMEMBER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "get_clinc.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUOFNAME',0,ZHOOK_HANDLE)
ASSOCIATE(CFPATH=>YROPH%CFPATH, LINC=>YROPH%LINC, NLPATH=>YROPH%NLPATH, &
 & NTIMEFMT=>YROPH%NTIMEFMT, &
 & TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

!*           COMPUTE TIME STAMP & OUTPUT FILE NAME
!            -------------------------------------

IDIGITS=4
IF (PRESENT(KDIGITS)) THEN
  IF (KDIGITS > 6) THEN
    CALL ABOR1('SOUFNAME:KDIGITS COULD NOT EXCEED 6')
  ELSE
    IDIGITS=MAX(1,KDIGITS)
  ENDIF
ENDIF

CDOFNAME=' '
IST=6-IDIGITS+1

IF (CDLABEL=='ICMCM') THEN

! coupled fields for COM method
! Sure we don't use LINC ?
! Should we support CFPATH ?
  IF (KSTEP < 0) THEN
    ILENOFNAME=LEN(CDLABEL)+4+LEN(CLSTEP)
    IF (ILENOFNAME > LEN(CDOFNAME)) CALL ABOR1('SUOFNAME:CDOFNAME TOO SHORT')
    WRITE(CLSTEP,'(I5.4)') KSTEP
    CDOFNAME=CDLABEL//CNMEXP(1:4)//CLSTEP
    IF (PRESENT(CDINC)) THEN
      ILENINC=LEN(CLSTEP)
      IF (ILENINC > LEN(CDINC)) CALL ABOR1('SUOFNAME:CDINC TOO SHORT')
      CDINC=CLSTEP
    ENDIF
  ELSE
    ILENOFNAME=LEN(CDLABEL)+5+IDIGITS
    IF (ILENOFNAME > LEN(CDOFNAME)) CALL ABOR1('SUOFNAME:CDOFNAME TOO SHORT')
    WRITE(CLINC,'(I6.6)') IINC
    CDOFNAME=CDLABEL//CNMEXP(1:4)//'+'//CLINC(IST:6)
    IF (PRESENT(CDINC)) THEN
      IF (IDIGITS > LEN(CDINC)) CALL ABOR1('SUOFNAME:CDINC TOO SHORT')
      CDINC=CLINC(IST:6)
    ENDIF
  ENDIF

ELSE

! 'standard' ICMSH case
  IF (KSTEP < 0) THEN
    WRITE(CLSTEP,'(I5.4)') KSTEP
    IF (NLPATH >=1) THEN
      ILENOFNAME=NLPATH+LEN(CDLABEL)+4+LEN(CLSTEP)
      IF (ILENOFNAME > LEN(CDOFNAME)) CALL ABOR1('SUOFNAME:CDOFNAME TOO SHORT')
      CDOFNAME=YROPH%CFPATH(1:NLPATH)//CDLABEL//CNMEXP(1:4)//CLSTEP
    ELSE
      ILENOFNAME=LEN(CDLABEL)+4+LEN(CLSTEP)
      IF (ILENOFNAME > LEN(CDOFNAME)) CALL ABOR1('SUOFNAME:CDOFNAME TOO SHORT')
      CDOFNAME=CDLABEL//CNMEXP(1:4)//CLSTEP
    ENDIF
    IF (PRESENT(CDINC)) THEN
      ILENINC=LEN(CLSTEP)
      IF (ILENINC > LEN(CDINC)) CALL ABOR1('SUOFNAME:CDINC TOO SHORT')
      CDINC=CLSTEP
    ENDIF
  ELSE

    CALL GET_CLINC (CLINC, KSTEP, IST)

    IF (NLPATH >=1) THEN
      CDOFNAME=YROPH%CFPATH(1:NLPATH)//CDLABEL//CNMEXP(1:4)//'+'//TRIM(CLINC)
    ELSE
      CDOFNAME=CDLABEL//CNMEXP(1:4)//'+'//TRIM(CLINC)
    ENDIF

    IF (PRESENT (CDINC)) THEN
      IF (LEN_TRIM (CLINC) > LEN (CDINC)) CALL ABOR1('SUOFNAME:CDINC TOO SHORT')
      CDINC = TRIM (CLINC)
    ENDIF

  ENDIF

  IF ((LINFLAT.AND.LAEINC) .OR. LWRIBVEC_FULL) THEN
    WRITE(NULOUT,*)MBGVEC
    WRITE(CLMEMBER(1:5),'(''_m'',I3.3)')MBGVEC
    WRITE(NULOUT,*)'CLMEMBER :',CLMEMBER
    WRITE(NULOUT,*)'CDOFNAME AVANT MODIF :',TRIM(CDOFNAME)
    CDOFNAME=TRIM(CDOFNAME)//CLMEMBER
    WRITE(NULOUT,*)'CDOFNAME APRES MODIF :',TRIM(CDOFNAME)
  ENDIF

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUOFNAME',1,ZHOOK_HANDLE)
END SUBROUTINE SUOFNAME

