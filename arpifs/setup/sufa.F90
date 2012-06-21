SUBROUTINE SUFA

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NSCRTCH  ,NINISH   ,NPPPSH
USE YOMCT0   , ONLY : LARPEGEF ,NCONF
USE YOMFA    , ONLY : NVGRIB,   NBITPG   ,NBITCS   ,NSTRON   ,NPULAP
USE YOMARG   , ONLY : NARGS    ,CUNMEXP
USE YOMMP    , ONLY : MYPROC
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMOP    , ONLY : CFNPL

#ifdef DOC

!**** *SUFA*  - Initialize characteristics for GRIB packing
!               in FA files (to do before FA files opening)
!               Sous-programme de definition de quelques caracteristiques
!               du compactage GRIB dans les fichiers FA (a appeler avant
!               l'ouverture des fichiers FA)

!     PURPOSE.
!     --------
!        Read namelist NAMFA / Lit et verifie la namelist NAMFA.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        MODULE YOMLUN
!        MODULE YOMCT0B
!        MODULE YOMFA
!        NAMELIST NAMFA

!     METHOD.
!     -------
!

!     EXTERNALS.
!     ----------
!        calls FAVORI and FAGIOT
!        Is called by SU0YOMA.

!     REFERENCE.
!     ----------
!

!     AUTHOR.
!     -------
!        D. Paradis  *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-07-27
!        Modified by D. Paradis 00-08-03: NVGRIB variable introduction
!       R. El Khatib 01-01-25 Cleanings
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M :: IDMOPL, IUNTIN, INBARI, IREP

CHARACTER(LEN=50) :: CLFNISH
CHARACTER(LEN=16) :: CLLEC
CHARACTER(LEN=12) :: CLSCRTCH

LOGICAL :: LLEXIST

#include "namfa.h"

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

IF (LARPEGEF) THEN

! FAVORI gives implicit options of GRIB packing for *FA* files
  CALL FAVORI (NVGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL)

ELSE

  NBITPG=24
  NBITCS=24
  NVGRIB=2
  NSTRON=10
  NPULAP=1

ENDIF


!     ------------------------------------------------------------------

!*       2. READ NAMELIST
!           -------------

CALL POSNAM(NULNAM,'NAMFA')
READ(NULNAM,NAMFA)
WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMFA'')')
WRITE(UNIT=NULOUT,FMT=&
 &     '(''   NVGRIB ='',I2,''   NBITPG ='',I3,''   NBITCS ='',I3,&
 &       ''   NSTRON ='',I4,''   NPULAP ='',I2,/)')&
 &     NVGRIB,NBITPG, NBITCS, NSTRON, NPULAP


!     ------------------------------------------------------------------

!*       3. Control and set up of GRIB packing parameters for files ARPEGE/ALADIN
!           ---------------------------------------------------------------------

IF (LARPEGEF) THEN
  CALL FAGIOT ( NVGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL )
! Try to find out which values are used  : to achieve this : one should 
! create a new file environement
  IF (NCONF /= 901 .AND. (NARGS > 0.OR.NFPCT0==0)) THEN
    IF (NFPCT0 /= 0) THEN
      CLFNISH='ICMSH'//CUNMEXP//'INIT'
      IUNTIN=NINISH
    ELSE
      CLFNISH=CFNPL
      IUNTIN=NPPPSH
    ENDIF
    INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
    IF (LLEXIST) THEN
      CLLEC='CADRE LECTURE   '
      INBARI=0
      CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,.TRUE.,1,1,INBARI,CLLEC)
      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      CALL FANOUV(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,&
       &INBARI,CLLEC)
      CALL FAVEUR(IREP,NSCRTCH,NVGRIB,NBITPG,NBITCS,NSTRON,NPULAP,IDMOPL)
      CALL FAIRNO(IREP,NSCRTCH,'DELETE')
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
    ENDIF
  ENDIF
ENDIF

WRITE(UNIT=NULOUT,FMT='(/,'' MODULE YOMFA'')')
WRITE(UNIT=NULOUT,FMT=&
 &     '(''   NVGRIB ='',I2,''   NBITPG ='',I3,''   NBITCS ='',I3,&
 &       ''   NSTRON ='',I4,''   NPULAP ='',I2,/)')&
 &     NVGRIB,NBITPG, NBITCS, NSTRON, NPULAP

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUFA
