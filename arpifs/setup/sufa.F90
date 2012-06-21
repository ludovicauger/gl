SUBROUTINE SUFA

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0B  , ONLY : LECMWF
USE YOMFA    , ONLY : NBITPG   ,NBITCS   ,NSTRON   ,NPULAP

#ifdef DOC

!**** *SUFA*  - Initialize characteristics for GRIB packing
!               in FA files (to do before FA files opening)
!               Sous-programme de definition de quelques caracteristiques
!               du compactage GRIB dans les fichiers FA (a faire avant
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
!        Modified by 
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: INGRIB
INTEGER_M :: IDMOPL

#include "namfa.h"

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

!        1.1 Few to do if LECMWF=.T.

IF (LECMWF) THEN
  NBITPG=24
  NBITCS=24
ELSE

!        1.2 FAVORI gives implicit options of GRIB packing
!                   donne les options implicites du codage GRIB

CALL FAVORI (INGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL)


!     ------------------------------------------------------------------

!*       2. READ NAMELIST
!           -------------

CALL POSNAM(NULNAM,'NAMFA')
READ(NULNAM,NAMFA)
WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMFA'')')
WRITE(UNIT=NULOUT,FMT=&
&     '(''   NBITPG ='',I3,''   NBITCS ='',I3,''   NSTRON ='',I4,&
&       ''   NPULAP ='',I2,/)') NBITPG, NBITCS, NSTRON, NPULAP


!     ------------------------------------------------------------------

!*       3. Control and set up of GRIB packing parameters
!           ---------------------------------------------

CALL FAGIOT ( INGRIB, NBITPG, NBITCS, NSTRON, NPULAP, IDMOPL )

!     ------------------------------------------------------------------

ENDIF ! LECMWF

RETURN
END SUBROUTINE SUFA
