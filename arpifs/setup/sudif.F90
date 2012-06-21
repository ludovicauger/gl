SUBROUTINE SUDIF


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,&
            &NRETGP   ,NNORM    ,LEQUAL   ,LWIND
USE YOMCT0B  , ONLY : LECMWF

#ifdef doc

!**** *SUDIF*   - Routine to initialize fields names

!     Purpose.
!     --------
!           Initialize common yomdif
!**   Interface.
!     ----------
!        *CALL* *SUDIF

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMDIF
!        COMMON YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-11-13
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified : 93-01-12 : logical LEQUAL (Ryad El Khatib)
!        Modified : 94-03-22 : Condensation Fluxes (E.BAZILE)
!        Modified : 94-02-11 : Surface Fluxes (E.Bazile)
!        Modified : 93-08-18 : partial cloudiness and pbl temerature extrema
!        Modified : 94-06-06 : Cleaning (other cumulated fluxes on the surface)(
!        Modified : 94-10-07 : EB and DG (instantaneous surface fluxes)
!        Modified : 99-02-12 : E. Bazile (Flux de gel).
!        Modified : 99-04-19 : J.M. Piriou: Moon radiation.
!        Modified: 00-03 by R. El Khatib - Indexes of convection & Top of PBL calculation
!        Modified : 00-03 by R. El Khatib -remove fluxes aspects
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ

#include "namdif.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values


DO JJ=1,JPMAXFI
  CFIELD(JJ)='                '
  CXREF (JJ) = 'S'
  NNIVO (JJ)=-1
ENDDO
LEQUAL=.FALSE.
LWIND=.TRUE.
NNORM=1
NRETGP=1

!        1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
ELSE
ENDIF


!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NAMDIF')
READ(NULNAM,NAMDIF)
!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=NULOUT,FMT='('' COMMON YOMDIF '')')
WRITE(UNIT=NULOUT,FMT='('' LEQUAL = '',L2)') LEQUAL
WRITE(NULOUT,*) 'LWIND=',LWIND,' NNORM=',NNORM

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUDIF
