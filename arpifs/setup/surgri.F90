SUBROUTINE SURGRI(KULNAM,KULOUT,KDGL,KDGSA,KDGEN,KLOEN)

!**** *SURGRI*  - Routine to read or compute NLOEN from Namelist

!     Purpose.
!     --------
!        Reads from namelist NRGRI,which corresponds to NLOEN without
!        extra-rows, this interface is necessary because
!     static dimensioning seems necessary for namelists ; compute also
!     the reduced grid according to the allowed rate of aliasing given
!     in namelist

!**   Interface.
!     ----------

!     *CALL* SURGRI(KULNAM,KULOUT,KDGL,KLOEN)
!        Explicit arguments :
!        --------------------
!     KULNAM:  LOGICAL UNIT FOR NAMELIST
!     KULOUT:  LOGICAL UNIT FOR OUTPUT
!     KDGL  :  NUMBER OF GAUSSIAN LATITUDES
!     KDGSA :  as NDGSA of YOMDIM
!     KDGEN :  as NDGEN of YOMDIM

!     KLOEN :  as NLOEN of YOMGEM

!        Implicit arguments :
!        --------------------
!        COMMON YOMARG

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department DOcumentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-18
!        Modified : 93-04-28 by R. El Khatib (common block for NAMRGRI)
!        Modified by R. El Khatib  :93-05-06 Set-up through command line
!        Modified : 93-06-2  by P. Courtier imposes symmetric grid
!        Modified : 93-02-07 by R. El Khatib (computation of the reduced grid)
!        Modified : 00-10-25 by M.hamrud (remove dead code)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARDIM   , ONLY : JPMXGL
USE YOMDIM   , ONLY : NDGL     ,NDGNH
USE YOMRGRI  , ONLY : NRGRI    ,RALIAS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGEN
INTEGER_M :: KDGL
INTEGER_M :: KDGSA
INTEGER_M :: KULNAM
INTEGER_M :: KULOUT


#include "namrgri.h"
INTEGER_M :: KLOEN(KDGSA:KDGEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFFT, ILOTOT, INMAX, IOMAX, J, JGL, JM, JM1, JM2, JN1, JN2, JO

!     LOCAL REAL SCALARS


!     ------------------------------------------------------------------

!*         0. READ NAMELIST
!          ----------------

IF(KDGL >= JPMXGL)THEN
  CALL ABOR1('SURGRI:KDGL >= JPMXGL')
ENDIF

RALIAS=-4._JPRB
CALL POSNAM(KULNAM,'NAMRGRI')
READ(KULNAM,NAMRGRI)
WRITE(KULOUT,FMT='('' COMMON YOMRGRI'')')
WRITE(KULOUT,FMT='(''   RALIAS = '',F4.0)') RALIAS
!     ------------------------------------------------------------------


!*         3. MODIFY REDUCED GRID ACCORDING TO NAMELIST
!          --------------------------------------------

CALL POSNAM(KULNAM,'NAMRGRI')
READ(KULNAM,NAMRGRI)
DO J=1,(KDGL+1)/2
  KLOEN(J)=NRGRI(J)
ENDDO
DO J=1,KDGL/2
  KLOEN(KDGL+1-J)=NRGRI(J)
ENDDO

IF(KDGSA <= 0)THEN
  KLOEN(0)=KLOEN(1)
  KLOEN(KDGL+1)=KLOEN(KDGL)
ENDIF

DO JGL=1,NDGNH
  WRITE(KULOUT,FMT='(''   NRGRI('',I3,'')='',I3)')JGL,NRGRI(JGL)
ENDDO
ILOTOT=0
DO JGL=1,NDGL
  ILOTOT=ILOTOT+NRGRI(JGL)
ENDDO
WRITE(KULOUT,FMT='('' NUMBER OF POINTS ON REDUCED GRID = '',I6)') ILOTOT
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURGRI
