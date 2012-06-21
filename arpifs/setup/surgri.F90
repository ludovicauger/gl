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
!     * INPUT:
!     KULNAM:  LOGICAL UNIT FOR NAMELIST
!     KULOUT:  LOGICAL UNIT FOR OUTPUT
!     KDGL  :  NUMBER OF GAUSSIAN LATITUDES (as NDGLG of YOMDIM)
!     KDGSA :  as NDGSAG of YOMDIM
!     KDGEN :  as NDGENG of YOMDIM

!     * OUTPUT:
!     KLOEN :  as NLOEN of YOMGEM

!        Implicit arguments :
!        --------------------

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
USE YOMDIM   , ONLY : NDGNH
USE YOMRGRI  , ONLY : NRGRI


IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN)  :: KDGEN
INTEGER_M,INTENT(IN)  :: KDGL
INTEGER_M,INTENT(IN)  :: KDGSA
INTEGER_M,INTENT(IN)  :: KULNAM
INTEGER_M,INTENT(IN)  :: KULOUT
! * OUTPUT:
INTEGER_M,INTENT(OUT) :: KLOEN(KDGSA:KDGEN)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILOTOT, J, JGL

#include "namrgri.h"


!     ------------------------------------------------------------------

!*         0. READ NAMELIST
!          ----------------

IF(KDGL >= JPMXGL)THEN
  CALL ABOR1('SURGRI:KDGL >= JPMXGL')
ENDIF

CALL POSNAM(KULNAM,'NAMRGRI')
READ(KULNAM,NAMRGRI)
WRITE(KULOUT,FMT='('' COMMON YOMRGRI'')')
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
DO JGL=1,KDGL
  ILOTOT=ILOTOT+NRGRI(JGL)
ENDDO
WRITE(KULOUT,FMT='('' NUMBER OF POINTS ON REDUCED GRID = '',I6)') ILOTOT
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURGRI
