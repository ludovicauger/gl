SUBROUTINE ESPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NMSMAX    ,NSEFRE   ,NSPEC2G
USE YOMMPG   , ONLY : NDIM0G

#ifdef DOC

!**** *ESPAREORD*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.

!**   Interface.
!     ----------
!        *CALL* *ESPAREORD

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        KFLEV            : Number of fields
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!        R. El Khatib : 98-02-13 : direct and reverse order ; DM aspect.
!        R. El Khatib : 01-03-15 : remove shared memory code
!        K. YESSAD: 2003-02-20 : optimisations.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
LOGICAL, INTENT(IN) :: LD_FILE_TO_MODEL
INTEGER_M, INTENT(IN) :: KFLEV
REAL_B, INTENT(INOUT) :: PSPFILE(KFLEV,NSEFRE),PSPBUF(KFLEV,NSPEC2G)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: INSNAX(0:NMSMAX),INSMAX(0:NSMAX)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: II, ISP, JLEV, JM, JN

!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

CALL ELLIPS(NSMAX,NMSMAX,INSNAX,INSMAX)
DO JLEV=1,KFLEV
  II=0
  DO JN=0,NSMAX
    IF (LD_FILE_TO_MODEL) THEN
      DO JM=0,INSMAX(JN)
        ISP=NDIM0G(JM)+4*JN
        II=II+4
        PSPBUF(JLEV,ISP:ISP+3)=PSPFILE(JLEV,II-3:II)
      ENDDO
    ELSE
      DO JM=0,INSMAX(JN)
        ISP=NDIM0G(JM)+4*JN
        II=II+4
        PSPFILE(JLEV,II-3:II)=PSPBUF(JLEV,ISP:ISP+3)
      ENDDO
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPAREORD
