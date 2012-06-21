SUBROUTINE ERLBC(KFILE)

!**** *ERLBC* - Read LBC
!     Purpose :  read lateral boundary data and write them to the
!     -------    compacted file within a time-step (level CNT4)


!** Interface :
!   ----------
!              *CALL* *ERLBC
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ELSIRF   : Read  data from Aladin files
!            ELSWA3   : Write lateral boundary compacted file
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-14
!        Modified : 95-06-08  F90-LD
!        Modified : 96-05-22  V.I. & L.D. clean coupling
!        R. El Khatib : 99-04-07 ELSRWBUF => ELSWA3
!        Modified : 03-05-07  R. Brozkova, upper air data
!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D ,&
            &         NGPBLKS  ,NPROMA    
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC
USE YOMGPUAB , ONLY : GPUABUF
USE YOMGEM   , ONLY : NGPTOT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     LOCAL REAL ARRAYS

!	LOCAL INTEGER SCALARS
INTEGER_M :: IST, IEND, IPCT, JKGLO, IBL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST

INTERFACE
END INTERFACE

!----------------------------------------------------------------------
!*    1.a  Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------
ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))
ALLOCATE(SPA2BC(NSPEC2,NS2D))
ALLOCATE(SPA1BC(NFLEVG,2))

!----------------------------------------------------------------------
!*    2.a Save the content of SPA3, SPA2, SPA1:
!    -----------------------------------------------------

SPA3BC = SPA3
SPA2BC = SPA2
SPA1BC = SPA1

!----------------------------------------------------------------------
!*    3. Read and write boundary file
!    --------------------------------

LLFIRST=.FALSE.

CALL ELSIRF(KFILE,LLFIRST)

CALL ELSWA3

!----------------------------------------------------------------------
!*    4.a Restore common SPA3, SPA2, SPA1
!    -----------------------------------

SPA3 = SPA3BC
SPA2 = SPA2BC
SPA1 = SPA1BC

DEALLOCATE(SPA3BC)
DEALLOCATE(SPA2BC)
DEALLOCATE(SPA1BC)

!
RETURN
END SUBROUTINE ERLBC
