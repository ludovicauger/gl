SUBROUTINE SUATLAS_MESH(YDGEOMETRY)

!**** *SUATLAS_MESH*  - SETUP ATLAS MESH ETC.

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUATLAS_MESH*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Mats Hamrud AND Willem Deconinck  *ECMWF*
!      ORIGINAL : Nov 2015

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM,JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RA
#ifdef WITH_ATLAS
USE YOM_ATLAS_IFS , ONLY : LATLAS_MESH
USE ATLAS_MODULE  , ONLY : ATLAS_GRIDDISTRIBUTION, ATLAS_MESHGENERATOR, &
                         & ATLAS_CONFIG, ATLAS_GRIDDISTRIBUTION, ATLAS_GRID_REDUCEDGAUSSIAN, &
                         & ATLAS_MESHGENERATOR,  ATLAS_CONFIG, ATLAS_FVM_METHOD, ATLAS_NABLA
#endif
USE YOMLUN   , ONLY : NULNAM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY

#ifdef WITH_ATLAS
! Objects that are temporary during initialisation
TYPE(ATLAS_GRIDDISTRIBUTION) :: DISTRIBUTION
TYPE(ATLAS_MESHGENERATOR)    :: MESHGENERATOR
TYPE(ATLAS_CONFIG)           :: CONFIG
INTEGER :: HALO_SIZE = 1
INTEGER :: JJ

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST/NAM_ATLAS_IFS/LATLAS_MESH

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUATLAS_MESH',0,ZHOOK_HANDLE)
CALL POSNAM(NULNAM,'NAM_ATLAS_IFS')
READ(NULNAM,NAM_ATLAS_IFS)

IF(.NOT.LATLAS_MESH)THEN
  IF (LHOOK) CALL DR_HOOK('SUATLAS_MESH',1,ZHOOK_HANDLE)
  RETURN
ENDIF
  
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDATLAS=>YDGEOMETRY%YRATLAS)
ASSOCIATE(NLOENG=>YDGEM%NLOENG, NGLOBALPROC=>YDMP%NGLOBALPROC, NDGLG=>YDDIM%NDGLG)

!     ------------------------------------------------------------------

! Create a new Reduced Gaussian Grid based on the Gaussian N and the nloen array
YDATLAS%GRID = ATLAS_GRID_REDUCEDGAUSSIAN( NDGLG/2, NLOENG(1:NDGLG/2) )

! Grid distribution: Impose grid distribution from IFS, and partition numbering starts at 1
DISTRIBUTION = ATLAS_GRIDDISTRIBUTION( NGLOBALPROC, PART0=1 )

! Generate mesh with given grid and distribution
CONFIG = ATLAS_CONFIG()
call CONFIG%SET('triangulate',.FALSE.)
call CONFIG%SET('angle',0)
MESHGENERATOR = ATLAS_MESHGENERATOR("Structured",CONFIG)
YDATLAS%MESH  = MESHGENERATOR%GENERATE(YDATLAS%GRID,DISTRIBUTION)
CALL DISTRIBUTION%FINAL()
CALL MESHGENERATOR%FINAL()
CALL CONFIG%FINAL()

! Generate function-space, with a given halo_size
CONFIG = ATLAS_CONFIG()
CALL CONFIG%SET('halo',HALO_SIZE)
CALL CONFIG%SET('radius',RA)
YDATLAS%FVM = ATLAS_FVM_METHOD(YDATLAS%MESH,CONFIG)
CALL CONFIG%FINAL()

! Setup nabla operator
YDATLAS%NABLA = ATLAS_NABLA(YDATLAS%FVM)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUATLAS_MESH',1,ZHOOK_HANDLE)
#endif

END SUBROUTINE SUATLAS_MESH
