SUBROUTINE GPNORM2(KFIELDS,KSTAF,PGPBUF)

!**** *GPNORM2*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  DATA STRUCTURES WRITTEN WITH SC2WRG

!     PURPOSE.
!     --------


!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM2(...)*

!        INPUT:

!        KFIELDS   - number of fields to be extracted from wrk file
!        KSTAF     - first field to be extracted
!        PGPBUF    - memory buffer ( used in case of no real IO)


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        L. Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!       Original : 96-07-07  Based on extgpf.F

!     -----------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE



INTEGER_M,INTENT(IN)  :: KFIELDS
INTEGER_M,INTENT(IN)  :: KSTAF
TYPE(gridpoint_buffer),INTENT(IN)  :: PGPBUF


END SUBROUTINE GPNORM2
