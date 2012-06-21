MODULE YOMAUX


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! -   Grid point arrays 
!     -----------------
!  === Pointers for auxiliary fields in SLB1 ===
! MSLB1VDAUX9  - pointer for auxiliary d variable (NH)
!                to be interpolated at O.
!  === Auxiliary buffer SLB2AUX ===
! MSLBUF2AUX   - whole SLB2AUX-pointer.
! MSLB2VDAUX1  - SLB2-pointer for auxiliary d variable (NH).
!  === OpenMP distributed variables (per MPI process)
! GPPAUX       - Grid point array for aux.variables in scan2mdm
! -> useless - all data transfered into GMV/GMVT1 structure
!  === Auxiliary local arrays under gp_model
! MFLDSGT1AUX  - number of fields in ZGT1AUX
! MSVDAUXT1    - pointer to d3 at time "t+dt" in ZGT1AUX
! MFLDSGT0AUX  - number of fields in ZGPINAUX
! MSVDAUXT0    - pointer to d3 at time "t" in ZGPINAUX
! MSVDAUXT0L   - pointer to zonal der. of d3 at time "t" in ZGPINAUX
! MSVDAUXT0M   - pointer to merid.der. of d3 at time "t" in ZGPINAUX

INTEGER_M :: MSLB1VDAUX9
INTEGER_M :: MSLBUF2AUX
INTEGER_M :: MSLB2VDAUX1
INTEGER_M :: MFLDSGT1AUX

!REAL_B, ALLOCATABLE :: GPPAUX(:,:,:)

INTEGER_M :: MSVDAUXT1
INTEGER_M :: MFLDSGT0AUX
INTEGER_M :: MSVDAUXT0
INTEGER_M :: MSVDAUXT0L
INTEGER_M :: MSVDAUXT0M


! -   Spectral arrays
!     ---------------
! SPVDAUX   - auxiliary variable for vert.div. in NH

REAL_B,ALLOCATABLE,TARGET :: SPA3AUX(:,:,:)
REAL_B,POINTER:: SPVDAUX(:,:)

! -   Dimensioning
!     ------------
!
! NFLDSLB2AUX  - number of fields in buffer SLB2AUX
!
!  === Auxiliary variable for vert.div. in NH ===
! LVDAUX   - .TRUE. if aux.variable for vert.div.used in NH (NVDVAR==4)
! NFVDAUX  - number of auxiliary GP fields for vert.div. in NH
!            NFVDAUX = 1 if NVDVAR = 4, and NFVDAUX = 0 otherwise
! NSVDAUX  - number of auxiliary SP fields for vert.div.in NH 
!           (NSVDAUX=NFVDAUX)

INTEGER_M :: NFLDSLB2AUX
INTEGER_M :: NFVDAUX
INTEGER_M :: NSVDAUX

LOGICAL LVDAUX

END MODULE YOMAUX
