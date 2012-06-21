MODULE YOMAUX

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

INTEGER(KIND=JPIM) :: MSLB1VDAUX9
INTEGER(KIND=JPIM) :: MSLBUF2AUX
INTEGER(KIND=JPIM) :: MSLB2VDAUX1
INTEGER(KIND=JPIM) :: MFLDSGT1AUX

!REAL_B, ALLOCATABLE :: GPPAUX(:,:,:)

INTEGER(KIND=JPIM) :: MSVDAUXT1
INTEGER(KIND=JPIM) :: MFLDSGT0AUX
INTEGER(KIND=JPIM) :: MSVDAUXT0
INTEGER(KIND=JPIM) :: MSVDAUXT0L
INTEGER(KIND=JPIM) :: MSVDAUXT0M

! -   Spectral arrays
!     ---------------
! SPVDAUX   - auxiliary variable for vert.div. in NH

REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA3AUX(:,:,:)
REAL(KIND=JPRB),POINTER:: SPVDAUX(:,:)

! -   Dimensioning
!     ------------

! NFLDSLB2AUX  - number of fields in buffer SLB2AUX

!  === Auxiliary variable for vert.div. in NH ===
! LVDAUX   - .TRUE. if aux.variable for vert.div.used in NH (NVDVAR==4)
! NFVDAUX  - number of auxiliary GP fields for vert.div. in NH
!            NFVDAUX = 1 if NVDVAR = 4, and NFVDAUX = 0 otherwise
! NSVDAUX  - number of auxiliary SP fields for vert.div.in NH 
!           (NSVDAUX=NFVDAUX)

INTEGER(KIND=JPIM) :: NFLDSLB2AUX
INTEGER(KIND=JPIM) :: NFVDAUX
INTEGER(KIND=JPIM) :: NSVDAUX

LOGICAL :: LVDAUX

END MODULE YOMAUX
