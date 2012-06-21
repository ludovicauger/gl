      MODULE YEMDIM

      USE PERDIM

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays (YEMDIM)

!   NS3DFD :   maximum number of 3D fields to be direct transformed
!                                 meridionally
!   NS2DFD :   number of 2D fields to be direct  transformed meridionally
!   NS3DFI :   number of 3D fields to be inverse transformed meridionally
!   NS2DFI :   number of 2D fields to be inverse transformed meridionally
!   NS3DYX :   number of 3D fields to transfered to the grid-point fields
!   NS2DYX :   number of 2D fields to transfered to the grid-point fields
!   NFTM   :   the third dimension of the temporary working arrays for
!               the meridional FFT-s
!   NDGLSUR:   number of rows of latitudes with overdimensioning
!   NSECPLG:   dimension for the Laplace operator
!   NSECPL :   dimension for the Laplace operator (for one PE)

!   NEDOM   : key: options for file ALADIN :
!                        -1 --- Gridpoint file
!                         1 --- Spectral file (Aladin standard)

!*    Width of coupling/relaxation belts

!   NBZONG :   the half-difference between the size of inner and outer
!              zone in y direction
!   NBZONL :   the half-difference between the size of inner and outer
!              zone in y direction

!*    Number of the lateral boundary variables

!   NG2D3   : number of 2D lateral boundary variables
!   NG3D3   : number of 3D lateral boundary variables

!   NGALFU  : maximum number of fundamental coupled variables
!   NGALEF  : number of different coupling function alpha

!*   Logical for coupling and biperiodicisation
!    LECOBI : logical for coupling and biperiodicisation
!             It is true if NBZONL ne 0 or NBZONG ne 0
!             or NDLUX ne NDLON or NDGUX ne NDGL

      INTEGER NS3DFD 
      INTEGER NS2DFD 
      INTEGER NS3DFI 
      INTEGER NS2DFI 
      INTEGER NS3DYX 
      INTEGER NS2DYX 
      INTEGER NFTM 
      INTEGER NDGLSUR 
      INTEGER NSECPL 
      INTEGER NSECPLG 
      INTEGER NBZONG 
      INTEGER NBZONL 
      INTEGER NG3D3 
      INTEGER NG2D3 
      INTEGER NGALFU 
      INTEGER NGALEF 
      INTEGER NEDOM 
      LOGICAL LECOBI 

      INTEGER NAS1B(0:JPN1SP) 
      INTEGER NAS1E(0:JPN1SP) 

!     ------------------------------------------------------------------
      END MODULE YEMDIM
