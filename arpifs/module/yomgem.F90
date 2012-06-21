MODULE YOMGEM


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------


!*    Number of grid points

!     NGPTOT   : Total number of grid columns on a PE
!     NGPTOT_CAP  : Size of grid points arrays for ALADIN
!     NGPTOTMX : Maximum number of grid columns on any of the PEs
!     NGPTOTG  : Total number of grid columns on the Globe
!     NGPTOTL(NPRGPNS,NPRGPEW)  : Total number of grid columns on on eacch PE

!*    Defining the transformed sphere

!     RMUCEN : MU OF THE POLE OF STRETCHING
!     RLOCEN : LONGITUDE OF THE POLE OF STRETCHING
!     RSTRET : STRETCHING FACTOR
!     NSTTYP : 1 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!                 AT THE NORTHERN POLE OF THE REAL EARTH.
!              2 = THE POLE OF STRETCHING IS ANYWHERE ON THE REAL EARTH
!             AND ON THE EQUATOR OF THE COLLOCATION GRID ON THE MERIDIAN PI.
!                  THE EQUATOR OF THE COLLOCATION GRID IS TANGENT
!             TO A PARALLEL OF THE EARTH.

!     NHTYP  : 0 = regular grid
!            : 1 = number of points proportional to sqrt(1-mu**2)
!            : 2 = number of points read on namelist namrgri

!     RNLGINC: increment to get non-linear grid

!     R4JP    inverse de delta(teta) approche a l'ordre 1
!     RC2P1   RSTRET*RSTRET+1.
!     RC2M1   RSTRET*RSTRET-1.
!     RCOR0   COMPONENT (0,0) OF CORIOLIS
!     RCOR1   COMPONENT (0,1) OF CORIOLIS
!     RCOR2   COMPONENT (1,1) OF CORIOLIS

!     RCOLON(NGPTOT) cosine of longitude on transformed sphere
!     RSILON(NGPTOT)   sine        "             "         "
!     RINDX (NGPTOT) Longitude index
!     RINDY (NGPTOT) Latitude index
!     RATATH(NGPTOT) RA*TAN(THETA) on real sphere
!     RATATX(NGPTOT) Curvature term for LAM (for u eq.)

!     NLOEN(NDGSAG:NDGENG)  : number of active points on a parallel
!     NLOENG(NDGSAG:NDGENG) : global version of NLOEN
!     NMEN(NDGSAG:NDGENG)   : associated cut-off wave number
!     NMENTC(NDGSAG:NDGENG) : same as NMEN but for truncation NTCMAX.
!     NMENG(NDGSAG:NDGENG)   : global version of NMEN
!     NDGLU(0:MAX(NSMAX,NMSMAX)) : number of active points in an hemisphere
!                          for a given wave number m
!     NSTAGP(NGPTOT)     : start position of latitude data for boundary fields
!     NESTAGP(NGPTOT)    : start position of latitude data for boundary fields
!                          in extension zone (ALADIN).
!     NTSTAGP(NGPTOT)    : start position of latitude data for boundary fields
!                          in C+I+E zone (ALADIN).

!*  DEFINING THE VERTICAL COORDINATE


!     VP00  : REFERENCE PRESSURE FOR DEFINING VERTICAL COORDINATE
!     VALH  : (0:NFLEVG)
!     VBH   : (0:NFLEVG)
!     VETAH : (0:NFLEVG) ; VERTICAL COORDINATE = VALH+VBH
!     VETAF : (0:NFLEVG+1) ; VERTICAL COORDINATE ON LAYERS.
!     VCUICO: is used to compute denominators of weights
!             for semi-Lagrangian vertical interpolations
!             applied to full-level variables.
!     VCUICOH:is used to compute denominators of weights 
!             for semi-Lagrangian vertical interpolations
!             applied to half-level variables.
!     VRLEVX: REAL(NRLEVX)
!     NVAUTF: NVAUTF(VRLEVX*eta) is the number of the layer (full level)
!             immediately above "eta", and is bounded by 1 and nflevg-1.
!     NVAUTH: NVAUTH(VRLEVX*eta) is the number of the interlayer (half level)
!             immediately above "eta", and is bounded by 0 and nflevg-1.
!     VAH   : (0:NFLEVG) ;  =VALH*VP00
!     VC    : (NFLEVG)   ;  =VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     VDELB : (NFLEVG)   ;  =VB(J)-VB(J-1)

! WE HAVE THEN FOR THE HALF LEVEL PRESSURE : VAH + VBH*(SURFACE PRESSURE)

! NOTE THAT THE HALF LEVEL VALUE AT K+.5 IS VXXX(K)
! (THE FULL LEVEL VALUES ARE FROM 1 TO NFLEVG)

!*    Defining the transformed sphere


!  REFLKUO:  reference length for KUO-type closure in deep Convection
!  REFLCAPE: reference length for CAPE-type closure in deep Convection

!  REFLKUO, REFLCAPE are ONLY to be used in the SETUP of TEQK and TEQC

!  TEQK : ratio between REFLKUO and the model equivalent mesh size
!  TEQC : ratio between REFLCAPE and the model equivalent mesh size

!  TEQK, TEQC are to be used in the PHYSICS.


REAL_B,ALLOCATABLE:: RCOLON(:)
REAL_B,ALLOCATABLE:: RSILON(:)
REAL_B,ALLOCATABLE:: RINDX(:)
REAL_B,ALLOCATABLE:: RINDY(:)
REAL_B,ALLOCATABLE:: RATATH(:)
REAL_B,ALLOCATABLE:: RATATX(:)

INTEGER_M,ALLOCATABLE:: NLOEN(:)
INTEGER_M,ALLOCATABLE:: NLOENG(:)
INTEGER_M,ALLOCATABLE:: NMEN(:)
INTEGER_M,ALLOCATABLE:: NMENTC(:)
INTEGER_M,ALLOCATABLE:: NMENG(:)
INTEGER_M,ALLOCATABLE:: NDGLU(:)
INTEGER_M,ALLOCATABLE:: NSTAGP(:)
INTEGER_M,ALLOCATABLE:: NESTAGP(:)
INTEGER_M,ALLOCATABLE:: NTSTAGP(:)
INTEGER_M,ALLOCATABLE:: NGPTOTL(:,:)

REAL_B,ALLOCATABLE:: VALH(:)
REAL_B,ALLOCATABLE:: VBH(:)
REAL_B,ALLOCATABLE:: VAF(:)
REAL_B,ALLOCATABLE:: VBF(:)
REAL_B,ALLOCATABLE:: VETAH(:)
REAL_B,ALLOCATABLE:: VAH(:)
REAL_B,ALLOCATABLE:: VC(:)
REAL_B,ALLOCATABLE:: VDELB(:)
REAL_B,ALLOCATABLE:: VDELA(:)
REAL_B,ALLOCATABLE:: VETAF(:)
REAL_B,ALLOCATABLE:: VRDETAH(:)
REAL_B,ALLOCATABLE:: VCUICO(:,:)
REAL_B,ALLOCATABLE:: VCUICOH(:,:)
INTEGER_M,ALLOCATABLE:: NVAUTF(:)
INTEGER_M,ALLOCATABLE:: NVAUTH(:)

INTEGER_M :: NSTTYP
INTEGER_M :: NHTYP
INTEGER_M :: NGPTOT
INTEGER_M :: NGPTOT_CAP
INTEGER_M :: NGPTOTG
INTEGER_M :: NGPTOTMX
INTEGER_M :: NBEEGP
INTEGER_M :: NBNEGP
REAL_B :: RMUCEN
REAL_B :: RLOCEN
REAL_B :: RSTRET
REAL_B :: R4JP
REAL_B :: RC2P1
REAL_B :: RC2M1
REAL_B :: RCOR0
REAL_B :: RCOR1
REAL_B :: RCOR2
REAL_B :: REFLKUO
REAL_B :: REFLCAPE
REAL_B :: TEQK
REAL_B :: TEQC
REAL_B :: VP00
REAL_B :: VRLEVX
REAL_B :: RNLGINC



!     ------------------------------------------------------------------
END MODULE YOMGEM
