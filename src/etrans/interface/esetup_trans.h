SUBROUTINE ESETUP_TRANS(KMSMAX,KSMAX,KDGL,KDGUX,KLOEN,&
&                       LDLINEAR_GRID,LDSPLIT,&
&                       KAPSETS,KTMAX,KRESOL,PEXWN,PEYWN,PTCDIS,LDGRIDONLY)

!**** *ESETUP_TRANS* - Setup transform package for specific resolution

!     Purpose.
!     --------
!     To setup for making spectral transforms. Each call to this routine
!     creates a new resolution up to a maximum of NMAX_RESOL set up in
!     SETUP_TRANS0. You need to call SETUP_TRANS0 before this routine can
!     be called.

!**   Interface.
!     ----------
!     CALL ESETUP_TRANS(...)

!     Explicit arguments : KLOEN,LDSPLIT,KAPSETS are optional arguments
!     -------------------- 
!     KSMAX - spectral truncation required
!     KDGL  - number of Gaussian latitudes
!     KLOEN(:) - number of points on each x-row in C+I area if LNOEXTZ
!                 or in C+I+E area otherwise
!     LDSPLIT - true if split latitudes in grid-point space [false]
!     KAPSETS - Number of apple sets in the distribution [0]
!     KTMAX - truncation order for tendencies?
!     LDGRIDONLY - true if only grid space is required

!     KSMAX,KDGL,KTMAX and KLOEN are GLOBAL variables desribing the resolution
!     in spectral and grid-point space

!     LDSPLIT and KAPSETS describe the distribution among processors of
!     grid-point data and has no relevance if you are using a single processor
 
!     Method.
!     -------

!     Externals.  ESET_RESOL   - set resolution
!     ----------  ESETUP_DIMS  - setup distribution independent dimensions
!                 SUEMP_TRANS_PRELEG - first part of setup of distr. environment
!                 SULEG - Compute Legandre polonomial and Gaussian 
!                         Latitudes and Weights
!                 ESETUP_GEOM - Compute arrays related to grid-point geometry
!                 SUEMP_TRANS - Second part of setup of distributed environment
!                 SUEFFT - setup for FFT

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-03-03
!        02-04-11 A. Bogatchev : Passing of TCDIS
!        15-11-07 A.Nmiri      : Phasing with TFL 32R3

!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

! Dummy arguments

INTEGER(KIND=JPIM) ,INTENT(IN) :: KSMAX,KDGL
INTEGER(KIND=JPIM) ,INTENT(IN) :: KMSMAX, KDGUX

REAL(KIND=JPRB)    ,OPTIONAL,INTENT(IN) :: PEXWN, PEYWN
REAL(KIND=JPRB)    ,OPTIONAL,INTENT(IN) :: PTCDIS
LOGICAL   ,OPTIONAL,INTENT(IN) :: LDSPLIT
LOGICAL   ,OPTIONAL,INTENT(IN) :: LDLINEAR_GRID
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(IN) :: KAPSETS
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(OUT):: KRESOL
INTEGER(KIND=JPIM) ,OPTIONAL,INTENT(IN) :: KTMAX
INTEGER(KIND=JPIM) ,INTENT(IN) :: KLOEN(:)
LOGICAL   ,OPTIONAL,INTENT(IN):: LDGRIDONLY

END SUBROUTINE ESETUP_TRANS
