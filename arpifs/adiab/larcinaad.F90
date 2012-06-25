SUBROUTINE LARCINAAD(KASLB1,KPROMA,KSTGLO,&
 & KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
 & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,KSTABUF,LDSLHD,LDSLHDQUAD,&
 & KWISA,KROT,KVSEPC,KVSEPL,LDPLANE,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PSLD1,PSLD2,PSLD3,PSLDW,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,PKAPPA,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,PKAPPA5,&
 & KL0,PDLO5,PDLAT5,PDVER5,&
 & PDLO,PCLO,PCLOSLD,PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
 & KDIM,KFLDSLB1,PSLBUF1,&
 & PURL0,PVRL0,PWRL0,&
 & PURL05,PVRL05,PWRL05,&
 & PLON,PLAT,PO,PQ,&
 & PUF0,PVF0,PWF0,&
 & PLON5,PLAT5,PO5,PQ5,&
 & KLOCK,LDOCK_UP,CDLOCK)  

!**** *LARCINAAD - semi-LAgrangian scheme:   (adjoint version - Part A)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - interpolations.

!       First part of from 'old' LARCINAD


!**   Interface.
!     ----------
!        *CALL* *LARCINAAD(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTGLO  - global offset into nproma buffer.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          KWISA   - switch :
!                    KWISA=1: interpolations for wind to find trajectory.
!                    KWISA=3: origin point interp. (In this case we only
!                    do the adjoints of LASCAW and LARCHE, not of the
!                    interpolations themselves, which are done in LARCINBAD.)
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          KVSEPC  - vertical separation for use in update loop (cubic).
!          KVSEPL  - vertical separation for use in update loop (linear).
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PSLD1   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD2   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD3   - auxiliary quantity for SLHD interpolation in latitude
!          PSLDW   - weights for SLHD Laplacian smoother in latitude
!          PCOLON  - cosine of the g.p. longitude on the computational sphere.
!          PSILON  - sine of the g.p. longitude on the computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
! ----------------------------------------------------------------------------
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ----------------------------------------------------------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PKAPPA5 - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
! ----------------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - REAL(KRLEVX).
!          KDIM    - Number of independent updates
!          KFLDSLB1- second dimension of SLBUF1
! ----------------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PCLOSLD - weights for horizontal cubic interpolations in
!                    longitude, SLHD case (latitude rows 1, 2)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights for horizontal cubic interpolations
!                    in latitude
!          PCLASLD - weights for horizontal cubic interpolations
!                    in latitude, SLHD case
!          PDVER   - distances for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
! ---------------------------- trajectory variables --------------------------
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
! ---------------------------- trajectory variables --------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - "etadot"-component of the wind.
! ----------------------------------------------------------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PWRL05  - "etadot"-component of the wind.
! ----------------------------------------------------------------------------
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind for SL trajectory research.
!          PVF0    - Interpolated V-wind for SL trajectory research.
!          PWF0    - Interpolated "etadot"-wind for SL trajectory research.
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESAD, [ELARMESAD] and LAPINEAAD
!        Calls LARCHE,LASCAW,LAITLI_INIT,LAIDDI_INIT,LAITRI_INIT,
!              LAITLITLAD,LASCAWAD,LARCHEAD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications. (list for LARCINAD)
!     --------------
!      Original: 99/10/07
!      Modified 00-02-04 by C. Temperton: ZINC array transposed
!      Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                         when NVLAG=3.
!      Modified 00-02-09 by C. Temperton: longer vectors in update loop.
!      Modified 00-02-17 by C. Temperton: more optimization....
!      Modified 00-03-01 by C. Temperton: precompute functions for
!                                         cubic interpolation.
!      Modified 00-06-15 by C. Temperton: make vectorization safe.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 01-02-27 by C. Temperton: LVECADIN option.
!      Modified 02-07-09 by C. Temperton: added check on IVSEP
!      Modified 03-04-14 by D. Salmond FIX for event logic
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 05-07-09 by C. Temperton: streamlining.
!        D.Salmond     08-Feb-2005 New version LARCINAAD
!      Modified 08-Jan-2007 by F. Vana
!                           - LDPLANE=.T. (skipping adjoint in E-zone)
!                           - NEC-SX optimization
!      Modified 17-Jul-2007 by F. Vana: cleaning + further vect. optimization
!        G.Mozdzynski  21-Feb-2008 Use of locks made dynamic for performance
!      Modified 14-Aug-2008 by F. Vana: Weights driven interpolation, removing
!                             useless KDEP, NEC optim. (following LARCINBAD)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMCST    ,ONLY : RPI
USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,RPARSL1  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSLREP, ONLY : LSLADREP, MASK_SLTOT, NADCORE, LSLCORE, LVECADIN
USE YOMVAR  , ONLY : NSIM4D
USE YOMLUN  , ONLY : NULERR, NULOUT
USE YOMCT0  , ONLY : NPROC
USE YOMMASK , ONLY : MASK_SL1, LSLONDEM
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE OML_MOD  

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPC
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPL
LOGICAL           ,INTENT(IN)    :: LDPLANE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD3(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLDW(3,3,KGLN:KGLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAPPA(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(KPROMA,KFLEV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1*KFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:)
LOGICAL           ,INTENT(IN)    :: LDOCK_UP 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISIGN(KFLDSLB1)

INTEGER(KIND=JPIM) :: IHOR, ISEP, &
 & IWIS, JLEV, &
 & JROF, INCA, JINC, JFLD, JGFL,&
 & ILEVELS,ISTART,ISTOP,IOFF, JSTAR, ILOCK

REAL(KIND=JPRB),ALLOCATABLE    :: ZINC(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: INC(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN8 (:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN12(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN32(:,:,:,:)

INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP8 (:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP12(:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP32(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZDEPI, ZPIS2

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitli_init.intfb.h"
#include "laitlitlad.intfb.h"
#include "elarchead.intfb.h"
#include "elascawad.intfb.h"
#include "larchead.intfb.h"
#include "lascawad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINAAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINAAD') CALL ABOR1('LARCINAAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (KWISA == 1) THEN
  IF (LVECADIN) THEN
    ALLOCATE(ZINC(KDIM*KFLEV+1,KPROMA))
    ALLOCATE(INC(KDIM*KFLEV+1,KPROMA))
  ELSE
    ALLOCATE(ZINC(KDIM,1))
    ALLOCATE(INC(KDIM,1))
  ENDIF
ENDIF

ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI

IHOR=0    !!! for revised application of LAIDDITLAD

DO JFLD=1,KFLDSLB1
  IF(     RPARSL1(JFLD) ==  1.0_JPRB )THEN
    ISIGN(JFLD)=1
  ELSEIF( RPARSL1(JFLD) == -1.0_JPRB )THEN
    ISIGN(JFLD)=2
  ELSE
    CALL ABOR1("LARCINAAD: RPARSL1 invalid sign")
  ENDIF
ENDDO

!     * Input variable IWIS for LASCAW.
!     * Computation of ISEP
IF (KWISA == 1) THEN
  ! * trajectory research.
  IWIS=101
  ISEP=KVSEPL
ELSEIF (KWISA == 3) THEN
  ! * origin point interpolations.
  IWIS=103
  ISEP=KVSEPC
ELSE
  IWIS=-999
  CALL ABOR1('LARCINAAD: WRONG VALUE FOR IWIS')
ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------

IF (KWISA == 1) THEN

  IF( LSLADREP )THEN
    ALLOCATE(ZSIGN8 (KPROMA,8 ,KFLEV,2))
    ALLOCATE(IMAP8  (KPROMA,8 ,KFLEV))
    CALL LAITLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KL0(1,1,0),IMAP8,ZSIGN8)
  ELSE
    ALLOCATE(ZSIGN8 (1,1,1,2))
    ALLOCATE(IMAP8  (1,1,1))
    ALLOCATE(ZSIGN12(1,1,1,2))
    ALLOCATE(IMAP12 (1,1,1))
    ALLOCATE(ZSIGN32(1,1,1,2))
    ALLOCATE(IMAP32 (1,1,1))
  ENDIF

  ! ZERO COEFF ARRAYS:
  !CDIR COLLAPSE
  PDLAT(:,:)=0.0_JPRB
  !CDIR COLLAPSE
  PCLA(:,:,:)=0.0_JPRB
  !CDIR COLLAPSE
  PDLO(:,:,:)=0.0_JPRB
  !CDIR COLLAPSE
  PCLO(:,:,:,:)=0.0_JPRB
  !CDIR COLLAPSE
  PDVER(:,:)=0.0_JPRB
  !CDIR COLLAPSE
  PVINTW(:,:,:)=0.0_JPRB

  IF (LDSLHD) THEN
    !CDIR COLLAPSE
    PCLASLD(:,:,:)=0.0_JPRB
    !CDIR COLLAPSE
    PCLOSLD(:,:,:,:)=0.0_JPRB
    !CDIR COLLAPSE
    PVINTWSLD(:,:,:)=0.0_JPRB
  ENDIF

  !* Trilinear interpolations.

  INCA=1
  ILOCK=0

  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1UR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1UR0)),&
   & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PURL0,PURL05,PUF0)  
  INCA=INCA+8
  IF (OML_OMP().AND..NOT.LVECADIN.AND.LDOCK_UP) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1VR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1VR0)),&
   & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PVRL0,PVRL05,PVF0)  
  INCA=INCA+8
  IF (OML_OMP().AND..NOT.LVECADIN.AND.LDOCK_UP) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1WR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1WR0)),&
   & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PWRL0,PWRL05,PWF0)  
  INCA=INCA+8
  IF (OML_OMP().AND..NOT.LVECADIN.AND.LDOCK_UP) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  IF( ILOCK > SIZE(KLOCK) )THEN
    WRITE(NULOUT,'("LARCINAAD: ILOCK > SIZE(KLOCK), ILOCK=",I2," SIZE(KLOCK)=",I2)')&
     & ILOCK,SIZE(KLOCK)
    CALL ABOR1('LARCINAAD: PLEASE INCREASE JP_LOCKS IN CALL_SL_AD')
  ENDIF


  IF (LVECADIN) THEN

    IF (OML_OMP()) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(1))  

    ! Finally, do all the updates together (if in vector mode):

    !!! NOTE: On no account should the following loop ordering be changed!
    !!! (loop on JINC must be innermost for vectorization;
    !!! the chopping is done to guarantee safety of the vectorization;
    !!! outer loop must be on JROF for reproducibility)

    !!! NOTE2 (for LAM): The contribution of the points outside
    !!! C+I domain is always zero. Hence the computation of ZINC
    !!! and INC is skipped there as we don't care those points.
    !!! However this can be a source of problem for some platforms
    !!! or strict options as it is realized by setting the INC=0
    !!! (which is out of the SL buffer bounds) there.


    INCA=INCA-1

    IF(KDIM  /=  INCA) THEN
      WRITE(NULERR,*) "KDIM,INCA=",KDIM,INCA
      DO JGFL=1,YGFL%NUMFLDS
        WRITE(NULERR,*) "JGFL,YGFLC=",JGFL,YGFLC(JGFL)%LADV
      ENDDO
      CALL ABOR1('LARCINAAD: KDIM /= INCA')
    ENDIF
  
    DO JROF=KSTART,KPROF
      ISTOP=0
      DO JLEV=1,ISEP
        ILEVELS=(KFLEV-JLEV)/ISEP + 1
        ISTART=ISTOP+1
        ISTOP=ISTART+ILEVELS*INCA-1
#if defined(VPP)
!OCL NOVREC
#elif defined(NECSX)
!CDIR VWORK=STACK
!CDIR VWORKSZ=4M
!CDIR UNROLL=4
!CDIR NODEP
!CDIR GTHREORDER
!CDIR VOVERTAKE(PSLBUF1)
#endif
        DO JINC=ISTART,ISTOP
          PSLBUF1(INC(JINC,JROF))=PSLBUF1(INC(JINC,JROF)) &
           & +ZINC(JINC,JROF)  
        ENDDO
      ENDDO
    ENDDO

    IF (OML_OMP() .AND. LDOCK_UP) CALL OML_INCR_EVENT(KPROF,KLOCK(1))

  ENDIF

  IF( .NOT.LSLADREP .AND. NSIM4D == 0 .AND. LSLONDEM .AND. NPROC > 1)THEN
  
    DO JLEV=1,KFLEV
!OCL NOVREC
      DO JROF=KSTART,KPROF
        IOFF=MOD(KL0(JROF,JLEV,1),KASLB1)+1
        MASK_SL1(IOFF)=1
        IOFF=MOD(KL0(JROF,JLEV,1)+1,KASLB1)+1
        MASK_SL1(IOFF)=1
        IOFF=MOD(KL0(JROF,JLEV,2),KASLB1)+1
        MASK_SL1(IOFF)=1
        IOFF=MOD(KL0(JROF,JLEV,2)+1,KASLB1)+1
        MASK_SL1(IOFF)=1
      ENDDO
    ENDDO

  ENDIF

  IF( LSLADREP .AND. NSIM4D == 0 .AND. NPROC > 1  )THEN
    DO JLEV=1,KFLEV
      DO JSTAR=1,8
!OCL NOVREC
        DO JROF=KSTART,KPROF
          IOFF=MOD(IMAP8(JROF,JSTAR,JLEV)-1,KASLB1)+1
          IF( LSLCORE(IOFF) )THEN
            ! NSLCORE POINT HAS BEEN UPDATED
            MASK_SLTOT(NADCORE(KSTGLO+JROF-1))=1
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

IF (LDPLANE) THEN

  CALL ELASCAWAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
   & KDLUN,KDLUX,KDGUN,KDGUX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,&
   & LDSLHD,LDSLHDQUAD,&
   & PCOSCO,PSINCO,PLEV,PKAPPA,PCOSCO5,PSINCO5,PLEV5,PKAPPA5,&
   & PVETAF,PVETAH,KVAUTF,PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
   & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,PDVER,PVINTW,PVINTWSLD,&
   & 'ELASCAWAD')

  IF (KROT == 1) THEN
    CALL ELARCHEAD(KPROMA,KSTART,KPROF,KFLEV,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PO,PQ,PLON,PLAT,&
     & PCOSCO5,PSINCO5,PLON5,PLAT5)
  ENDIF

ELSE

  CALL LASCAWAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,&
   & LDSLHD,LDSLHDQUAD,&
   & P4JP,ZPIS2,PLSDEPI,PLATI,&
   & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW,&
   & PLON,PLAT,PLEV,PKAPPA,PLON5,PLAT5,PLEV5,PKAPPA5,&
   & PVETAF,PVETAH,KVAUTF,PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,&
   & PDLAT,PCLA,PCLASLD,PDLO,PCLO,PCLOSLD,PDVER,PVINTW,PVINTWSLD)

  CALL LARCHEAD(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,RPI,ZDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
   & KROT,PLON,PLAT,PO,PQ)

ENDIF

IF (ALLOCATED(ZINC)) DEALLOCATE(ZINC)
IF (ALLOCATED(INC)) DEALLOCATE(INC)

IF(ALLOCATED(ZSIGN8 )) DEALLOCATE(ZSIGN8 )
IF(ALLOCATED(ZSIGN12)) DEALLOCATE(ZSIGN12)
IF(ALLOCATED(ZSIGN32)) DEALLOCATE(ZSIGN32)
IF(ALLOCATED(IMAP8  )) DEALLOCATE(IMAP8  )
IF(ALLOCATED(IMAP12 )) DEALLOCATE(IMAP12 )
IF(ALLOCATED(IMAP32 )) DEALLOCATE(IMAP32 )

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINAAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINAAD
