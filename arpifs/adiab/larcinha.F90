SUBROUTINE LARCINHA( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KHVI,KSTABUF,&
 & KTIP,KROT,LDPLANE,&
 & PCOSCOH,PSINCOH,PLEVH,&
 & PVETAF,PVETAH,KRLEVX,KVAUTH,PVCUICOH,PVRLEVX,&
 ! --- OUTPUT --------------------------------------------------------
 & KL0H,PDLOH,&
 & PDLATH,PCLAH,PDVERH,PVINTWH,PVINTDSH,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LARCINHA  -  semi-LAgrangian scheme:(Trajectory)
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
!       - optionally, interpolates "(a/rs)*wind" field for next iteration 
!         of the algorithm to find the medium/departure point.

!       Version of LARCINA used for interlayer quantities.

!**   Interface.
!     ----------
!        *CALL* *LARCINHA(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KTIP    - 1: interpolation grid for wind used in the traj research.
!                    2: interpolation grid for origin point (RHS of eqns).
!                    3: interpolation grid for origin point, U and V only
!                       (used in adjoint of semi-Lagrangian scheme). 
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          PCOSCOH - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCOH - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PLEVH   - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KRLEVX  - Dimension of KVAUTH
!          KVAUTH  - Help table for vertical box search: gives the number
!                    of the interlayer immediately above eta.
!          PVCUICOH- Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).

!        OUTPUT:
!          KL0H     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDLOH   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLATH  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLAH   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVERH  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTWH - Vertical cubic interpolation weights.
!          PVINTDSH- Vertical distances for 4-p. spline interpolation.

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

!        Called by LAIDEPH.
!        Calls ELASCAWH.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, mirrors the LAIDEP -> ELASCAW calling sequence.
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : AUGUST 2002.
!        Modifications:
!        Modified 03-05-01 by A. Bogatchev: add arg in call elascaw
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana  2004-Nov: new argument PVINTDSH
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCOH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCOH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEVH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTH(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICOH(4,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0H(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLOH(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLATH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLAH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVERH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTDSH(KPROMA,0:KFLEV,2:4) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IUSELESS1(KGLN:KGLX)
INTEGER(KIND=JPIM) :: ILEVH(KPROMA,0:KFLEV)
INTEGER(KIND=JPIM) :: ILH0H(KPROMA,0:KFLEV,0:3)

INTEGER(KIND=JPIM) :: IHOR, IWIS

REAL(KIND=JPRB)    :: ZVDERWH(KPROMA,0:KFLEV,2*KHVI,2*KHVI)
REAL(KIND=JPRB)    :: ZPHVWH(KPROMA,0:KFLEV,4*KHVI)
REAL(KIND=JPRB)    :: ZVINTWS(KPROMA,0:KFLEV,1:4)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elascaw.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINHA') CALL ABOR1('LARCINHA: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=1

! * Input variable IWIS for LASCAWH.
IF (KTIP == 1) THEN
! * trajectory research.
  CALL ABOR1('LARCINHA: interpolation for trajectory search not coded.')
  IWIS=101
ELSEIF (KTIP == 2) THEN
! * origin point interpolations.
  IWIS=103+KHVI
ELSEIF (KTIP == 3) THEN
  IWIS=103
ENDIF

IF ( IWIS /= 103 ) THEN
!  CALL ABOR1('LARCINHA: only cubic Lagrange interpolation is coded.')
  WRITE(NULOUT,*) 'IWIS = ', IWIS
  IWIS = 103
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTE INTERPOLATION WEIGHTS AND GRID.
!              ---------------------------------------

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ABOR1('LARCINHA: ELARCHE not coded for LGWADV=.T.')
!    CALL ELARCHE(......)
  ENDIF

!neu  CALL ELASCAWH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
!neu   &,KDLUN,KDLUX,KDGUN,KDGUX &
!neu   &,KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS &
!neu   &,PCOSCOH,PSINCOH,PLEVH &
!neu   &,PVETAF,PVETAH,KVAUTF &
!neu   &,PVCUICO,KRLEVX,PVRLEVX &
!neu   &,PDLATH,PCLAH(1,0,2),PDLOH(1,0,0),KL0H(1,0,0),PDVERH,PVINTWH &
!neu   &,'ELASCAWH')

  CALL ELASCAW( &
   ! --- INPUT ----------------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,0,KFLEV,KGLN,KGLX,&
   & KDLUN,KDLUX,KDGUN,KDGUX,&
   & KFLDN,KFLDX,KSTABUF,IUSELESS1,IWIS,IHOR,KHVI,&
   & PCOSCOH,PSINCOH,PLEVH,&
   & PVETAF,PVETAH,KVAUTH,PVCUICOH,KRLEVX,PVRLEVX,&
   ! --- OUTPUT ---------------------------------------------------------------
   & PDLATH,PCLAH(1,0,2),PDLOH(1,0,0),KL0H(1,0,0),ILH0H(1,0,0),&
   & ILEVH,PDVERH,PVINTWH,ZVINTWS,PVINTDSH,ZVDERWH,ZPHVWH,&
   ! --- INPUT-TEST -----------------------------------------------------------
   & 'ELASCAW')  

ELSE

  CALL ABOR1('LARCINHA: only plane geometry is coded.')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHA',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINHA

