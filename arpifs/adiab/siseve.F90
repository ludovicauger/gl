SUBROUTINE SISEVE(YDGEOMETRY,KLEV,KLON,PV1,PV2,KNLON)

!**** *SISEVE* - SEcond VErtical derivative operator in Semi - Implicit

!     Purpose.
!     --------
!           Operator L to compute vertical Laplacian in non-hydrostatic
!           dynamics: formulation for semi - implicit

!           The discretisation of the vertical Laplacian must remain
!           consistent with the discretisation of the equivalent quantity
!           in the non linear part (pieces of codes spread in GNHPREH,
!           GNH_TNDLAGADIAB_GW and GNH_TNDLAGADIAB_SVD).

!           This vertical Laplacian is applied to a quantity "X" (in PV1)
!           which matches the following conditions:
!           X_top = 0
!           X_surf = X(l=nflevg)
!           (see for example the calculation of the top and bottom
!           pressure departure variable in GNHPREH).

!**   Interface.
!     ----------
!        *CALL* *SISEVE(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES
!                PV1 OR PV2 AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES
!                PV1 OR PV2 AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PV1   : INPUT VARIABLE
!        PV2   : DERIVED VARIABLE BY VERTICAL LAPLACIAN
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Arpege/Aladin documentation

!     Author.
!     -------
!      Radmila Bubnova GMAP/COMPAS, stage MRE
!      Original : 93-03-21

!     Modifications.
!     --------------
!      M.Hamrud   01-Oct-2003 CY28 Cleaning
!      K.Yessad   16-Mar-2005 Cleaning 
!      J.Vivoda + KY  02-Mar-2006 VFE for NH model
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : YRDYN
USE YOMCVER  , ONLY : LRNHC1, LVERTFE, LVFE_LAPL, LVFE_LAPL_BC, LVFE_DERIB,&
 & LVFE_INT_ECMWF, LVFE_LAPL_HALF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV1(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV2(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZA(YDGEOMETRY%YRDIMV%NFLEVG), ZC(YDGEOMETRY%YRDIMV%NFLEVG), ZRM(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRTOP,ZDPRE,ZDETA

INTEGER(KIND=JPIM) :: IBOT1, IBOT2, ILEV1, ILEV2, ILEV3, ITOP1, ITOP2
INTEGER(KIND=JPIM) :: JLEV, JLON, IDT

REAL(KIND=JPRB) :: ZIN1(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZINDETA(KNLON,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZINDETA2(KNLON,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZP2MDETA(KNLON,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZOUTH(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG)

LOGICAL :: LLVFE,LLVFE_LAPL_BC,LLVFE_LAPL,LLVFE_LAPL_HALF,LLVFE_DERIB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verder.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SISEVE',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, &
 & YDLAP=>YDGEOMETRY%YRLAP,YDCSGLEG=>YDGEOMETRY%YRCSGLEG,YDVSPLIP=>YDGEOMETRY%YRVSPLIP,YDVSLETA=>YDGEOMETRY%YRVSLETA, &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,YDGSGEOM=>YDGEOMETRY%YRGSGEOM, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & SILNPR=>YRDYN%SILNPR, &
 & SIPR=>YRDYN%SIPR, SIRDEL=>YRDYN%SIRDEL, SITLAF=>YRDYN%SITLAF, &
 & SITLAH=>YRDYN%SITLAH,YDDIMV=>YDGEOMETRY%YRDIMV)
!     ------------------------------------------------------------------

!*       1.    BOUNDARY CONDITIONS FOR FD
!              --------------------------

IF (LRNHC1) THEN
  LLVFE=.FALSE.
  LLVFE_LAPL_BC=.FALSE.
  LLVFE_LAPL=.FALSE.
  LLVFE_LAPL_HALF=.FALSE.
  LLVFE_DERIB=.FALSE.
ELSE
  LLVFE=LVERTFE
  LLVFE_LAPL_BC=LVFE_LAPL_BC
  LLVFE_LAPL=LVFE_LAPL
  LLVFE_LAPL_HALF=LVFE_LAPL_HALF
  LLVFE_DERIB=LVFE_DERIB
ENDIF

IF( .NOT.(LLVFE.AND.LLVFE_LAPL_BC.AND.LLVFE_LAPL) )THEN

  ! --- Finite differences ---

  ! * Compute the coefficients "A" and "C" at full level 1:
  !   "A" must be zero if the top pressure of the model is zero.
  ZPRTOP=YDVAB%VAH(0)+YDVAB%VBH(0)*SIPR
  ZA(1)=ZPRTOP/(SILNPR(1)*(SITLAF(1)-ZPRTOP))
  ZC(1)=SITLAF(2)/(SILNPR(1)*(SITLAF(2)-SITLAF(1)))

  ! * Compute the coefficients "A" and "C" at full level nflevg:
  !   "C" must be zero.
  ZA(NFLEVG)=SITLAF(NFLEVG-1)/(SILNPR(NFLEVG)*(SITLAF(NFLEVG)-SITLAF(NFLEVG-1)))
  ZC(NFLEVG)=0.0_JPRB

  ! * Top:
  DO JLON = 1, KNLON
    ITOP1 = 1 + (JLON-1)*KLON
    ITOP2 = ITOP1 + KLEV
    PV2(ITOP1) = -ZA(1)*PV1(ITOP1)+ZC(1)*(PV1(ITOP2)-PV1(ITOP1))
  ENDDO

  ! * Bottom:
  DO JLON = 1, KNLON
    IBOT1 = 1 + (NFLEVG-2)*KLEV + (JLON-1)*KLON
    IBOT2 = IBOT1 + KLEV
    PV2(IBOT2) = ZA(NFLEVG)*(PV1(IBOT1)-PV1(IBOT2)) &
     & - ZA(NFLEVG)*(SITLAF(NFLEVG)/SITLAF(NFLEVG-1) - 1.0_JPRB)*PV1(IBOT2)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    INNER LAYERS (AND BOUNDARY CONDITIONS FOR VFE)
!              ----------------------------------------------

IF(LLVFE.AND.LLVFE_LAPL.AND.(LVFE_INT_ECMWF .OR. ((.NOT.LVFE_INT_ECMWF).AND.(.NOT.LLVFE_LAPL_HALF)) ))THEN

  ! --- VFE: cases LVFE_INT_ECMWF=T or (LVFE_INT_ECMWF,LVFE_LAPL_HALF)=(F,F) ---
  ! In this formulation the vertical laplacian is computed without proper bottom boundary conditions.
  ! This piece of code uses RDERBH00, RDERBF01, RDDERBF01, RDERBF00 if LVFE_DERIB=T (.NOT.LVFE_INT_ECMWF only).
  ! This piece of code uses RDERI and RDDERI if LVFE_DERIB=F (both LVFE_INT_ECMWF and .NOT.LVFE_INT_ECMWF).

  IF (LVFE_INT_ECMWF .AND. LLVFE_DERIB) THEN
    CALL ABOR1(' SISEVE: case LVFE_INT_ECMWF .AND. LVFE_DERI  is not implemented! ')
  ENDIF

  ! * precompute pi(l)/[d pi/d eta](l):
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV)
  DO JLEV=1,NFLEVG
    ZRM(JLEV) = SIRDEL(JLEV)/YDVETA%VFE_RDETAH(JLEV)
    ZA(JLEV)  = (SITLAF(JLEV)**2)*ZRM(JLEV)
    ZC(JLEV)  = ZA(JLEV)*ZRM(JLEV)
  ENDDO
!$OMP END PARALLEL DO

  ! * transform PV1 into form appropriate for VERDER:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZIN1(JLON,JLEV)=PV1(IDT) ! array to be derivated
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  ! * term: 1/[d pi/d eta] * d/deta ( pi^2/[d pi/d eta] ) * ( d X/deta )
  IF (LLVFE_DERIB) THEN
    DO JLON=1,KNLON
      ZIN1(JLON,0       )=0.0_JPRB
      ZIN1(JLON,NFLEVG+1)=0.0_JPRB
    ENDDO
    CALL VERDER(KNLON,1,KNLON,NFLEVG+2,NFLEVG,YDVFE%RDERBF01,ZIN1,ZINDETA)
  ELSE
    CALL VERDER(KNLON,1,KNLON,NFLEVG,NFLEVG,YDVFE%RDERI,ZIN1(1:KNLON,1:NFLEVG),ZINDETA)
  ENDIF

  ! * term: (pi/[d pi/d eta])^2  d^2 X/deta^2
  IF (LLVFE_DERIB) THEN
    CALL VERDER(KNLON,1,KNLON,NFLEVG+2,NFLEVG,YDVFE%RDDERBF01,ZIN1,ZINDETA2)
  ELSE
    CALL VERDER(KNLON,1,KNLON,NFLEVG,NFLEVG,YDVFE%RDDERI,ZIN1(1:KNLON,1:NFLEVG),ZINDETA2)
  ENDIF

  ! * d/deta (p^2/[d pi/d eta])
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      ZIN1(JLON,JLEV)=ZA(JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (LLVFE_DERIB) THEN
    DO JLON=1,KNLON
      ZIN1(JLON,0       )=0.0_JPRB
      ZIN1(JLON,NFLEVG+1)=ZIN1(JLON,NFLEVG)
    ENDDO
    CALL VERDER(KNLON,1,KNLON,NFLEVG+2,NFLEVG,YDVFE%RDERBF00,ZIN1,ZP2MDETA)
  ELSE
    CALL VERDER(KNLON,1,KNLON,NFLEVG,NFLEVG,YDVFE%RDERI,ZIN1(1:KNLON,1:NFLEVG),ZP2MDETA)
  ENDIF

  ! * compute PV2 = 2 * pi_l/[d pi/d eta]_l * dX/deta 
  !   + (pi_l/[d pi/d eta]_l)**2 * d^2 X/deta^2
  IF(LLVFE_LAPL_BC)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)= ZRM(JLEV)*ZP2MDETA(JLON,JLEV)*ZINDETA(JLON,JLEV) + &
         & ZC(JLEV)*ZINDETA2(JLON,JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
    DO JLEV=2,NFLEVG-1
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)= ZRM(JLEV)*ZP2MDETA(JLON,JLEV)*ZINDETA(JLON,JLEV) + &
         & ZC(JLEV)*ZINDETA2(JLON,JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

ELSEIF(LLVFE.AND.LLVFE_LAPL.AND.(.NOT.LVFE_INT_ECMWF).AND.LLVFE_LAPL_HALF)THEN

  ! --- VFE: case (LVFE_INT_ECMWF=F, LLVFE_LAPL_HALF=T) ---
  ! This piece of code uses RDERBH00.
  ! Two separate first order derivatives are done, with an intermediate half level quantity.

  ! * term: 1/[d pi/d eta] * d/deta ( pi*qhat )
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZIN1(JLON,JLEV)=SITLAF(JLEV)*PV1(IDT) ! qhat
    ENDDO
  ENDDO
  ! TBC (derivative at model top)
  ZIN1(1:KNLON,0)       = 0.0_JPRB
  ! BBC (derivative at model surface in linear model is 0)
  ZIN1(1:KNLON,NFLEVG+1)=ZIN1(1:KNLON,NFLEVG)*SITLAH(NFLEVG)/SITLAF(NFLEVG)

  ! * derivate using RDERBH00 operator from full levels to half levels transition
  CALL VERDER(KNLON,1,KNLON,NFLEVG+2,NFLEVG+1,YDVFE%RDERBH00,ZIN1,ZOUTH)

  ! * rescale ZOUTH
  IF(LLVFE_LAPL_BC)THEN
    DO JLEV=0,NFLEVG
      IF (JLEV == 0) THEN
        ZDPRE=SITLAF(1)-SITLAH(0)
        ZDETA=YDVETA%VFE_ETAF(1)-YDVETA%VFE_ETAH(0)
      ELSEIF (JLEV == NFLEVG) THEN
        ZDPRE=SITLAH(NFLEVG)-SITLAF(NFLEVG)
        ZDETA=YDVETA%VFE_ETAH(NFLEVG)-YDVETA%VFE_ETAF(NFLEVG)
      ELSE
        ZDPRE=SITLAF(JLEV+1)-SITLAF(JLEV)
        ZDETA=YDVETA%VFE_ETAF(JLEV+1)-YDVETA%VFE_ETAF(JLEV)
      ENDIF
      DO JLON=1,KNLON
        ZOUTH(JLON,JLEV)=ZOUTH(JLON,JLEV)*(ZDETA/ZDPRE)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG-1
      ZDPRE=SITLAF(JLEV+1)-SITLAF(JLEV)
      ZDETA=YDVETA%VFE_ETAF(JLEV+1)-YDVETA%VFE_ETAF(JLEV)
      DO JLON=1,KNLON
        ZOUTH(JLON,JLEV)=ZOUTH(JLON,JLEV)*(ZDETA/ZDPRE)
      ENDDO
    ENDDO
  ENDIF

  ! * term pi/[d pi/d eta] * d ZOUTH/deta (from half back to full levels)
  IF(LLVFE_LAPL_BC)THEN
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)=(ZOUTH(JLON,JLEV)-ZOUTH(JLON,JLEV-1))/SILNPR(JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=2,NFLEVG-1
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)=(ZOUTH(JLON,JLEV)-ZOUTH(JLON,JLEV-1))/SILNPR(JLEV)
      ENDDO
    ENDDO
  ENDIF

ELSE

  ! --- Finite differences ---

  ! * Compute the coefficients A and C at full levels 2 to nflevg-1:
  DO JLEV = 2, NFLEVG-1
    ZA(JLEV) = SITLAF(JLEV-1)/(SILNPR(JLEV)*(SITLAF(JLEV)-SITLAF(JLEV-1)))
    ZC(JLEV) = SITLAF(JLEV+1)/(SILNPR(JLEV)*(SITLAF(JLEV+1)-SITLAF(JLEV)))
  ENDDO

  ! * Other Levels:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,ILEV1,ILEV2,ILEV3)
  DO JLEV = 2, NFLEVG-1
    DO JLON = 1, KNLON
      ILEV1 = 1 + (JLEV-2)*KLEV + (JLON-1)*KLON
      ILEV2 = ILEV1 + KLEV
      ILEV3 = ILEV2 + KLEV
      PV2(ILEV2) = ZA(JLEV)*(PV1(ILEV1)-PV1(ILEV2))&
       & + ZC(JLEV)*(PV1(ILEV3)-PV1(ILEV2))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SISEVE',1,ZHOOK_HANDLE)
END SUBROUTINE SISEVE
