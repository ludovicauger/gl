SUBROUTINE SISEVE(YDGEOMETRY,YDDYN,KLEV,KLON,PV1,PV2,KNLON,LD_LSTAR)

!**** *SISEVE* - SEcond VErtical derivative operator in Semi - Implicit

!     Purpose.
!     --------
!           Operator L_star or L_star_star to compute vertical Laplacian in non-hydrostatic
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
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES      (IN)
!                 PV1 OR PV2 AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE VARIABLES      (IN)
!                 PV1 OR PV2 AT THE SAME LEVEL
!        KNLON  : NUMBER OF VERTICAL COLUMNS TREATED                      (IN)

!           TYPICAL VALUES ARE  (KLEV,KLON)=(NDLSUR,1)  FOR GRID POINT ARRAY
!                               (KLEV,KLON)=(1,NFLSUR)  FOR SPECTRAL ARRAY

!        PV1   : INPUT VARIABLE                                           (IN)
!        PV2   : DERIVED VARIABLE BY VERTICAL LAPLACIAN                   (OUT)
!        LD_LSTAR : T: operator L_star                                    (OPT IN)
!                   F: operator L_star_star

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
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!      K. Yessad (Dec 2016): Prune obsolete options.
!      K. Yessad (June 2017): Vertical-dependent SITRA.
!      J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMDYN       , ONLY : TDYN
USE YOMCVER      , ONLY : LVERTFE, LVFE_LAPL, LVFE_LAPL_BC, LVFE_LAPL_TBC, &
 &                        LVFE_LAPL_BBC, LVFE_ECMWF, LVFE_LAPL_HALF, &
 &                        LVFE_LAPL2PI, NVFE_DERBC, RLAPL2PI

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV1(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV2(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LD_LSTAR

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

REAL(KIND=JPRB) :: ZRATIO_SITR(YDGEOMETRY%YRDIMV%NFLEVG)
LOGICAL         :: LL_LSTAR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SISEVE',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, &
 & YDLAP=>YDGEOMETRY%YRLAP,YDCSGLEG=>YDGEOMETRY%YRCSGLEG,YDVSPLIP=>YDGEOMETRY%YRVSPLIP,YDVSLETA=>YDGEOMETRY%YRVSLETA, &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,YDGSGEOM=>YDGEOMETRY%YRGSGEOM, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & SILNPR=>YDDYN%SILNPR, &
 & SIPR=>YDDYN%SIPR, SIRDEL=>YDDYN%SIRDEL, SITLAF=>YDDYN%SITLAF, &
 & SITLAH=>YDDYN%SITLAH,SITR=>YDDYN%SITR,SITRAM=>YDDYN%SITRAM,YDDIMV=>YDGEOMETRY%YRDIMV)
!     ------------------------------------------------------------------

!*       1.    BOUNDARY CONDITIONS FOR FD
!              --------------------------

IF( .NOT.(LVERTFE.AND.LVFE_LAPL_BC.AND.LVFE_LAPL) )THEN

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
    PV2(IBOT2) = ZA(NFLEVG)*(PV1(IBOT1)-PV1(IBOT2))&
     & - ZA(NFLEVG)*(SITLAF(NFLEVG)/SITLAF(NFLEVG-1) - 1.0_JPRB)*PV1(IBOT2)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    INNER LAYERS (AND BOUNDARY CONDITIONS FOR VFE)
!              ----------------------------------------------

IF(LVERTFE.AND.LVFE_LAPL.AND.(LVFE_ECMWF .OR. ((.NOT.LVFE_ECMWF).AND.(.NOT.LVFE_LAPL_HALF)) ))THEN

  ! --- VFE: cases LVFE_ECMWF=T or (LVFE_ECMWF,LVFE_LAPL_HALF)=(F,F) ---

  ! * precompute pi(l)/[d pi/d eta](l):
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV)
  DO JLEV=1,NFLEVG
    ZRM(JLEV) = SIRDEL(JLEV)/YDVETA%VFE_RDETAH(JLEV)
    ZA(JLEV)  = (SITLAF(JLEV)**2)*ZRM(JLEV)
    ZC(JLEV)  = ZA(JLEV)*ZRM(JLEV)
  ENDDO
!$OMP END PARALLEL DO

  ! * transform PV1 into form appropriate for VERDISINT:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZIN1(JLON,JLEV)=PV1(IDT) ! array to be derivated
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  ! * term: 1/[d pi/d eta] * d/deta ( pi^2/[d pi/d eta] ) * ( d X/deta )
  ! and
  ! * term: (pi/[d pi/d eta])^2  d^2 X/deta^2
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLON=1,KNLON
    ZIN1(JLON,0       )=0.0_JPRB
    ZIN1(JLON,NFLEVG+1)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
  IF (NVFE_DERBC==1) THEN
    CALL VERDISINT(YDVFE,'FDER','01',KNLON,1,KNLON,NFLEVG,ZIN1,ZINDETA)
    CALL VERDISINT(YDVFE,'DDER','01',KNLON,1,KNLON,NFLEVG,ZIN1,ZINDETA2)
  ELSE
    CALL VERDISINT(YDVFE,'FDER','11',KNLON,1,KNLON,NFLEVG,ZIN1,ZINDETA)
    CALL VERDISINT(YDVFE,'DDER','11',KNLON,1,KNLON,NFLEVG,ZIN1,ZINDETA2)
  ENDIF

  ! * d/deta (p^2/[d pi/d eta])
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      ZIN1(JLON,JLEV)=ZA(JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
! Here is no possibility to apply implicit operator because BC are non zero.
  IF (LVFE_LAPL2PI) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON)
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
        ZP2MDETA(JLON,JLEV)=2.0_JPRB*SITLAF(JLEV)*RLAPL2PI
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON)
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
        ZIN1(JLON,JLEV)=ZA(JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

    ZIN1(1:KNLON,0)=0.0_JPRB
    IF (NVFE_DERBC==0.OR.NVFE_DERBC==1) THEN
      ZIN1(1:KNLON,NFLEVG+1)=ZIN1(1:KNLON,NFLEVG)
      CALL VERDISINT(YDVFE,'FDER','00',KNLON,1,KNLON,NFLEVG,ZIN1,ZP2MDETA)
    ELSE
      ZIN1(1:KNLON,NFLEVG+1)=2.0_JPRB*SIPR
      ! Implicit BC not allowed here (set KBC=3)
      CALL VERDISINT(YDVFE,'FDER','01',KNLON,1,KNLON,NFLEVG,ZIN1,ZP2MDETA,KBC=3)
    ENDIF
  ENDIF

  ! * compute PV2 = 2 * pi_l/[d pi/d eta]_l * dX/deta 
  !   + (pi_l/[d pi/d eta]_l)**2 * d^2 X/deta^2
  IF(LVFE_LAPL_BC)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)= ZRM(JLEV)*ZP2MDETA(JLON,JLEV)*ZINDETA(JLON,JLEV) +&
         & ZC(JLEV)*ZINDETA2(JLON,JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
    DO JLEV=2,NFLEVG-1
      DO JLON=1,KNLON
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)= ZRM(JLEV)*ZP2MDETA(JLON,JLEV)*ZINDETA(JLON,JLEV) +&
         & ZC(JLEV)*ZINDETA2(JLON,JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

    IF(LVFE_LAPL_BBC)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON,IDT)
      DO JLON=1,KNLON
        IDT=1+(NFLEVG-1)*KLEV+(JLON-1)*KLON
        PV2(IDT)= ZRM(NFLEVG)*ZP2MDETA(JLON,NFLEVG)*ZINDETA(JLON,NFLEVG) + &
         & ZC(NFLEVG)*ZINDETA2(JLON,NFLEVG)
      ENDDO
!$OMP END PARALLEL DO
    ENDIF

    IF(LVFE_LAPL_TBC)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON,IDT)
      DO JLON=1,KNLON
        IDT=1+(JLON-1)*KLON
        PV2(IDT)= ZRM(1)*ZP2MDETA(JLON,1)*ZINDETA(JLON,1) + &
         & ZC(1)*ZINDETA2(JLON,1)
      ENDDO
!$OMP END PARALLEL DO
    ENDIF

  ENDIF

ELSEIF(LVERTFE.AND.LVFE_LAPL.AND.(.NOT.LVFE_ECMWF).AND.LVFE_LAPL_HALF)THEN

  ! --- VFE: case (LVFE_ECMWF=F, LVFE_LAPL_HALF=T) ---
  ! This piece of code uses RDERBH00.
  ! Two separate first order derivatives are done, with an intermediate half level quantity.

  ! * term: 1/[d pi/d eta] * d/deta ( pi*qhat )
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZIN1(JLON,JLEV)=SITLAF(JLEV)*PV1(IDT) ! qhat
    ENDDO
  ENDDO

  ! * derivate using RDERBH00 operator from full levels to half levels
  ! transition
  IF (NVFE_DERBC==0.OR.NVFE_DERBC==1) THEN
    ZIN1(1:KNLON,0) = 0.0_JPRB
    ZIN1(1:KNLON,NFLEVG+1)=ZIN1(1:KNLON,NFLEVG)*SITLAH(NFLEVG)/SITLAF(NFLEVG)
    CALL VERDISINT(YDVFE,'HDER','00',KNLON,1,KNLON,NFLEVG,ZIN1,ZOUTH)
  ELSE
    ZIN1(1:KNLON,0) = 0.0_JPRB
    ZIN1(1:KNLON,NFLEVG+1)=0.0_JPRB
    CALL VERDISINT(YDVFE,'HDER','01',KNLON,1,KNLON,NFLEVG,ZIN1,ZOUTH)
  ENDIF

  ! * rescale ZOUTH
  IF(LVFE_LAPL_BC)THEN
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
  IF(LVFE_LAPL_BC)THEN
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

!*       3.    MULTIPLY BY SITR/SITRAM
!              ----------------------

IF(PRESENT(LD_LSTAR)) THEN
  LL_LSTAR=LD_LSTAR
ELSE
  LL_LSTAR=.FALSE.
ENDIF

IF(.NOT.LL_LSTAR) THEN

  DO JLEV=1,NFLEVG
    ZRATIO_SITR(1:NFLEVG)=SITR/SITRAM(1:NFLEVG)
  ENDDO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PV2(IDT)=ZRATIO_SITR(JLEV)*PV2(IDT)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SISEVE',1,ZHOOK_HANDLE)
END SUBROUTINE SISEVE
