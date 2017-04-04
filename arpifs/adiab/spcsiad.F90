SUBROUTINE SPCSIAD(YDGEOMETRY,YDRIP,YDDYN,KM,KMLOC,KSTA,KEND,LDONEM,PSPAUXG,&
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG)  

!**** *SPCSIAD* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS - ADJOINT

!               Caution! Only works for a triangular truncation, i.e.
!                        NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSIAD(..)

!        Explicit arguments :
!        --------------------  KM      - Zonal wavenumber 
!                              KMLOC   - Zonal wavenumber (DM-local numbering)
!                              KSTA    - First column processed
!                              KEND    - Number of columns processed
!                              LDONEM  - T if only one m if processed
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls SITNUAD,SIGAMAD,MXMAOP,MXTURE,MXTURS,MXPTMA.
!        Called by SPCMAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud, Jean-Noel Thepaut and Philippe Courtier (ECMWF)
!      Original : 87-11-24 (in the good old days spcsiad.F was part of spcad.F)

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      T.Wilhelmsson 09-09-30: Remove LFULLM requirement for LIMPF
!      K. Yessad (Feb 2012): tests on LL3D, LLDOSI in the caller, simplifications.
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMMP0       , ONLY : MYSETV
USE YOMDYN       , ONLY : TDYN
USE YOMRIP       , ONLY : TRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(INOUT) :: YDDYN
TYPE(TRIP)        ,INTENT(INOUT) :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMLOC
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDONEM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPAUXG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV  (YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP  (YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST    (YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP    (       KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP (YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIVPL (YDGEOMETRY%YRDIMV%NFLEVG,KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPDIVPL(YDGEOMETRY%YRDIMV%NFLEVG,KM:YDGEOMETRY%YRDIM%NSMAX,2)

INTEGER(KIND=JPIM) :: II, IN, IOFF, IS0, IS02,&
 & ISE, ISPCOL, JLEV, JN, JSP

REAL(KIND=JPRB) :: ZBDT, ZBDT2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "mxptma.h"
#include "mxture.h"
#include "mxturs.h"
#include "sigamad.intfb.h"
#include "spcimpfsolvead.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCSIAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDLAP=>YDGEOMETRY%YRLAP,&
  & YDMP=>YDGEOMETRY%YRMP, YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, &
  & YDVFE=>YDGEOMETRY%YRVFE, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LIMPF=>YDDYN%LIMPF, LSIDG=>YDDYN%LSIDG, RBTS2=>YDDYN%RBTS2, &
 & SIHEG=>YDDYN%SIHEG, SIHEG2=>YDDYN%SIHEG2, SIMI=>YDDYN%SIMI, SIMO=>YDDYN%SIMO, &
 & SIVP=>YDDYN%SIVP, &
 & RSTRET=>YDGEM%RSTRET, &
 & NPTRSV=>YDMP%NPTRSV, NPTRSVF=>YDMP%NPTRSVF, &
 & TDT=>YDRIP%TDT, &
 & SCGMAP=>YDSPGEOM%SCGMAP)
!     ------------------------------------------------------------------

!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1

ZBDT=RBTS2*TDT
ZBDT2=(ZBDT*RSTRET)**2

ZHELP(:,:)=0.0_JPRB
ZST(:,:)=0.0_JPRB
ZSP(:)=0.0_JPRB


!*       1.4  Increment Temperature and surface pressure

IF( .NOT.LDONEM ) CALL GSTATS(1659,0)
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
DO JSP=KSTA,KEND
  DO JLEV=1,NFLEVG
    ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)
  ENDDO
  ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)
ENDDO
!$OMP END PARALLEL DO
IF( .NOT.LDONEM ) CALL GSTATS(1659,1)

!*       1.3  Solve Helmholtz equation

!        If LSIDG, adjoint of following operation:
!          (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                  and [  nu * (GM**2 * DIVprim(t+dt)) ]
!        or if not LSIDG, adjoint of following operation:
!          (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                     and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
IF( .NOT.LDONEM ) CALL GSTATS(1662,0) ! All loops and Calls in SITNUAD chain paralllelised
CALL SITNUAD(YDDYN,YDGEOMETRY%YRVERT_GEOM,YDGEOMETRY%YRDIMV,1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)
IF( .NOT.LDONEM ) CALL GSTATS(1662,1)

IF (LSIDG) THEN

  ZSPDIVPL(:,:,:)=0.0_JPRB
  ZSDIVPL(:,:,:)=0.0_JPRB

  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZSPDIVPL(:,JN,1:2)=ZHELP(:,ISE:ISE+1)
  ENDDO
    
  IS0=YDLAP%NSE0L(KMLOC)
  IS02=0
  II=MIN(KM,1)+1
    
  ! Adjoint of: ZSPDIV=(DIVprim(t+dt)) --> ZHELP=(GM**2 * DIVprim(t+dt)) .
  CALL MXPTMA(NSMAX+1-KM,NFLEVG,NFLEVG,II,SCGMAP(IS0+1,1),&
   & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
   & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
   & ZSPDIVPL,ZSDIVPL)  

  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZHELP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
  ENDDO

  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)
    ENDDO
  ENDDO

ELSE

  ! Adjoint of: ZSPDIV=(DIVprim(t+dt)) --> ZPSPDIVG=(GMBAR**2 * DIVprim(t+dt)).

  IF( .NOT.LDONEM ) CALL GSTATS(1659,0)
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)*RSTRET*RSTRET
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF( .NOT.LDONEM ) CALL GSTATS(1659,1)
ENDIF

! Vertical eigenmodes space --> current space.
IF( .NOT.LDONEM ) CALL GSTATS(1664,0) ! MXMAOP Parallelised
CALL MXMAOP(SIMO,NFLEVG,1,PSPDIVG(:,KSTA:KEND),1,NFLEVG,ZSPDIVP,1,NFLEVG,&
  & NFLEVG,NFLEVG,ISPCOL)  
IF( .NOT.LDONEM ) CALL GSTATS(1664,1)

IF (LSIDG) THEN

  ! Adjoint of: inversion of two tridiagonal systems
  !             (Helmholtz equation) --> (SIMI*DIVprim(t+dt)).

  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZSPDIVPL(:,JN,1:2)=ZSPDIVP(:,ISE:ISE+1)
  ENDDO
    
  IF (KM > 0) THEN
    ! Inversion of a symmetric matrix: we keep the same
    ! LU decomposition as in the direct code.
    CALL MXTURS(NSMAX+1-KM,NFLEVG,NFLEVG,II,&
      & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
      & ZSPDIVPL,ZSDIVPL)  
  ELSEIF (KM == 0) THEN
    ! Inversion of a non symmetric matrix: the decomposition
    ! LU in the direct code gives here a decomposition transp(U)*transp(L).
    CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,-3,.TRUE.,&
      & SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
      & SIHEG2(1,IS02+1,3),ZSPDIVPL,ZSDIVPL)  
    CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,2,.FALSE.,&
      & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
      & ZSPDIVPL,ZSDIVPL)  
  ENDIF
      
  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZSDIVP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
  ENDDO
    
ELSEIF (LIMPF) THEN
      
  ! Solve complex pentadiagonal system
  CALL SPCIMPFSOLVEAD(YDGEOMETRY,YDRIP,YDDYN,LDONEM,ZSPDIVP,ZSDIVP)
    
ELSE

  ! Inversion of a diagonal system (Helmholtz equation) --> (SIMI*DIVprim(t+dt)).
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      ZSDIVP(JLEV,JSP)=ZSPDIVP(JLEV,JSP)&
        & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*YDLAP%RLAPDI(YDLAP%NVALUE(JSP+IOFF)))  
    ENDDO
  ENDDO

ENDIF

!         Current space --> vertical eigenmodes space.

IF( .NOT.LDONEM ) CALL GSTATS(1664,0) ! MXMAOP Parallelised
CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSDIV,1,NFLEVG,&
  & NFLEVG,NFLEVG,ISPCOL)
IF( .NOT.LDONEM ) CALL GSTATS(1664,1)

!        Add [F] * result to rhs of Helmholtz equation

IF (LIMPF) THEN
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      PSPAUXG(JLEV,JSP) = ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO
ENDIF

!*      2.2  Computes right-hand side of Helmholtz equation.

IF( .NOT.LDONEM ) CALL GSTATS(1659,0)
IF (LSIDG) THEN
  IF (KM > 0) THEN
!$OMP PARALLEL DO PRIVATE(JSP,JLEV,IN)
    DO JSP=KSTA,KEND
      DO JLEV=1,NFLEVG
        IN=YDLAP%NVALUE(JSP+IOFF)
        PSPDIVG(JLEV,JSP)=YDLAP%RLAPIN(IN)*ZSDIV(JLEV,JSP)
        ZSDIV(JLEV,JSP)=-ZBDT*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO PRIVATE(JSP,JLEV,IN)
    DO JSP=KSTA,KEND
      DO JLEV=1,NFLEVG
        IN=YDLAP%NVALUE(JSP+IOFF)
        PSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
        ZSDIV(JLEV,JSP)=-ZBDT*YDLAP%RLAPDI(IN)*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ELSE
!$OMP PARALLEL DO PRIVATE(JSP,JLEV,IN)
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      IN=YDLAP%NVALUE(JSP+IOFF)
      PSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
      ZSDIV(JLEV,JSP)=-ZBDT*YDLAP%RLAPDI(IN)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF( .NOT.LDONEM ) CALL GSTATS(1659,1)

IF( .NOT.LDONEM ) CALL GSTATS(1658,0) ! All loops and calls in SIAMAD chain parallelises
CALL SIGAMAD(YDDYN,YDGEOMETRY%YRVERT_GEOM,1,NFLEVG,ZSDIV,PSPTG(:,KSTA:KEND),PSPSPG(KSTA:KEND),ISPCOL,NFLEVG)
IF( .NOT.LDONEM ) CALL GSTATS(1658,1)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPCSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPCSIAD
