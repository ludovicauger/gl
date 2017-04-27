SUBROUTINE SPC2AD(YDGEOMETRY,YDRIP,YDDYN,CDCONF,KM,KMLOC,YDSPEC)

!**** *SPC2AD* - SPECTRAL SPACE COMPUTATIONS MULTITASKED ON ZONAL WAVE NUMBER:
!                 ADJOINT.

!                Caution! Only works for a triangular troncature, i.e.
!                         NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPC2AD(...)

!        Explicit arguments :
!        --------------------
!          INPUT:
!            CDCONF   - configuration of work.
!            KM       - wavenumber.
!            KMLOC    - wavenumber (DM-local numbering).

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-11-24

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Dec 2003): cleaning in horizontal diffusion
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LR2D, LRSHW, LRVEQ
USE YOMCST             , ONLY : ROMEGA
USE YOMRIP             , ONLY : TRIP
USE YOMDYN             , ONLY : TDYN
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)          , INTENT(IN)    :: YDDYN
TYPE(TRIP)          , INTENT(IN)    :: YDRIP
CHARACTER(LEN=1)    , INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KM 
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KMLOC
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPDIV(KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPVOR(KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPDIVG(KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPSP(KM:YDGEOMETRY%YRDIM%NSMAX,2)

REAL(KIND=JPRB) :: ZSDIV(KM:YDGEOMETRY%YRDIM%NSMAX,2)

REAL(KIND=JPRB) :: ZSPX(3,KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPY(3,KM:YDGEOMETRY%YRDIM%NSMAX,2)

REAL(KIND=JPRB) :: ZALPHA (KM:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZDENIM (KM:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZEPSI  (KM:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFPLUS (KM:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZFMINUS(KM:YDGEOMETRY%YRDIM%NSMAX+1)

REAL(KIND=JPRB) :: ZY(2,KM:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZX(2,KM:YDGEOMETRY%YRDIM%NSMAX)

INTEGER(KIND=JPIM) :: II, ILL, ILO, IS0, IS02, ISE, JI, JL, JN

REAL(KIND=JPRB) :: ZAL, ZBDT, ZBDT2, ZEM, ZEN, ZF, ZTEMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "mxptma.h"
#include "mxture.h"
#include "mxturhd.h"
#include "mxturs.h"
#include "simplico.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPC2AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDLAP=>YDGEOMETRY%YRLAP, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & LIMPF=>YDDYN%LIMPF, LSIDG=>YDDYN%LSIDG, LSTRHD=>YDDYN%LSTRHD, &
 & RBTS2=>YDDYN%RBTS2, RDHI=>YDDYN%RDHI, RDIDIV=>YDDYN%RDIDIV, &
 & RDISP=>YDDYN%RDISP, RDIVOR=>YDDYN%RDIVOR, SIHEG=>YDDYN%SIHEG, &
 & SIHEG2=>YDDYN%SIHEG2, SIVP=>YDDYN%SIVP, &
 & RSTRET=>YDGEM%RSTRET, &
 & TDT=>YDRIP%TDT, &
 & SCGMAP=>YDSPGEOM%SCGMAP)
!     ------------------------------------------------------------------

!     II=1 if KM=0, II=2 if KM different from 0.
II=1+MIN(1,IABS(KM))
IS0=YDLAP%NSE0L(KMLOC)
IS02=0

IF(.NOT.LR2D)THEN
  CALL ABOR1(' = SPC2AD = ERROR NCONF ')
ENDIF

!     ------------------------------------------------------------------

IF (LR2D) THEN

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

!     ------------------------------------------------------------------

!*       6.    INITIAL MEMORY TRANSFER.
!              ------------------------

    DO JI=1,II
      DO JN=KM,NSMAX
        ISE=YDLAP%NASM0(KM)+(JN-KM)*2+JI-1
        ZSPDIV(JN,JI)=YDSPEC%DIV(1,ISE)
        ZSPVOR(JN,JI)=YDSPEC%VOR(1,ISE)
        ZSPSP(JN,JI)=YDSPEC%SP(ISE)
      ENDDO
    ENDDO

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------

    IF (CDCONF == 'A') THEN

      IF (LSTRHD) THEN

!             5.1  Diffusion when stretching.

        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPY(1,JN,JI)=ZSPVOR(JN,JI)*YDLAP%RLAPDI(JN)
            ZSPY(2,JN,JI)=ZSPDIV(JN,JI)*YDLAP%RLAPDI(JN)
            ZSPY(3,JN,JI)=ZSPSP (JN,JI)
          ENDDO
        ENDDO

        ILL=3
        CALL MXTURHD(NSMAX+1-KM,ILL,ILL,-3,.TRUE.,&
         & RDHI(1,IS0+1,1),RDHI(1,IS0+1,3),ZSPY(1,KM,1),ZSPX(1,KM,1))
        CALL MXTURHD(NSMAX+1-KM,ILL,ILL,2,.FALSE.,&
         & RDHI(1,IS0+1,1),RDHI(1,IS0+1,2),ZSPY(1,KM,1),ZSPX(1,KM,1))

        IF (KM > 0) THEN
          CALL MXTURHD(NSMAX+1-KM,ILL,ILL,-3,.TRUE.,&
           & RDHI(1,IS0+1,1),RDHI(1,IS0+1,3),ZSPY(1,KM,2),ZSPX(1,KM,2))
          CALL MXTURHD(NSMAX+1-KM,ILL,ILL,2,.FALSE.,&
           & RDHI(1,IS0+1,1),RDHI(1,IS0+1,2),ZSPY(1,KM,2),ZSPX(1,KM,2))
        ENDIF

        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPVOR(JN,JI)=ZSPX(1,JN,JI)*YDLAP%RLAPIN(JN)
            ZSPDIV(JN,JI)=ZSPX(2,JN,JI)*YDLAP%RLAPIN(JN)
            ZSPSP (JN,JI)=ZSPX(3,JN,JI)
          ENDDO
        ENDDO

      ELSE

!             5.2  Diffusion when no stretching.

        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)/(1.0_JPRB+TDT*RDIVOR(1,JN))
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)/(1.0_JPRB+TDT*RDIDIV(1,JN))
            ZSPSP(JN,JI)=ZSPSP(JN,JI)/(1.0_JPRB+TDT*RDISP(JN))
          ENDDO
        ENDDO

      ENDIF

    ENDIF

!     ------------------------------------------------------------------

!*       3.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR VORTICITY EQ. MODEL.
!              ------------------------------------------------------------

    IF (LRVEQ) THEN
      DO JI=1,II
        DO JN=KM,NSMAX
          ZSPDIV(JN,JI)=0.0_JPRB
          ZSPSP (JN,JI)=0.0_JPRB
        ENDDO
      ENDDO
    ENDIF

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS FOR SHALLOW WATER MODEL.
!              ------------------------------------------------------------

    IF (LRSHW) THEN

!*      2.6  Preliminary initialisations.

      ZBDT=RBTS2*TDT
      ZBDT2=(ZBDT*RSTRET)**2

!            Set up helper arrays for implicit Coriolis case

      IF (LIMPF) THEN
        ZEM=REAL(KM,JPRB)
        ZAL=2.0_JPRB*ZBDT*ROMEGA*ZEM
        ILO=KM
        IF (KM == 0) THEN
          ZALPHA(0)=0.0_JPRB
          ZDENIM(0)=0.0_JPRB
          ZEPSI(0)=0.0_JPRB
          ILO=1
        ENDIF
        DO JL=ILO,NSMAX
          ZEN=REAL(JL,JPRB)
! !!! N.B. ZALPHA is set up with the negative of the value used in
!     SPC2, in order to simplify the manipulations with complex numbers
          ZALPHA(JL)=-ZAL/(ZEN*(ZEN+1.0_JPRB))
          ZDENIM(JL)=1.0_JPRB/(1.0_JPRB+ZALPHA(JL)**2)
          ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-1.0_JPRB))
        ENDDO
        ZALPHA(NSMAX+1)=0.0_JPRB
        ZDENIM(NSMAX+1)=0.0_JPRB

        IF (KM == 0) THEN
          ZFPLUS(0)=0.0_JPRB
          ZFMINUS(0)=0.0_JPRB
        ENDIF
        ZF=2.0_JPRB*ZBDT*ROMEGA
        DO JL=ILO,NSMAX-1
          ZEN=REAL(JL,JPRB)
          ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0_JPRB)
          ZFMINUS(JL)=ZF*(ZEN+1.0_JPRB)*ZEPSI(JL)/ZEN
        ENDDO
        ZEN=REAL(NSMAX,JPRB)
        ZFPLUS(NSMAX)=0.0_JPRB
        ZFMINUS(NSMAX)=ZF*(ZEN+1.0_JPRB)*ZEPSI(NSMAX)/ZEN
        ZFPLUS(NSMAX+1)=0.0_JPRB
        ZFMINUS(NSMAX+1)=0.0_JPRB
      ENDIF

!*       2.4  Increment equivalent height.

      DO JI=1,II
        DO JN=KM,NSMAX
          ZSPDIVG(JN,JI)=-ZBDT*SIVP(1)*ZSPSP(JN,JI)
        ENDDO
      ENDDO

!*       2.5  Increment vorticity

      IF (LIMPF) THEN
        IF (KM == 0) THEN
          DO JN=2,NSMAX
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             & -ZDENIM(JN-1)*ZFPLUS(JN-1)*ZSPVOR(JN-1,1)  
          ENDDO
          DO JN=1,NSMAX-1
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             & -ZDENIM(JN+1)*ZFMINUS(JN+1)*ZSPVOR(JN+1,1)  
          ENDDO
        ELSE
          DO JN=KM+1,NSMAX
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             & -ZDENIM(JN-1)*ZFPLUS(JN-1)*(ZSPVOR(JN-1,1)&
             & -ZALPHA(JN-1)*ZSPVOR(JN-1,2))  
            ZSPDIVG(JN,2)=ZSPDIVG(JN,2)&
             & -ZDENIM(JN-1)*ZFPLUS(JN-1)*(ZSPVOR(JN-1,2)&
             & +ZALPHA(JN-1)*ZSPVOR(JN-1,1))  
          ENDDO
          DO JN=KM,NSMAX-1
            ZSPDIVG(JN,1)=ZSPDIVG(JN,1)&
             & -ZDENIM(JN+1)*ZFMINUS(JN+1)*(ZSPVOR(JN+1,1)&
             & -ZALPHA(JN+1)*ZSPVOR(JN+1,2))  
            ZSPDIVG(JN,2)=ZSPDIVG(JN,2)&
             & -ZDENIM(JN+1)*ZFMINUS(JN+1)*(ZSPVOR(JN+1,2)&
             & +ZALPHA(JN+1)*ZSPVOR(JN+1,1))  
          ENDDO
        ENDIF
      ENDIF

!*       2.3  Solve Helmholtz equation

      IF (LSIDG) THEN
!               Adjoint of:
!               ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GM**2 * DIVprim(t+dt)) .
        CALL MXPTMA(NSMAX+1-KM,1,1,II,SCGMAP(IS0+1,1),&
         & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
         & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
         & ZSPDIVG(KM,1),ZSDIV(KM,1))  
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)+ZSDIV(JN,JI)
          ENDDO
        ENDDO
      ELSE
!               Adjoint of:
!               ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GMBAR**2 * DIVprim(t+dt)) .
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSPDIV(JN,JI)+ZSPDIVG(JN,JI)*RSTRET*RSTRET
          ENDDO
        ENDDO
      ENDIF
      IF (LSIDG) THEN
!               Adjoint of:
!               [ Inversion of two tridiagonal systems (Helmholtz equation)
!                  --> (DIVprim(t+dt)) ].
        IF (KM > 0) THEN
          CALL MXTURS(NSMAX+1-KM,1,1,II,&
           & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           & ZSPDIV(KM,1),ZSDIV(KM,1))  
        ELSEIF (KM == 0) THEN
          CALL MXTURE(NSMAX+1-KM,1,1,II,-3,.TRUE.,&
           & SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
           & SIHEG2(1,IS02+1,3),ZSPDIV(KM,1),ZSDIV(KM,1))  
          CALL MXTURE(NSMAX+1-KM,1,1,II,2,.FALSE.,&
           & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           & ZSPDIV(KM,1),ZSDIV(KM,1))  
        ENDIF
      ELSEIF (LIMPF) THEN

!                Solve complex pentadiagonal system

!             (first have to transpose right-hand side)
        DO JI=1,II
          DO JN=KM,NSMAX
            ZX(JI,JN)=ZSPDIV(JN,JI)
          ENDDO
        ENDDO
        CALL SIMPLICO(KM,NSMAX,1,1,ZALPHA(KM),ZDENIM(KM),&
         & ZFMINUS(KM+1),ZFPLUS(KM-1),SIVP(1),YDLAP%RLAPDI(0:),&
         & ZBDT2,ZX,ZY)  
!             (now transpose result)
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSDIV(JN,JI)=ZY(JI,JN)
          ENDDO
        ENDDO
      ELSE
!               Adjoint of:
!               [ Inversion of a diagonal system (Helmholtz equation)
!                  --> (DIVprim(t+dt)) ].
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSDIV(JN,JI)=ZSPDIV(JN,JI)/(1.0_JPRB-ZBDT2*SIVP(1)*YDLAP%RLAPDI(JN))
          ENDDO
        ENDDO
      ENDIF

!*      2.2  Computes right-hand side of Helmholtz equation.

!        For implicit Coriolis case, multiply rhs of vorticity equn by INV[J]
!        Careful : LIMPF assumes all n-values are available !

      IF (LIMPF) THEN
!        Add [F] * result to rhs of Helmholtz equation
!        (for adjoint, remember to use transpose of [F] !)

        DO JI=1,II
          DO JN=KM+1,NSMAX
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)+ZFPLUS(JN-1)*ZSDIV(JN-1,JI)
          ENDDO
          DO JN=KM,NSMAX-1
            ZSPVOR(JN,JI)=ZSPVOR(JN,JI)+ZFMINUS(JN+1)*ZSDIV(JN+1,JI)
          ENDDO
        ENDDO
!        (for adjoint, remember to use INV[J*] !)
        IF (KM > 0) THEN
          DO JN=KM,NSMAX
            ZTEMP=ZDENIM(JN)*(ZSPVOR(JN,2)+ZALPHA(JN)*ZSPVOR(JN,1))
            ZSPVOR(JN,1)=ZDENIM(JN)*(ZSPVOR(JN,1)-ZALPHA(JN)*ZSPVOR(JN,2))
            ZSPVOR(JN,2)=ZTEMP
          ENDDO
        ENDIF

      ENDIF

      IF (LSIDG) THEN
        DO JI=1,II
          IF (KM > 0) THEN
            DO JN=KM,NSMAX
              ZSPDIV(JN,JI)=YDLAP%RLAPIN(JN)*ZSDIV(JN,JI)
              ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*ZSDIV(JN,JI)
            ENDDO
          ELSEIF (KM == 0) THEN
            DO JN=KM,NSMAX
              ZSPDIV(JN,JI)=ZSDIV(JN,JI)
              ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*YDLAP%RLAPDI(JN)*ZSDIV(JN,JI)
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JI=1,II
          DO JN=KM,NSMAX
            ZSPDIV(JN,JI)=ZSDIV(JN,JI)
            ZSPSP(JN,JI)=ZSPSP(JN,JI)-ZBDT*YDLAP%RLAPDI(JN)*ZSDIV(JN,JI)
          ENDDO
        ENDDO
      ENDIF

    ENDIF

!     ------------------------------------------------------------------

!*       1.    FINAL MEMORY TRANSFER.
!              ----------------------

    DO JI=1,II
      DO JN=KM,NSMAX
        ISE=YDLAP%NASM0(KM)+(JN-KM)*2+JI-1
        YDSPEC%DIV(1,ISE)=ZSPDIV(JN,JI)
        YDSPEC%VOR(1,ISE)=ZSPVOR(JN,JI)
        YDSPEC%SP(ISE)=ZSPSP(JN,JI)
      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPC2AD',1,ZHOOK_HANDLE)
END SUBROUTINE SPC2AD
