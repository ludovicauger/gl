SUBROUTINE SUSPLOC(YDGEOMETRY,NMEMBERS)
  !
  !**** *SUSPLOC*
  !
  !     Purpose. Set up the localization
  !     --------
  !
  !     Interface. CALL SUSPLOC
  !     ----------
  !   Author:
  !   -------
  !      Y. Michel, MF, June 2018
  !
  !     ------------------------------------------------------------------
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOMCVA   , ONLY : CVA_DATA
  USE YOMCST   , ONLY : RATM,RPI
  USE YOMVERT, ONLY : VP00
  USE YOM_PLL_RECF, ONLY : MPI3D
  USE YOMTAG   , ONLY : MTAGFCE
  USE YOMMP0   , ONLY : MYSETV, MYSETW, NPRCIDS, NPROC, NPRTRW
  USE YOMENSCOV, ONLY : SP_LOC,LAPPLY_LOC_VERT,LAPPLY_LOC_HORZ,LENSPERT2ONE,&
       & HORZ_LOC,VERT_LOC
  USE MPL_MODULE,ONLY : MPL_SEND, MPL_RECV
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !* arguments
  TYPE(GEOMETRY),          INTENT(INOUT) :: YDGEOMETRY
  INTEGER(KIND=JPIM),          INTENT(IN) :: NMEMBERS
  !     ------------------------------------------------------------------
  LOGICAL :: LLEVI,LLEVN,LLEVZ

  INTEGER(KIND=JPIM) :: IMEMBER, JLEV, NFLEVGP1,J1,J2,JGL
  INTEGER(KIND=JPIM) :: JN,JM,II,JPROC,ISEND,IRECV,IMSGLEN,IBFLEN,ITAG,ISENDSETA
  INTEGER(KIND=JPIM) :: JKSTAR,ILEV
  INTEGER(KIND=JPIM), PARAMETER :: ILEVCHK=60
  INTEGER(KIND=JPIM), EXTERNAL :: MYSENDSET, MYRECVSET

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  REAL(KIND=JPRB) :: ZLENH, ZLENV, Z
  REAL(KIND=JPRB) :: ZLOC(YDGEOMETRY%YRDIM%NDLON,YDGEOMETRY%YRDIM%NDGLG), ZZLOC(YDGEOMETRY%YRGEM%NGPTOT)
  REAL(KIND=JPRB) :: ZZLOCSP(YDGEOMETRY%YRDIM%NSPEC2)
  REAL(KIND=JPRB), ALLOCATABLE :: ZLOGP(:)
  !-----------------------------------------------------------------------
#include "abor1.intfb.h"
#include "efill_isotropic.intfb.h"
#include "eigenmd.intfb.h"
#include "ereespe.intfb.h"
#include "set2pe.intfb.h"
#include "fkstar.func.h"
  !-----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('SUSPLOC',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDMP=>YDGEOMETRY%YRMP,&
       & YDSTA=>YDGEOMETRY%YRSTA,YDGEM=>YDGEOMETRY%YRGEM)
  ASSOCIATE(NPROMA=>YDDIM%NPROMA, NGPBLKS=>YDDIM%NGPBLKS,&
       & NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D,&
       & NFLEVG=>YDDIMV%NFLEVG,&
       & EDELX=>YDGEOMETRY%YREGEO%EDELX, EDELY=>YDGEOMETRY%YREGEO%EDELY,&
       & NDGLG=>YDDIM%NDGLG,NDLON=>YDDIM%NDLON,NPROCM=>YDMP%NPROCM,&
       & NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX,NGPTOT=>YDGEM%NGPTOT,&
       & STPRE=>YDSTA%STPRE,YDVAB=>YDGEOMETRY%YRVAB,&
       & YDLAP=>YDGEOMETRY%YRLAP,YDLEP=>YDGEOMETRY%YRELAP)
    !     ------------------------------------------------------------------
  WRITE(NULOUT,*) "====> SUSPLOC"
  !     ------------------------------------------------------------------
  NFLEVGP1=NFLEVG+1
  !     ------------------------------------------------------------------
  ALLOCATE (SP_LOC%NORM(NFLEVGP1))
  SP_LOC%NORM(:) = 1.0_JPRB
  ALLOCATE (SP_LOC%NORM_SQRT(NFLEVGP1))
  SP_LOC%NORM_SQRT(:) = 1.0_JPRB
  ALLOCATE (SP_LOC%EVALS(NFLEVGP1))
  ALLOCATE (SP_LOC%EVECS(NFLEVGP1,NFLEVGP1))
  ALLOCATE (SP_LOC%VLOCOR(NFLEVGP1,NFLEVGP1))
  ALLOCATE (ZLOGP(NFLEVGP1))
  !     ------------------------------------------------------------------
  !* VERTICAL PART
  !     ------------------------------------------------------------------
  WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_SPVERT"
  ! LOGP APPROACH
  WRITE(NULOUT,*) 'WILL USE LOGP LEVELS'
  DO J1=1,NFLEVG
     ZLOGP(J1) = LOG(STPRE(J1))
  ENDDO
  ZLOGP(NFLEVGP1)=LOG(VP00)
  WRITE(NULOUT,*) "=> Values with level ",ILEVCHK," (lev,logP,VLOCOR)"
  DO J1=1,NFLEVGP1
     DO J2=1,NFLEVGP1
        Z = REAL(ABS(ZLOGP(J2)-ZLOGP(J1)), JPRB)
        CALL GASPARI_COHN(Z, VERT_LOC, SP_LOC%VLOCOR(J1,J2))
     ENDDO
     WRITE(NULOUT,*) J1,ZLOGP(J1),SP_LOC%VLOCOR(J1,ILEVCHK)
  ENDDO

  ! Load Eigenvalues and eigenvectors correl matrices into arrays
  CALL EIGENMD(SP_LOC%VLOCOR,SP_LOC%EVECS,SP_LOC%EVALS,NFLEVGP1,LLEVI,LLEVN,LLEVZ)

  ! REGULARIZE MATRIX TO MAKE IT POSITIVE (AT LEAST)
  SP_LOC%EVALS = SQRT(MAX(0.0_JPRB,SP_LOC%EVALS))
  WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_SPVERT"
  !     ------------------------------------------------------------------
  !* HORIZONTAL PART
  !     ------------------------------------------------------------------
  WRITE(NULOUT,*) "===> ELOCALIZATION_SETUP_SPHORZ"

  ALLOCATE(SP_LOC%HLOCOR(0:NSMAX,NFLEVGP1))
  SP_LOC%HLOCOR = 0.0_JPRB
  ZLOC = 0.0_JPRB
  ZZLOC= 0.0_JPRB

  DO ILEV=1,NFLEVGP1
     ! Localization function defined up to NDGLG/2 to ensure
     ! correct bi-periodisation in EFILL_ISOTROPIC
     DO JGL=1,NDGLG/2
        Z = REAL(JGL-1_JPIM)*EDELY
        !* square-root is taken into account in spectrum SP_LOC%HLOCOR
        CALL GASPARI_COHN(Z,1000.0_JPRB*HORZ_LOC, ZLOC(1,JGL))
        IF (ILEV.EQ.ILEVCHK) WRITE(NULOUT,*) JGL,ZLOC(1,JGL)
     ENDDO
     ! Make it isotropic
     CALL EFILL_ISOTROPIC(YDGEOMETRY,YDLAP%NVALUE,YDLEP%MVALUE,1,1, &
          &  NDLON,NGPTOT,ZLOC(1,:),ZZLOC,'GP')
     ! Convert to spectral space
     CALL EREESPE(YDGEOMETRY,1,1,ZZLOCSP,ZZLOC)
     IBFLEN=NSMAX+1
     ITAG=MTAGFCE
     ! proc 1 has the full spectrum from 0 to NSMAX locally
     IF (MYSETW==NPROCM(0)) THEN
        II=1
        DO JN=0,NSMAX
           JM=0
           JKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
           SP_LOC%HLOCOR(JKSTAR,ILEV)=SP_LOC%HLOCOR(JKSTAR,ILEV)+ZZLOCSP(II)
           II=II+4
        ENDDO
        ! Ensure positivity
        DO JN=0,NSMAX
           SP_LOC%HLOCOR(JN,ILEV)=MAX(0.0_JPRB,SP_LOC%HLOCOR(JN,ILEV))
           SP_LOC%HLOCOR(JN,ILEV)=SQRT(SP_LOC%HLOCOR(JN,ILEV))
        ENDDO
        ! Send to the others
        DO JPROC=1,NPRTRW-1
           ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JPROC)
           CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
           CALL MPL_SEND(SP_LOC%HLOCOR(:,ILEV),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
                &    CDSTRING='SUSPLOC')
        ENDDO
     ELSE
        CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
        CALL MPL_RECV(SP_LOC%HLOCOR(:,ILEV),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
             &   KOUNT=IMSGLEN,CDSTRING='SUSPLOC')
        IF (IMSGLEN/=IBFLEN) CALL ABOR1('ELOCALIZATION : RECEIVED'//&
             &   ' MESSAGE LENGTH OF WRONG SIZE')
     ENDIF
  ENDDO
  WRITE(NULOUT,*) "<=== ELOCALIZATION_SETUP_SPHORZ"
  !     ------------------------------------------------------------------
  WRITE(NULOUT,*) "<==== SUSPLOC"
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPLOC',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
CONTAINS

SUBROUTINE GASPARI_COHN(Z,LENGTH,ZOUT)
  !**** *GASPARI_COHN*

  !**   INTERFACE.
  !     ----------

  !        *CALL* *GASPARI_COHN(...)*
  !
  !        Z      :
  !        LENGTH : Defined as the Daley's lengthscale L=SQRT(-1/d^2 C/dz^2)|z=0
  !                 Thus, here we have : GC's c = SRQT(10/3) L
  !        ZOUT    :

  !     ------------------------------------------------------------------

REAL(KIND=JPRB) , INTENT(IN)     :: Z
REAL(KIND=JPRB) , INTENT(IN)     :: LENGTH
REAL(KIND=JPRB) , INTENT(INOUT)  :: ZOUT

REAL(KIND=JPRB)    :: ZC,ZDIVC,ZDIVC2,ZDIVC3,ZDIVC4,ZDIVC5

ZC = SQRT(10.0_JPRB/3.0_JPRB) * LENGTH
ZDIVC = Z / ZC
ZDIVC5 = ZDIVC**5
ZDIVC4 = 0.5_JPRB*(ZDIVC**4)
ZDIVC3 = 5.0_JPRB/8.0_JPRB*(ZDIVC**3)
ZDIVC2 = 5.0_JPRB/3.0_JPRB*(ZDIVC**2)

IF (Z .LE. ZC ) THEN
   ZOUT = -0.25_JPRB*ZDIVC5 + ZDIVC4 + ZDIVC3 - ZDIVC2 + 1.0_JPRB
ELSE IF (Z .LE. (2.0_JPRB*ZC) ) THEN
   ZOUT = ZDIVC5/12.0_JPRB - ZDIVC4 + ZDIVC3 + ZDIVC2 -5.0_JPRB*ZDIVC
   ZOUT = ZOUT + 4.0_JPRB - 2.0_JPRB/3.0_JPRB/ZDIVC
ELSE
   ZOUT = 0.0_JPRB
ENDIF

END SUBROUTINE GASPARI_COHN

!     ------------------------------------------------------------------
END SUBROUTINE SUSPLOC
