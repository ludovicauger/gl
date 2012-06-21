SUBROUTINE TRANSINV_MDLAD(PSPVOR,PSPDIV,PSPSP,PSPSV,PSPHV,PGP,&
 &LDERR,LDFSCOMP)

!**** *TRANSINV_MDLAD * - Inverse transforms for model (adjoint)

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_MDLAD(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPSP  - spectral surface pressure
!        PSPSV  - spectral passive scalar variables
!        PSPHV  - spectral thermodynamic variables
!        PGP    - gridpoint fields
!        LDERR  - TRUE if derivatives required
!        LDFSCOMP - true if "scientific" computations in fourier space req.

!        Called by TRANSINVHAD


!     Externals.
!     ----------
!     INV_TRANSAD - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25

!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL, NFTHER ,NFPASS ,NSPEC2 ,NFLEVG, &
 &LVOR,LUVDER,LADER,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV

IMPLICIT NONE

REAL_B :: PSPVOR(:,:) ,PSPDIV(:,:)
REAL_B :: PSPSV(:,:,:),PSPHV(:,:,:)
REAL_B :: PSPSP(:)

REAL_B :: PGP(:,:,:)

LOGICAL :: LDERR,LDFSCOMP

! === END OF INTERFACE BLOCK ===

REAL_B :: ZSP(NFLEVL*(NFTHER+NFPASS)+1,NSPEC2),ZDUM
INTEGER_M :: IST,JJ,JBLK,JLEV,JROF,ISTG,J1,J2
INTEGER_M :: IVSETSC(NFLEVG*(NFTHER+NFPASS)+1)  ! V-set for spectral scalar fields
LOGICAL :: LLUVDER,LLVOR,LLSCDERS,LLDIVGP

EXTERNAL FSPGLH

INTERFACE
#include "inv_transad.h"
END INTERFACE

!     ------------------------------------------------------------------

LLUVDER  = LUVDER .AND. LDERR
LLVOR    = LVOR   .AND. LDERR
LLSCDERS = LDERR
LLDIVGP  = LDERR

IVSETSC(1) = NBSETSP
ISTG=2
DO JJ=1,NFPASS
  IVSETSC(ISTG:ISTG+NFLEVG-1) = NBSETLEV(1:NFLEVG)
  ISTG = ISTG+NFLEVG
ENDDO
DO JJ=1,NFTHER
  IVSETSC(ISTG:ISTG+NFLEVG-1) = NBSETLEV(1:NFLEVG)
  ISTG = ISTG+NFLEVG
ENDDO

CALL GSTATS(1039,0)
!$OMP PARALLEL DO PRIVATE(J1,IST,JJ,J2)
DO J1=1,MIN(NSPEC2,SIZE(ZSP,DIM=2))
  IST = 1
  IF(NBSETSP == MYSETV) THEN
    ZSP(IST,J1) = PSPSP(J1)
    IST = IST+1
  ENDIF
  DO JJ=1,NFPASS
    DO J2=1,NFLEVL
      ZSP(IST+J2-1,J1) = PSPSV(J2,J1,JJ)
    ENDDO
    IST = IST+NFLEVL
  ENDDO
  DO JJ=1,NFTHER
    DO J2=1,NFLEVL
      ZSP(IST+J2-1,J1) = PSPHV(J2,J1,JJ)
    ENDDO
    IST = IST+NFLEVL
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1039,1)

IST=1+NFLEVL*(NFPASS+NFTHER)
IF(NBSETSP == MYSETV) IST=IST+1

IST = IST-1
ISTG = ISTG-1

IF(LDFSCOMP) THEN
  CALL INV_TRANSAD(PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSCALAR=ZSP(1:IST,:),&
   LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,&
   LDUVDER=LLUVDER,&
   KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC=IVSETSC(1:ISTG),&
   PGP=PGP,FSPGL_PROC=FSPGLH)
ELSE
  CALL INV_TRANSAD(PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSCALAR=ZSP(1:IST,:),&
   LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,&
   LDUVDER=LLUVDER,&
   KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC=IVSETSC(1:ISTG),&
   PGP=PGP)
ENDIF

CALL GSTATS(1040,0)
!$OMP PARALLEL DO PRIVATE(J1,IST,JJ,J2)
DO J1=1,MIN(NSPEC2,SIZE(ZSP,DIM=2))
  IST = 1
  IF(NBSETSP == MYSETV) THEN
    PSPSP(J1) = ZSP(IST,J1)
    IST = IST+1
  ENDIF
  DO JJ=1,NFPASS
    DO J2=1,NFLEVL
      PSPSV(J2,J1,JJ) = ZSP(IST+J2-1,J1)
    ENDDO
    IST = IST+NFLEVL
  ENDDO
  DO JJ=1,NFTHER
    DO J2=1,NFLEVL
      PSPHV(J2,J1,JJ) = ZSP(IST+J2-1,J1)
    ENDDO
    IST = IST+NFLEVL
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1040,1)


!     ------------------------------------------------------------------

END SUBROUTINE TRANSINV_MDLAD
