SUBROUTINE LCHTFLT(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3XX,PGP2XX,PGP3YY,PGP2YY,PGP3XY,PGP2XY,PGP3XM4,PGP2XM4,PGP3YM4,PGP2YM4,&
     & LDUSETRUNCS,PTRUNC3XX,PTRUNC2XX,PTRUNC3YY,PTRUNC2YY)
!-----------------------------------------------------------------------
!*** *LCHTFLT* ***
!
!   Purpose.
!   --------
!      Spectral filtering of grid-point LCH tensor components
! 
!   Interface.
!   ----------
!      CALL LCHTFLT(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3XX,PGP2XX,PGP3YY,PGP2YY,PGP3XY,PGP2XY,PGP3XM4,PGP2XM4,PGP3YM4,PGP2YM4)
! 
!   Explicit arguments : 
!   --------------------  
!      YDGEOMETRY : geometry type   
!      K3D : number of 3D variables
!      K2D : number of 2D variables 
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices        
!      PGP3XX : 3D LCH tensor, XX-component
!      PGP2XX : 2D LCH tensor, XX-component
!      PGP3YY : 3D LCH tensor, YY-component
!      PGP2YY : 2D LCH tensor, YY-component
!      PGP3XY : 3D LCH tensor, XY-component
!      PGP2XY : 2D LCH tensor, XY-component
!      PGP3XM4 : 3D LCH tensor, XX-component, fourth-order moment (optional)
!      PGP2XM4 : 2D LCH tensor, XX-component, fourth-order moment (optional)
!      PGP3YM4 : 3D LCH tensor, YY-component, fourth-order moment (optional)
!      PGP2YM4 : 2D LCH tensor, YY-component, fourth-order moment (optional)
!      optional: truncations PTRUNC3XX,PTRUNC2XX,PTRUNC3YY,PTRUNC2YY
!
!   Reference.
!   ----------
!      Ménétrier PhD, 2014
!
!   Author.
!   -------
!      Benjamin Ménétrier
! 
!   Modifications.
!   --------------
!      Original   15-04-17
!                 2015-06-03 Yann Michel: force truncation if necessary
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP0,   ONLY : MYPROC
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(INOUT) :: KGRB3(:)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KGRB2(:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP3XX(:,:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP2XX(:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP3YY(:,:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP2YY(:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP3XY(:,:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP2XY(:,:,:)
REAL(KIND=JPRB),INTENT(IN) :: PGP3XM4(:,:,:,:)
REAL(KIND=JPRB),INTENT(IN) :: PGP2XM4(:,:,:)
REAL(KIND=JPRB),INTENT(IN) :: PGP3YM4(:,:,:,:)
REAL(KIND=JPRB),INTENT(IN) :: PGP2YM4(:,:,:)
LOGICAL,        INTENT(IN) :: LDUSETRUNCS
REAL(KIND=JPRB), OPTIONAL, INTENT(INOUT) :: PTRUNC3XX(:,:), &
     & PTRUNC2XX(:),PTRUNC3YY(:,:), PTRUNC2YY(:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1, ITERS_DICHOTOMY=20
INTEGER(KIND=JPIM) :: IVAR, ILEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB),ALLOCATABLE :: ZTRUNC3XX(:,:), ZTRUNC2XX(:), &
       & ZTRUNC3YY(:,:), ZTRUNC2YY(:), &
       & ZTRUNC3XY(:,:), ZTRUNC2XY(:)
LOGICAL :: LLPRESENT
!-----------------------------------------------------------------------
#include "trunc_read.intfb.h"
#include "varflt_crt.intfb.h"
#include "varflt_trunc.intfb.h"
#include "abor1.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LCHTFLT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NMEMBERS=>JB_STRUCT%WJBCONF%N_BGMEMBERS)
!-----------------------------------------------------------------------
!* Test if use truncations but not provided
LLPRESENT = PRESENT(PTRUNC3XX) .AND. PRESENT(PTRUNC3YY) .AND. PRESENT(PTRUNC2XX) .AND. PRESENT(PTRUNC2YY)
IF (LDUSETRUNCS .AND. .NOT. LLPRESENT) CALL ABOR1("LCHTFLT:: truncations are not provided")

!* Allocation
ALLOCATE(ZTRUNC3XX(NFLEVG,K3D))
ALLOCATE(ZTRUNC2XX(K2D))
ALLOCATE(ZTRUNC3YY(NFLEVG,K3D))
ALLOCATE(ZTRUNC2YY(K2D))
ALLOCATE(ZTRUNC3XY(NFLEVG,K3D))
ALLOCATE(ZTRUNC2XY(K2D))

IF (.NOT.JB_STRUCT%CONFIG%LFLTBGCALC_CRT) THEN
   WRITE(NULOUT,*) 'LCHTFLT:: WILL LOAD PRECOMPUTED FILTERING TRUNCATIONS'
   !* Loading of precomputed filtering truncations
   CALL TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,'trunc_obj',ZTRUNC3XX,ZTRUNC2XX)
   CALL TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,'trunc_obj',ZTRUNC3YY,ZTRUNC2YY)
   CALL TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,'trunc_obj',ZTRUNC3XY,ZTRUNC2XY)
ELSEIF (LDUSETRUNCS) THEN
   WRITE(NULOUT,*) 'LCHTFLT:: WILL USE PROVIDED TRUNCATIONS'
   ZTRUNC3XX=PTRUNC3XX
   ZTRUNC3YY=PTRUNC3YY
   ZTRUNC2XX=PTRUNC2XX
   ZTRUNC2YY=PTRUNC2YY
ELSE
   WRITE(NULOUT,*) 'LCHTFLT:: WILL COMPUTE FILTERING TRUNCATIONS'
ENDIF

!* Normalize off-diagonal component
!PGP3XY = PGP3XY/SQRT(PGP3XX*PGP3YY)
!PGP2XY = PGP2XY/SQRT(PGP2XX*PGP2YY)
PGP3XY = PGP3XY/SQRT(MAX(TINY(1.0_JPRB),PGP3XX*PGP3YY))
PGP2XY = PGP2XY/SQRT(MAX(TINY(1.0_JPRB),PGP2XX*PGP2YY))

!* 3D variables
DO IVAR=1,K3D
   IF(MYPROC==IOMASTER .AND. .NOT. LDUSETRUNCS) WRITE(NULOUT,*) '3D variables truncations for ',KGRB3(IVAR)
   DO ILEV=1,NFLEVG
      !* Diagonal components
      IF (JB_STRUCT%CONFIG%LFLTBGCALC_CRT .AND. .NOT. LDUSETRUNCS) THEN
         !* On the fly filtering with Benjamin Ménétrier's method
         IF (JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
            !* Gaussian case
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3XX(:,ILEV,IVAR,:),ZTRUNC3XX(ILEV,IVAR))
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3YY(:,ILEV,IVAR,:),ZTRUNC3YY(ILEV,IVAR))
         ELSE
            !* Non-Gaussian case
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3XX(:,ILEV,IVAR,:),ZTRUNC3XX(ILEV,IVAR), &
                          & PGPM4=PGP3XM4(:,ILEV,IVAR,:))
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3YY(:,ILEV,IVAR,:),ZTRUNC3YY(ILEV,IVAR), &
                          & PGPM4=PGP3YM4(:,ILEV,IVAR,:))
         ENDIF
      ELSE
         !* Filtering with precomputed truncations
         CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC3XX(ILEV,IVAR),PGP3XX(:,ILEV,IVAR,:))
         CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC3YY(ILEV,IVAR),PGP3YY(:,ILEV,IVAR,:))
      ENDIF

      !* Off-diagonal component
      ZTRUNC3XY(ILEV,IVAR)=SQRT(ZTRUNC3XX(ILEV,IVAR)*ZTRUNC3YY(ILEV,IVAR))
      CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC3XY(ILEV,IVAR),PGP3XY(:,ILEV,IVAR,:))

      !* Write to listing so that you can build your own climatological truncation file
      IF(MYPROC==IOMASTER .AND. .NOT. LDUSETRUNCS) THEN
         WRITE(NULOUT,*) '  lev=',ILEV,' truncs=',ZTRUNC3XX(ILEV,IVAR),ZTRUNC3YY(ILEV,IVAR)!,ZTRUNC3XY(ILEV,IVAR)
      ENDIF
   ENDDO
ENDDO

!* 2D variables
DO IVAR=1,K2D
   IF(MYPROC==IOMASTER .AND. .NOT. LDUSETRUNCS) WRITE(NULOUT,*) '2D variables truncations for ',KGRB2(IVAR)
   IF (JB_STRUCT%CONFIG%LFLTBGCALC_CRT .AND. .NOT. LDUSETRUNCS) THEN
      !* On the fly filtering with Benjamin Ménétrier's method
      IF (JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
         !* Gaussian case
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2XX(:,IVAR,:),ZTRUNC2XX(IVAR))
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2YY(:,IVAR,:),ZTRUNC2YY(IVAR))
      ELSE
         !* Non-Gaussian case
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2XX(:,IVAR,:),ZTRUNC2XX(IVAR), &
                       & PGPM4=PGP2XM4(:,IVAR,:))
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2YY(:,IVAR,:),ZTRUNC2YY(IVAR), &
                       & PGPM4=PGP2YM4(:,IVAR,:))
      ENDIF
   ELSE
      !* Filtering with precomputed truncations
      CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC2XX(IVAR),PGP2XX(:,IVAR,:))
      CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC2YY(IVAR),PGP2YY(:,IVAR,:))
   ENDIF

   !* Off-diagonal component
   ZTRUNC2XY(IVAR)=SQRT(ZTRUNC2XX(IVAR)*ZTRUNC2YY(IVAR))
   CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC2XY(IVAR),PGP2XY(:,IVAR,:))

   !* Write to listing so that you can build your own climatological truncation file
   IF(MYPROC==IOMASTER .AND. .NOT. LDUSETRUNCS) THEN
      WRITE(NULOUT,*) '  truncs=',ZTRUNC2XX(IVAR),ZTRUNC2YY(IVAR)!,ZTRUNC2XY(IVAR)
   ENDIF
ENDDO

!* Check that off-diagonal coefficients are between -1 and 1 (they should be if the filtering function were positive)
PGP3XY = MAX(MIN(PGP3XY,1.0_JPRB),-1.0_JPRB)
PGP2XY = MAX(MIN(PGP2XY,1.0_JPRB),-1.0_JPRB)

!* Rebuild off-diagonal component
!PGP3XY = PGP3XY*SQRT(PGP3XX*PGP3YY)
!PGP2XY = PGP2XY*SQRT(PGP2XX*PGP2YY)
PGP3XY = PGP3XY*SQRT(MAX(TINY(1.0_JPRB),PGP3XX*PGP3YY))
PGP2XY = PGP2XY*SQRT(MAX(TINY(1.0_JPRB),PGP2XX*PGP2YY))

!* Return truncations if requested
IF (LLPRESENT) THEN
   PTRUNC3XX=ZTRUNC3XX
   PTRUNC3YY=ZTRUNC3YY
   PTRUNC2XX=ZTRUNC2XX
   PTRUNC2YY=ZTRUNC2YY
ENDIF

!* Release memory
DEALLOCATE(ZTRUNC3XX)
DEALLOCATE(ZTRUNC2XX)
DEALLOCATE(ZTRUNC3YY)
DEALLOCATE(ZTRUNC2YY)
DEALLOCATE(ZTRUNC3XY)
DEALLOCATE(ZTRUNC2XY)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LCHTFLT',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE LCHTFLT
