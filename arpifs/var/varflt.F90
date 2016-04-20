SUBROUTINE VARFLT(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3VAR,PGP2VAR,PGP3M4,PGP2M4)
!-----------------------------------------------------------------------
!*** *VARFLT* ***
!
!   Purpose.
!   --------
!      Spectral filtering of grid-point variance
! 
!   Interface.
!   ----------
!      CALL VARFLT(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP2VAR,PGP3VAR,PGP2M4,PGP3M4)
! 
!   Explicit arguments : 
!   -------------------- 
!      YDGEOMETRY : geometry type  
!      K3D : number of 3D variables
!      K2D : number of 2D variables 
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices          
!      PGP3VAR : 3D variance (in grid-point space) to filter
!      PGP2VAR : 2D variance (in grid-point space) to filter
!      PGP3M4 : 3D fourth-order moment (optional)
!      PGP2M4 : 2D fourth-order moment (optional)
!
!   Reference.
!   ----------
!      Ménétrier et. al. MWR 2015 Part I
!      Raynaud et al. QJRMS 2009
!
!   Author.
!   -------
!      Benjamin Ménétrier and Yann Michel
! 
!   Modifications.
!   --------------
!      Original   15-04-17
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
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(:)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(:)
REAL(KIND=JPRB), INTENT(INOUT)   :: PGP3VAR(:,:,:,:)
REAL(KIND=JPRB), INTENT(INOUT)   :: PGP2VAR(:,:,:)
REAL(KIND=JPRB), INTENT(IN)   :: PGP3M4(:,:,:,:)
REAL(KIND=JPRB), INTENT(IN)   :: PGP2M4(:,:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1, ITERS_DICHOTOMY=20
INTEGER(KIND=JPIM) :: IVAR, ILEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB),ALLOCATABLE :: ZTRUNC3(:,:),ZTRUNC2(:)
!-----------------------------------------------------------------------
#include "trunc_read.intfb.h"
#include "varflt_crt.intfb.h"
#include "varflt_trunc.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VARFLT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NMEMBERS=>JB_STRUCT%WJBCONF%N_BGMEMBERS)
!-----------------------------------------------------------------------
!* Allocation
ALLOCATE(ZTRUNC3(NFLEVG,K3D))
ALLOCATE(ZTRUNC2(K2D))

IF (.NOT.JB_STRUCT%CONFIG%LFLTBGCALC_CRT) THEN
  !* Loading of precomputed filtering truncations
   CALL TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,'trunc_obj',ZTRUNC3,ZTRUNC2)
ENDIF

!* 3D variables
DO IVAR=1,K3D
   IF(MYPROC==IOMASTER) WRITE(NULOUT,*) '3D variables truncations for ',KGRB3(IVAR)
   DO ILEV=1,NFLEVG
      IF (JB_STRUCT%CONFIG%LFLTBGCALC_CRT) THEN
         !* On the fly filtering with Benjamin Ménétrier's method
         IF (JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
            !* Gaussian case
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3VAR(:,ILEV,IVAR,:),ZTRUNC3(ILEV,IVAR),LDNSMAXT=.TRUE.)
         ELSE
            !* Non-Gaussian case
            CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP3VAR(:,ILEV,IVAR,:),ZTRUNC3(ILEV,IVAR), &
                          & PGPM4=PGP3M4(:,ILEV,IVAR,:),LDNSMAXT=.TRUE.)
         ENDIF
      ELSE
         !* Filtering with precomputed truncations
         CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC3(ILEV,IVAR),PGP3VAR(:,ILEV,IVAR,:))
      ENDIF
      !* Write to listing so that you can build your own climatological truncation file
      IF(MYPROC==IOMASTER) THEN
         WRITE(NULOUT,*) '  lev=',ILEV,' trunc=',ZTRUNC3(ILEV,IVAR)
      ENDIF
   ENDDO
ENDDO

!* 2D variables
DO IVAR=1,K2D
   IF(MYPROC==IOMASTER) WRITE(NULOUT,*) '2D variables truncations for ',KGRB2(IVAR)
   IF (JB_STRUCT%CONFIG%LFLTBGCALC_CRT) THEN
      !* On the fly filtering with Benjamin Ménétrier's method
      IF (JB_STRUCT%CONFIG%LFLTBGCALC_GAUSS) THEN
         !* Gaussian case
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2VAR(:,IVAR,:),ZTRUNC2(IVAR),LDNSMAXT=.TRUE.)
      ELSE
          !* Non-Gaussian case
         CALL VARFLT_CRT(YDGEOMETRY,NMEMBERS,ITERS_DICHOTOMY,PGP2VAR(:,IVAR,:),ZTRUNC2(IVAR), &
                       & PGPM4=PGP2M4(:,IVAR,:),LDNSMAXT=.TRUE.)
      ENDIF
   ELSE
      !* Filtering with precomputed truncations
      CALL VARFLT_TRUNC(YDGEOMETRY,ZTRUNC2(IVAR),PGP2VAR(:,IVAR,:))
   ENDIF
   !* Write to listing so that you can build your own climatological truncation file
   IF(MYPROC==IOMASTER) THEN
      WRITE(NULOUT,*) '  trunc=',ZTRUNC2(IVAR)
   ENDIF
ENDDO

!* Release memory
DEALLOCATE(ZTRUNC3)
DEALLOCATE(ZTRUNC2)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VARFLT',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE VARFLT
