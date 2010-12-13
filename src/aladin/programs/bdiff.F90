PROGRAM BDIFF

!     ----------------------------------------------------------------------
!**** *BDIFF * - Generate forecast differences for background error computation

!     Purpose.
!     --------
!     Generate forecast differences for background error computation both for 
!     ALADIN (q in SP space) or AROME (q in GP space). Also an option is present 
!     to zero out the forecast differences in the E-zone using the same relaxation
!     as in SUEVARGP. This is important for large E-zones where the artificial 
!     biperiodic fields affect too much the background error statistics.

!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!     After the geometrical setup the forecast files are read as LBC files, which includes 
!     the U,V-->VOR,DIV transform. If q in GP space is present (case of AROME so far), the 
!     direct FFT is called to get it in SP space. After having each field in SP space the 
!     difference of the 2 files is done. Then if you want to zero out your E-zone differences 
!     (L_ZERO_EZONE), SUVERAGP is called to define the relaxation function in rim zone (for 
!     more see SUEVARGP). After that, each variable is transformed to GP space (with the inverse 
!     FFT) and relaxed to zero through the rim zone and all over the E-zone. After the relaxation 
!     the variables are transformed back to SP space (direct FFT).
!     Note that this program works only on 1 PE, which could be improved in the future. Everything 
!     is given for the parallel computation except writing out the files

!     Externals.
!     ----------
!      SU0YOMA
!      SU0YOMB
!      ELSIRF
!      SUEVARGP
!      EINV_TANS
!      EDIR_TANS
!      ESPEREE
!      EREESPE

!     Reference.
!     ----------

!     Author.
!     -------
!     Gergely Boloni

!     Modifications.
!     --------------
!     Original : 30-11-2010


USE PARKIND1    ,ONLY : JPIM     ,JPRB
USE YOMDIM      , ONLY : NSPEC2   ,NFLEVL    ,&
                  &NS3D     ,NS2D     ,NPROMA   ,NGPBLKS
USE YOMSP       , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
                  &SPSP     ,SPA2     ,SPA3         ,SPUB     ,SPVB
USE YOMGEM      , ONLY : NGPTOT
USE YEMVARGP    , ONLY : GVARGP
USE YOMCT0      , ONLY : NPROC
USE YEMCT0      , ONLY : L_ZERO_EZONE
USE YOMGFL      , ONLY : GFL
USE YOM_YGFL    , ONLY : YQ
USE YOMLUN      , ONLY : NULOUT
USE YOMHOOK     , ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JLEV, JBLK, JROF, IEND, JKGLO
REAL(KIND=JPRB), ALLOCATABLE :: ZPA3(:,:,:), ZPA2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPUB(:), ZPVB(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPDIV(:,:,:), ZGPVOR(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPT(:,:,:), ZGPQ(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPSP(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE

#include "su0yoma.intfb.h"
#include "su0yomb.intfb.h"
#include "suevargp.intfb.h"
#include "elsirf.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "spnorm.intfb.h"
#include "couplo4_inimpi.intfb.h"
#include "couplo4_endmpi.intfb.h"

! OASIS4 interface has to be initialized before any DR_HOOK call.
CALL COUPLO4_INIMPI
IF (LHOOK) CALL DR_HOOK('BDIFF',0,ZHOOK_HANDLE)

! call setups to get the geometry initialized
CALL SU0YOMA
CALL SU0YOMB

WRITE(NULOUT,*)  'BDIFF : Compute background error differences'
! check no. of procs (so far it works only on single proc)
IF(NPROC/=1) THEN
  WRITE(NULOUT,*) 'STOP!!! BDIFF WORKS ONLY ON 1 PROC SO FAR!!!'
  WRITE(NULOUT,*) 'NPROC=' ,NPROC
  STOP
ENDIF

ALLOCATE (ZPA3(NFLEVL,NSPEC2,NS3D))
ALLOCATE (ZPA2(NSPEC2,NS2D))
ALLOCATE (ZPUB(NFLEVL))
ALLOCATE (ZPVB(NFLEVL))
ALLOCATE (ZGPDIV(NPROMA,NFLEVL,NGPBLKS))
ALLOCATE (ZGPVOR(NPROMA,NFLEVL,NGPBLKS))
ALLOCATE (ZGPT(NPROMA,NFLEVL,NGPBLKS))
ALLOCATE (ZGPQ(NPROMA,NFLEVL,NGPBLKS))
ALLOCATE (ZGPSP(NGPTOT))

! read file 1
CALL ELSIRF(1,.FALSE.)

! transform grid point q to spectral (in case of AROME)
WRITE(NULOUT,*) 'BDIFF: YQ%LGP=', YQ%LGP
WRITE(NULOUT,*) 'BDIFF: YQ%LSP=', YQ%LSP
IF (YQ%LGP) THEN
        WRITE(NULOUT,*)  'BDIFF : Q PG TO SP : NSPEC2 =',NSPEC2
        CALL FLUSH(NULOUT)
        CALL EDIR_TRANS(PSPSCALAR=SPQ,KPROMA=NPROMA,PGP=GFL(:,:,YQ%MP,:))
        CALL SPNORM(0)
ENDIF

! store
ZPA3(:,:,:)=SPA3(:,:,:)
ZPUB(:)=SPUB(:)
ZPVB(:)=SPVB(:)
ZPA2(:,:)=SPA2(:,:)

! read file 2
CALL ELSIRF(2,.FALSE.)

! transform grid point q to spectral (in case of AROME)
IF (YQ%LGP) THEN
        WRITE(NULOUT,*)  'BDIFF : Q PG TO SP : NSPEC2 =',NSPEC2
        CALL FLUSH(NULOUT)
        CALL EDIR_TRANS(PSPSCALAR=SPQ,KPROMA=NPROMA,PGP=GFL(:,:,YQ%MP,:))
        CALL SPNORM(0)
ENDIF

! make the difference
SPA3(:,:,:)=SPA3(:,:,:)-ZPA3(:,:,:)
SPUB(:)=SPUB(:)-ZPUB(:)
SPVB(:)=SPVB(:)-ZPVB(:)
SPA2(:,:)=SPA2(:,:)-ZPA2(:,:)

IF (L_ZERO_EZONE) THEN

   ! get the GVARGP relaxation array
   CALL SUEVARGP

   ! Transform to GP space and do the relaxation
   ! vorticity
   CALL EINV_TRANS(PSPSCALAR=SPVOR,KPROMA=NPROMA,PGP=ZGPVOR)
   DO JLEV=1,NFLEVL
      DO JKGLO=1,NGPTOT,NPROMA
         JBLK=(JKGLO-1)/NPROMA+1
         IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         DO JROF=1,IEND
            ZGPVOR(JROF,JLEV,JBLK)=ZGPVOR(JROF,JLEV,JBLK)*(1.0_JPRB-GVARGP(JKGLO+JROF-1))
         ENDDO
      ENDDO
   ENDDO
   CALL EDIR_TRANS(PSPSCALAR=SPVOR,KPROMA=NPROMA,PGP=ZGPVOR)

   ! divergence
   CALL EINV_TRANS(PSPSCALAR=SPDIV,KPROMA=NPROMA,PGP=ZGPDIV)
   DO JLEV=1,NFLEVL
      DO JKGLO=1,NGPTOT,NPROMA
         JBLK=(JKGLO-1)/NPROMA+1
         IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         DO JROF=1,IEND
            ZGPDIV(JROF,JLEV,JBLK)=ZGPDIV(JROF,JLEV,JBLK)*(1.0_JPRB-GVARGP(JKGLO+JROF-1))
         ENDDO
      ENDDO
   ENDDO
   CALL EDIR_TRANS(PSPSCALAR=SPDIV,KPROMA=NPROMA,PGP=ZGPDIV)

   ! temperature
   CALL EINV_TRANS(PSPSCALAR=SPT,KPROMA=NPROMA,PGP=ZGPT)
   DO JLEV=1,NFLEVL
      DO JKGLO=1,NGPTOT,NPROMA
         JBLK=(JKGLO-1)/NPROMA+1
         IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         DO JROF=1,IEND
            ZGPT(JROF,JLEV,JBLK)=ZGPT(JROF,JLEV,JBLK)*(1.0_JPRB-GVARGP(JKGLO+JROF-1))
         ENDDO
      ENDDO
   ENDDO
   CALL EDIR_TRANS(PSPSCALAR=SPT,KPROMA=NPROMA,PGP=ZGPT)

   ! specific humidity
   CALL EINV_TRANS(PSPSCALAR=SPQ,KPROMA=NPROMA,PGP=ZGPQ)
   DO JLEV=1,NFLEVL
      DO JKGLO=1,NGPTOT,NPROMA
         JBLK=(JKGLO-1)/NPROMA+1
         IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
         DO JROF=1,IEND
            ZGPQ(JROF,JLEV,JBLK)=ZGPQ(JROF,JLEV,JBLK)*(1.0_JPRB-GVARGP(JKGLO+JROF-1))
         ENDDO
      ENDDO
   ENDDO
   CALL EDIR_TRANS(PSPSCALAR=SPQ,KPROMA=NPROMA,PGP=ZGPQ)

   ! surface pressure
   CALL ESPEREE(1,1,SPSP,ZGPSP)
   DO JROF=1,NGPTOT
      ZGPSP(JROF)=ZGPSP(JROF)*(1.0_JPRB-GVARGP(JROF))
   ENDDO
   CALL EREESPE(1,1,SPSP,ZGPSP)

   ! write differences with zero E-zone
   OPEN(UNIT=96,FORM='UNFORMATTED')
   DO JLEV=1,NFLEVL
     WRITE(96) SPVOR(JLEV,1:NSPEC2)
     WRITE(96) SPDIV(JLEV,1:NSPEC2)
     WRITE(96) SPT(JLEV,1:NSPEC2)
     WRITE(96) SPQ(JLEV,1:NSPEC2)
   ENDDO
   WRITE(96) SPSP(1:NSPEC2)
   WRITE(96) SPUB(1:NFLEVL)
   WRITE(96) SPVB(1:NFLEVL)
   CLOSE(96)

ELSE

   ! write differences without change
   OPEN(UNIT=95,FORM='UNFORMATTED')
   DO JLEV=1,NFLEVL
     WRITE(95) SPVOR(JLEV,1:NSPEC2)
     WRITE(95) SPDIV(JLEV,1:NSPEC2)
     WRITE(95) SPT(JLEV,1:NSPEC2)
     WRITE(95) SPQ(JLEV,1:NSPEC2)
   ENDDO
   WRITE(95) SPSP(1:NSPEC2)
   WRITE(95) SPUB(1:NFLEVL)
   WRITE(95) SPVB(1:NFLEVL)
   CLOSE(95)

ENDIF

IF (LHOOK) CALL DR_HOOK('BDIFF',1,ZHOOK_HANDLE)
! OASIS4 interface has to be finalised after last DR_HOOK call.
CALL COUPLO4_ENDMPI

END PROGRAM BDIFF
