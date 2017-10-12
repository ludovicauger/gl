SUBROUTINE ESPNHQESI_PRODSKAP(LDONEM,YDGEOMETRY,YDGMV,KDIMV,KDIMH,KSPEC2V,PSPDIVG,PSPPROD)

!**** *ESPNHQESI_PRODSKAP* - Computes spectral coeffs of product S_kap * DIV
!                            LAM model.

!     Purpose.
!     --------
!     Computes spectral coeffs of product S_kap * DIV

!**   Interface.
!     ----------
!        *CALL* *ESPNHQESI_PRODSKAP(...)

!        Explicit arguments :
!        --------------------

!         INPUT:
!          * LDONEM          : cf LLONEM in (E)SPCM.
!          * YDGEOMETRY      : structure containing geometry
!          * YDGMV           : structure containing GMV and GMVS pointers.
!          * KDIMV           : first (vertical) dimension of ZSPDIVG and ZSPPROD.
!          * KDIMH           : second (horizontal) dimension of ZSPDIVG and ZSPPROD.
!          * KSPEC2V         : second dimension of PSPDIVG and PSPPROD
!          * PSPDIVG         : spectral horizontal divergence

!         OUTPUT:
!          * PSPPROD         : output spectral product

!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Karim YESSAD and Fabrice VOITUS
!      Original : March 2017

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE INTDYN_MOD   , ONLY : YYTXYB

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,                   INTENT(IN)    :: LDONEM
TYPE(GEOMETRY),            INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV),                INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),        INTENT(IN)    :: KDIMV
INTEGER(KIND=JPIM),        INTENT(IN)    :: KDIMH
INTEGER(KIND=JPIM),        INTENT(IN)    :: KSPEC2V
REAL(KIND=JPRB),           INTENT(IN)    :: PSPDIVG(YDGEOMETRY%YRDIMV%NFLEVG,KSPEC2V)
REAL(KIND=JPRB),           INTENT(OUT)   :: PSPPROD(YDGEOMETRY%YRDIMV%NFLEVG,KSPEC2V)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGPDIVG(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGPPROD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGPPREH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGPXYB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)

REAL(KIND=JPRB) :: ZSPDIVG(KDIMV,KDIMH)
REAL(KIND=JPRB) :: ZSPPROD(KDIMV,KDIMH)

INTEGER(KIND=JPIM) :: IEND, IST, IBL
INTEGER(KIND=JPIM) :: JKGLO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trstom.intfb.h"
#include "trmtos.intfb.h"
#include "gphpre.intfb.h"
#include "gpskap.intfb.h"
#include "einv_trans.h"
#include "edir_trans.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHQESI_PRODSKAP',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,NRESOL=>YDGEOMETRY%YRDIM%NRESOL,&
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT,&
 & NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV,YRVAB=>YDGEOMETRY%YRVAB)

!     ------------------------------------------------------------------

! * distribution (kspec2v,kflevg) towards (kspec2,kflevl)
CALL TRSTOM(YDGEOMETRY,PSPDIVG=PSPDIVG,PSPDIV=ZSPDIVG,LDFULLM=LDONEM)

! * inverse transforms
CALL EINV_TRANS(PSPSCALAR=ZSPDIVG,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,PGP=ZGPDIVG)

! * grid-point calculations
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,IBL,ZGPPREH,ZGPXYB)
DO JKGLO=1,NGPTOT,NPROMA
  IST =1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  ! * prehyds has been stored in YDGMV%GMVS(.,.,YDGMV%YT9%MPREHYDS,.) in routine GP_MODEL.
  ZGPPREH(IST:IEND,NFLEVG)=YDGMV%GMVS(IST:IEND,YDGMV%YT9%MPREHYDS,IBL)
  ! * compute ZGPXYB
  CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,ZGPPREH,PXYB=ZGPXYB)
  ! * compute S_kap DIV.
  CALL GPSKAP(YDGEOMETRY,.TRUE.,NPROMA,IST,IEND,ZGPXYB,ZGPDIVG(1,1,IBL),ZGPPROD(1,1,IBL))
ENDDO
!$OMP END PARALLEL DO

! * direct transforms
CALL EDIR_TRANS(PSPSCALAR=ZSPPROD,KVSETSC=YDGEOMETRY%YRMP%NBSETLEV, &
 & KRESOL=YDGEOMETRY%YRDIM%NRESOL,KPROMA=YDGEOMETRY%YRDIM%NPROMA,PGP=ZGPPROD)

! * distribution (kspec2,kflevl) towards (kspec2v,kflevg)
CALL TRMTOS(YDGEOMETRY,PSPDIV=ZSPPROD,PSPDIVG=PSPPROD,LDFULLM=LDONEM)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPNHQESI_PRODSKAP',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHQESI_PRODSKAP
