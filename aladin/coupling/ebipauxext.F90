SUBROUTINE EBIPAUXEXT

!**** *EBIPAUXEXT* - BIPERIODICIZES AUXILIARY NH FIELD GMVT1(:,:,YT1%MSVDAUX,:)
!      EXTERNALLY (starting from (NPROMA,NGPBLKS) arrays)
!      Easy to extend to other fields to be biper-ed  

!     Purpose.
!     --------
!       Biperiodicization of a gridpoint array with (NPROMA,NGPBLKS) layout 

!**   Interface.
!     ----------
!     CALL EBIPAUXEXT

!     Explicit arguments :
!     --------------------
!      None 

!     Method.
!     -------
!      Going from NPROMA,NGPBLKS layout to NGPTOTG,Biper., Going back 
!     Externals
!     ---------
!      EGATH_GRID,FPBIPER,EDIST_GRID    

!       G. Radnoti 

!     Modifications.
!     --------------
!        Original : 03-09-29
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!-----------------------------------------------------------------------
USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG   ,NDLON   ,NDGLG   ,&
 & NDLUXG   ,NDGUXG  ,NGPBLKS  
USE YOMGEM   , ONLY : NGPTOTG
USE YOMGMV   , ONLY : GMVT1,YT1
IMPLICIT NONE
INTEGER(KIND=JPIM) :: ITO(NFLEVG),IFROM(NFLEVG)
INTEGER(KIND=JPIM) :: JLEV,IFRECV 
REAL(KIND=JPRB) :: ZGP(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPG(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!----------------------------------------------------------------------
INTERFACE
#include "egath_grid.h"
#include "edist_grid.h"
END INTERFACE

#include "fpbiper.intfb.h"

! Copy field to be biper-ed to local

IF (LHOOK) CALL DR_HOOK('EBIPAUXEXT',0,ZHOOK_HANDLE)
ZGP(1:NPROMA,1:NFLEVG,1:NGPBLKS)=GMVT1(1:NPROMA,1:NFLEVG,YT1%MSVDAUX,1:NGPBLKS)

! Prepare for distributed biper.: distribution is field-wise (vertical), 
! quasi-equal no. of fields on each of the NPROC processors 

DO JLEV=1,NFLEVG
  ITO(JLEV)=1+MOD(JLEV-1,NPROC)
ENDDO
IFRECV=0
DO JLEV=1,NFLEVG
  IF(ITO(JLEV) == MYPROC) IFRECV = IFRECV+1
ENDDO

! going from (NPROMA,NFLEVG,NGPBLKS) to (NGPTOTG,IFRCV) distribution 

ALLOCATE(ZGPG(NGPTOTG,IFRECV))
CALL EGATH_GRID(PGPG=ZGPG,KPROMA=NPROMA,KFGATHG=NFLEVG,KTO=ITO,PGP=ZGP)

! Biperiodicization (if the PE has any field to treat) 

IF (IFRECV > 0) THEN
  CALL FPBIPER(NDLUXG,NDGUXG,NDLON,NDGLG,IFRECV,NGPTOTG,ZGPG)
ENDIF

! going back from (NGPTOTG,IFRCV) to (NPROMA,NFLEVG,NGPBLKS) distribution 

IFROM=ITO
CALL EDIST_GRID(PGPG=ZGPG,KPROMA=NPROMA,KFDISTG=NFLEVG,KFROM=IFROM,PGP=ZGP)

! Copy biper-ed filed to GMV

GMVT1(1:NPROMA,1:NFLEVG,YT1%MSVDAUX,1:NGPBLKS)=ZGP(1:NPROMA,1:NFLEVG,1:NGPBLKS)
DEALLOCATE(ZGPG)
IF (LHOOK) CALL DR_HOOK('EBIPAUXEXT',1,ZHOOK_HANDLE)
END SUBROUTINE EBIPAUXEXT
