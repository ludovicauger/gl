SUBROUTINE MAXGPFV(PFLD,PMAX)

!**** *MAXGPFV*  - COMPUTE MAXIMUM VALUE OF A GRIDPOINT FIELD

!     PURPOSE.
!     --------
!        COMPUTE MAXIMUM VALUE.

!**   INTERFACE.
!     ----------
!       *CALL* *MAXGPFV*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         PFLD    : FIELD 

!        OUTPUT:
!         PMAX    : MAXIMUM VALUE OF FIELD

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Khatib & J-F Estrade : 04-08-03 No comminication if 1 proc only.
!      M.Hamrud      01-Jul-2006  Revised surface fields
!      K.Yessad (Oct 2009) Use DIWRGRID for DM communications.
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib : 02-Mar-2015 Rewrite
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST

IMPLICIT NONE

REAL(KIND=JPRB) ,INTENT(IN)  :: PFLD(:,:) 
REAL(KIND=JPRB) ,INTENT(OUT) :: PMAX 

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZREALG(:,:), ZREALL(:,:,:)

INTEGER(KIND=JPIM) :: IPROC1, IGPTOTG, IPROMA, IGPBLKS
INTEGER(KIND=JPIM) :: ITO(1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "trans_inq.h"
#include "gath_grid.h"
#include "etrans_inq.h"
#include "egath_grid.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MAXGPFV',0,ZHOOK_HANDLE)
ASSOCIATE(NDGLG=>YRDIM%NDGLG, NDGUNG=>YRDIM%NDGUNG, NDGUXG=>YRDIM%NDGUXG, &
 & NDLUNG=>YRDIM%NDLUNG, NDLUXG=>YRDIM%NDLUXG, NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOTG=>YRGEM%NGPTOTG, NLOENG=>YRGEM%NLOENG)
!     ------------------------------------------------------------------

IPROC1=1
ITO(1)=IPROC1

IPROMA=SIZE(PFLD,DIM=1)
IGPBLKS=SIZE(PFLD,DIM=2)

ALLOCATE(ZREALL(IPROMA,1,IGPBLKS))
ZREALL(:,1,:)=PFLD(:,:)
IF (LELAM) THEN
  CALL ETRANS_INQ(KGPTOTG=IGPTOTG)
  ALLOCATE(ZREALG(IGPTOTG,1))
  CALL EGATH_GRID(PGPG=ZREALG,KPROMA=IPROMA,KFGATHG=1,KTO=ITO,PGP=ZREALL)
ELSE
  CALL TRANS_INQ(KGPTOTG=IGPTOTG)
  ALLOCATE(ZREALG(IGPTOTG,1))
  CALL GATH_GRID(PGPG=ZREALG,KPROMA=IPROMA,KFGATHG=1,KTO=ITO,PGP=ZREALL)
ENDIF
DEALLOCATE(ZREALL)

IF (MYPROC==IPROC1) THEN
  PMAX=MAXVAL(ZREALG)
  DEALLOCATE(ZREALG)
  WRITE (NULOUT,*) ' MAXGPFV : MAX. VALUE = ', PMAX
ENDIF

CALL MPL_BROADCAST(PMAX,KTAG=0,KROOT=IPROC1,CDSTRING='MAXGPFV:')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MAXGPFV',1,ZHOOK_HANDLE)
END SUBROUTINE MAXGPFV