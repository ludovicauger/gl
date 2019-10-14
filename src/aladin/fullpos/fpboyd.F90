SUBROUTINE FPBOYD(PFPBSCAL,KFPXFLD,YDFPGEO_DEP,YDFPGIND,YDFPGEO,YDFPUSERGEO,PBUF_DEP,PBUF)

!**** *FPBOYD* - Interface to FPBIPERE for BOYD biperiodicization

! **    Purpose:
!       --------
!        To go from data on C+I+W to data on C+I+E by biperiodicization

!**    Interface.
!      ----------
!      *CALL* *FPBOYD(...)

!      Explicit arguments :
!      --------------------
!        PFPBSCAL : scalar parameter for Boyd periodization ("L" in Boyd's paper)
!        KFPXFLD : maximum number of fields to extract at a time
!        PBUF_DEP  : biperiodicisation buffer
!        PBUF : modified values in C+I+E that should go back into HFPBUF

!      Implicit arguments :  see USE above
!      --------------------

!      Externals: EXTFPF, FPBIPERE, INCFPEZO.
!      ---------
!      Author.
!      -------
!       G. Radnoti
!       Original : 98-09-29

!      Modifications.
!      --------------
!       R. El Khatib : 01-08-07 Pruning options
!       R. El Khatib : 03-04-17 Fullpos improvments
!       M.Hamrud      01-Oct-2003 CY28 Cleaning
!       A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!       P.Marguinaud   28-May-2010 Change SUMPIOH interface
!       D, Degrauwe   Feb-2012 Boyd periodization
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 08-Dec-2015 new interface to extfpf
!      R. El Khatib 27-Jul-2016 bugfix for the case NFPBW* > 0 + use incfpf
!      R. El Khatib 09-Aug-2016 Cleaning of biperiodicization management
!     -------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC    ,MYPROC
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMFPGEO, ONLY : TFPGEO
USE YOMFPGIND, ONLY : TFPGIND

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)  :: PFPBSCAL
INTEGER(KIND=JPIM), INTENT(IN) :: KFPXFLD
TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO_DEP
TYPE (TFPGIND),  INTENT(IN) :: YDFPGIND
TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO
TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF_DEP(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUF(:,:,:)

!     ------------------------------------------------------------------

!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

!     ZREALIN    : field distributed (C+I+E) data to biperiodicise
REAL(KIND=JPRB), ALLOCATABLE :: ZREALIN(:,:)

!     IFLDSCH  : maximum number of fields in a chunk
!     ICHUNKS  : number of chunks of fields
!     IBFA     : Absolute first field to be extracted
!     IEFA     : Absolute last  field to be extracted
!     INFG     : total number of fields in the current chunk
!     INFL     : local number of fields in the current chunk
INTEGER(KIND=JPIM) :: IBFA, ICHUNKS, IEFA, IFIELDS
INTEGER(KIND=JPIM) :: IFLDSCH, INFG, INFL, JCH
LOGICAL :: LLCIE=.TRUE.
INTEGER(KIND=JPIM) :: JBOYD(6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!REAL(KIND=JPRB) :: ZHOOK_HANDLE1

!     ------------------------------------------------------------------

#include "fpbipere.h"

#include "extfpf.intfb.h"
#include "sumpioh.intfb.h"
#include "fptrgtoa.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPBOYD',0,ZHOOK_HANDLE)
ASSOCIATE(NFPEND_DEP=>YDFPGEO_DEP%NFPEND, NFPRGPG_DEP=>YDFPGEO_DEP%NFPRGPG, &
 & NFPRGPNUM_DEP=>YDFPGEO_DEP%NFPRGPNUM, NFPRGPIND_DEP=>YDFPGEO_DEP%NFPRGPIND, &
 & NFPEND=>YDFPGEO%NFPEND, NFPRGPG=>YDFPGEO%NFPRGPG, NFPRGPNUM=>YDFPGEO%NFPRGPNUM, &
 & NFPRGPIND=>YDFPGEO%NFPRGPIND, &
 & NLAT=>YDFPUSERGEO%NLAT, NLON=>YDFPUSERGEO%NLON, NFPLUX=>YDFPUSERGEO%NFPLUX, &
 & NFPGUX=>YDFPUSERGEO%NFPGUX, NFPBWX=>YDFPUSERGEO%NFPBWX, NFPBWY=>YDFPUSERGEO%NFPBWY)
!     ------------------------------------------------------------------

!*       1. INITIALISATIONS
!           ---------------

IFIELDS=SIZE(PBUF,2)

IF (IFIELDS > 0) THEN
  WRITE(NULOUT,'('' FPBOYD'')')
  IF (SIZE(PBUF_DEP,2) /= SIZE(PBUF,2)) THEN
    WRITE(NULOUT,'('' SIZE(PBUF,2) = '',I4,'' SIZE(PBUF_DEP,2) = '',I4)') SIZE(PBUF,2),SIZE(PBUF_DEP,2)
    CALL ABOR1('FPBOYD : INTERNAL ERROR PBUF/PBUF_DEP')
  ENDIF
  ! Maximum size of fields chunks :
  IF (KFPXFLD <= 0) THEN
    IFLDSCH=IFIELDS
  ELSE
    IFLDSCH=KFPXFLD
  ENDIF
  ICHUNKS=(IFIELDS-1)/IFLDSCH+1
ELSE
  ICHUNKS=0
ENDIF

!*       2. EXTRACTION OF (C+I+E) THEN BIPERIODICISATION
!           --------------------------------------------

DO JCH=1,ICHUNKS

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,IFIELDS)
  INFG=IEFA-IBFA+1
  CALL SUMPIOH(NPROC,NPROC,INFG,INFD,IFLDOFF)
  INFL=INFD(MYPROC)


!*       2.3 TRANSPOSITION FROM GRIDPOINT DISTRIBUTION TO FIELD DISTRIBUTION

  IF (.NOT.ALLOCATED(ZREALIN)) THEN
    ALLOCATE(ZREALIN(NFPRGPG_DEP,INFL))
  ELSEIF (SIZE(ZREALIN,DIM=2) /= INFL) THEN
    DEALLOCATE(ZREALIN)
    ALLOCATE(ZREALIN(NFPRGPG_DEP,INFL))
  ENDIF

  CALL EXTFPF(INFG,INFD,IFLDOFF,IBFA,SIZE(PBUF_DEP,DIM=1),SIZE(PBUF_DEP,DIM=2),SIZE(PBUF_DEP,DIM=3),&
   & NFPEND_DEP,NFPRGPG_DEP,NFPRGPNUM_DEP,NFPRGPIND_DEP,PBUF_DEP,ZREALIN)

  IF (INFL > 0) THEN
    ! Boyd options
    JBOYD(3)=NFPBWX(1)
    JBOYD(6)=NFPBWY(1)
    CALL FPBIPERE(NFPLUX(1),NFPGUX(1),NLON(1),NLAT(1),INFL,NFPRGPG_DEP,ZREALIN,0,LDZON=LLCIE, &
     & LDBOYD=.TRUE.,KDBOYD=JBOYD,PLBOYD=PFPBSCAL)
  ENDIF

  CALL FPTRGTOA(YDFPGEO_DEP,YDFPGIND,YDFPGEO,INFD,IFLDOFF,IBFA,SIZE(PBUF,DIM=2),ZREALIN,PBUF)

ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPBOYD',1,ZHOOK_HANDLE)
END SUBROUTINE FPBOYD
