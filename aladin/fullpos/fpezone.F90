SUBROUTINE FPEZONE(YDFPUSERGEO,LDBIP,PBIBUF,KFIELDS,LDBOYD,PBIBUF2)

!**** *FPEZONE* - Interface to FPBIPERE

! **    Purpose:
!       --------
!        To go from data on C+I to data on C+I+E by biperiodicization

!**    Interface.
!      ----------
!      *CALL* *FPEZONE(...)

!      Explicit arguments :
!      --------------------
!        LDBIP   : logical array: TRUE if the given field is to be biperiodicized
!        PBIBUF  : biperiodicisation buffer
!        KFIELDS : Number of fields
!        LDBOYD  : .TRUE. if Boyd biperiodicization should be used 
!        PBIBUF2 : modified values in C+I+E that should go back into HFPBUF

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

USE YOMMP0   , ONLY : NPROC    ,MYPROC
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMFPC   , ONLY : RFPBSCAL
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPEND  ,NFPEND_DEP
USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND,NFPRGPNUM_DEP,NFPRGPIND_DEP
USE YOMFPG   , ONLY : NFPRGPG , NFPRGPG_DEP
USE YOMFPEZO , ONLY : NSTREFP

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
LOGICAL           ,INTENT(IN)    :: LDBIP(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBIBUF(:,:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
LOGICAL           ,INTENT(IN)    :: LDBOYD
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBIBUF2(:,:,:)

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
INTEGER(KIND=JPIM) :: IBFA, IBFAL, ICHUNKS, IEFA, IFIELD
INTEGER(KIND=JPIM) :: IFLDA, IFLDSCH, INFG, INFL, IPRBIP, JCH, JFIELD
LOGICAL :: LLCIE=.TRUE.
INTEGER(KIND=JPIM) :: JBOYD(6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpbipere.h"

#include "extfpf.intfb.h"
#include "incfpf.intfb.h"
#include "sumpioh.intfb.h"
#include "fptrgtoa.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',0,ZHOOK_HANDLE)
ASSOCIATE(NLAT=>YDFPUSERGEO%NLAT, NLON=>YDFPUSERGEO%NLON, NFPLUX=>YDFPUSERGEO%NFPLUX, &
 & NFPGUX=>YDFPUSERGEO%NFPGUX, NFPBWX=>YDFPUSERGEO%NFPBWX, NFPBWY=>YDFPUSERGEO%NFPBWY)
!     ------------------------------------------------------------------

!*       1. INITIALISATIONS
!           ---------------

!     Maximum size of fields chunks :
IF (NFPXFLD <= 0) THEN
  IFLDSCH=KFIELDS
ELSE
  IFLDSCH=NFPXFLD
ENDIF
ICHUNKS=(KFIELDS-1)/IFLDSCH+1


!*       2. EXTRACTION OF (C+I+E) THEN BIPERIODICISATION
!           --------------------------------------------

DO JCH=1,ICHUNKS

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,KFIELDS)
  INFG=IEFA-IBFA+1
  IPRBIP=MAX(1,MIN(NSTREFP,NPROC))
  CALL SUMPIOH(NPROC,IPRBIP,INFG,INFD,IFLDOFF)
  INFL=INFD(MYPROC)

  IF (.NOT.ALLOCATED(ZREALIN)) THEN
    ALLOCATE(ZREALIN(NFPRGPG_DEP,INFL))
  ELSEIF (SIZE(ZREALIN,DIM=2) /= INFL) THEN
    DEALLOCATE(ZREALIN)
    ALLOCATE(ZREALIN(NFPRGPG_DEP,INFL))
  ENDIF

!*       2.3 TRANSPOSITION FROM GRIDPOINT DISTRIBUTION TO FIELD DISTRIBUTION

  IF (LDBOYD) THEN

    CALL EXTFPF(INFG,INFD,IFLDOFF,IBFA,SIZE(PBIBUF,DIM=1),SIZE(PBIBUF,DIM=2),SIZE(PBIBUF,DIM=3),&
     & NFPEND_DEP,NFPRGPG_DEP,NFPRGPNUM_DEP,NFPRGPIND_DEP,PBIBUF,ZREALIN)

    IF (INFL > 0) THEN
      ! Boyd options
      JBOYD(3)=NFPBWX(1)
      JBOYD(6)=NFPBWY(1)
      CALL FPBIPERE(NFPLUX(1),NFPGUX(1),NLON(1),NLAT(1),INFL,NFPRGPG_DEP,ZREALIN,0,LDZON=LLCIE, &
       & LDBOYD=LDBOYD,KDBOYD=JBOYD,PLBOYD=RFPBSCAL)
    ENDIF

    CALL FPTRGTOA(INFD,IFLDOFF,IBFA,SIZE(PBIBUF2,DIM=2),ZREALIN,PBIBUF2)
    IF (JCH==ICHUNKS) DEALLOCATE(ZREALIN)

  ELSE

    CALL EXTFPF(INFG,INFD,IFLDOFF,IBFA,SIZE(PBIBUF,DIM=1),SIZE(PBIBUF,DIM=2),SIZE(PBIBUF,DIM=3),&
     & NFPEND,NFPRGPG,NFPRGPNUM,NFPRGPIND,PBIBUF,ZREALIN)

    IF (INFL > 0) THEN
      IFIELD=1
      IBFAL=IBFA+IFLDOFF(MYPROC)
      DO JFIELD=1,INFL
        IFLDA=IBFAL-1+JFIELD
        IF (LDBIP(IFLDA)) THEN
          CALL FPBIPERE(NFPLUX(1),NFPGUX(1),NLON(1),NLAT(1),IFIELD,NFPRGPG_DEP,&
           & ZREALIN(1,JFIELD),0,LDZON=LLCIE,LDBOYD=LDBOYD)
        ENDIF
      ENDDO
    ENDIF

    CALL INCFPF(INFG,INFD,IFLDOFF,IBFA,SIZE(PBIBUF2,DIM=1),SIZE(PBIBUF2,DIM=2),SIZE(PBIBUF2,DIM=3),&
     & NFPEND,NFPRGPG,NFPRGPNUM,NFPRGPIND,ZREALIN,PBIBUF2)
    IF (JCH==ICHUNKS) DEALLOCATE(ZREALIN)

  ENDIF

ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZONE
