SUBROUTINE FPEZONE(LDBIP,PBIBUF,KLENBUF,KSTABUF,KFIELDS,LDYN,PBIBUF2)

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
!        KLENBUF : length of biperiodicisation buffer
!        KSTABUF : starting address of rows in biperiodicisation buffer
!        KFIELDS : Number of fields
!        LDYN    : dynamical fields requiring biper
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
!     -------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC,LFPART2
USE YOMMP    , ONLY : MYPROC
USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPLUX   ,NFPGUX, &
 & NFPBLX, NFPBUX, NFPBWX, NFPBLY, NFPBUY, NFPBWY, RFPBSCAL
USE YOMFPC   , ONLY : LFPBOYD
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPBLOCS, NFPROMA  ,NFPSTART ,NFPEND,NFPSORT
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND
USE YOMFPG   , ONLY : NFPRGPL  ,NFPRGPLX  ,NFPRGPG
USE YOMFPEZO , ONLY : NSTREFP

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENBUF 
LOGICAL           ,INTENT(IN)    :: LDBIP(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBIBUF(KLENBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NFPBLOCS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
LOGICAL           ,INTENT(IN)    :: LDYN
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBIBUF2(KLENBUF)

!     ------------------------------------------------------------------

!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

!     ZREAL    : field distributed (C+I+E) data to biperiodicise
REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZREALL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFP(:,:)

!     IFLDSCH  : maximum number of fields in a chunk
!     ICHUNKS  : number of chunks of fields
!     IBFA     : Absolute first field to be extracted
!     IEFA     : Absolute last  field to be extracted
!     INFG     : total number of fields in the current chunk
!     INFL     : local number of fields in the current chunk
INTEGER(KIND=JPIM) :: IBFA, IBFAL, ICHUNKS, IEFA, IEFAL, IFIELD
INTEGER(KIND=JPIM) :: IFLDA, IFLDSCH, INFG, INFL, IPRBIP, JCH, JFIELD
INTEGER(KIND=JPIM) :: IFLD, IST, IEND, JBLOC, JFLD, JFP
LOGICAL :: LLBOYD, LLCIE
REAL(KIND=JPRB) :: ZLBOYD
INTEGER(KIND=JPIM) :: JBOYD(6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "fpbipere.h"
END INTERFACE

#include "extfpf.intfb.h"
#include "sumpioh.intfb.h"
#include "disgridfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',0,ZHOOK_HANDLE)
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

LLCIE=.TRUE.

! Boyd options
LLBOYD=.FALSE.
IF (LFPBOYD.AND..NOT.LFPART2) THEN
  LLBOYD=LDYN
  JBOYD(1)=NFPBLX
  JBOYD(2)=NFPBUX
  JBOYD(3)=NFPBWX
  JBOYD(4)=NFPBLY
  JBOYD(5)=NFPBUY
  JBOYD(6)=NFPBWY
  ZLBOYD=RFPBSCAL
ENDIF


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

!*       2.2 ALLOCATE FIELD-DISTRIBUTED ARRAYS

  ALLOCATE(ZREAL(NFPRGPG,INFL))

!*       2.3 EXTRACT C+I+E AND DISTRIBUTE IT TO PROCESSOR COMPUTING E-ZONE

  CALL EXTFPF(INFG,INFL,KFIELDS,PBIBUF,KLENBUF,KSTABUF,IBFA,ZREAL,NFPRGPG,INFD,&
   & IFLDOFF)  

!*       2.4 "E-ZONE" PROCESSORS BIPERIODICISE

  IF (INFL > 0) THEN

    IBFAL=IBFA+IFLDOFF(MYPROC)
    IEFAL=IBFA-1+IFLDOFF(MYPROC)+INFL

    IF (ALL(LDBIP(IBFAL:IEFAL))) THEN
      CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),INFL,NFPRGPG,ZREAL,0,LDZON=LLCIE, &
       & LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD)
    ELSE
      IFIELD=1
      DO JFIELD=1,INFL
        IFLDA=IBFAL-1+JFIELD
        IF (LDBIP(IFLDA)) THEN
          CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),IFIELD,NFPRGPG,&
           & ZREAL(1,JFIELD),0,LDZON=LLCIE,LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD)
        ENDIF
      ENDDO
    ENDIF

  ENDIF

! ---
! inverse of EXTFPF : put zreal back into buffer because it contains the modified (C+I+)E

  ALLOCATE(ZGFP(NFPROMA,KFIELDS), ZREALL(NFPRGPL,INFG))

  ! 1. transpose field-distributed arrays to gridpoint-distributed arrays
  CALL DISGRIDFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL, &
   & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,ZREAL,ZREALL)
   
  ! 2. reorder according to NFPSORT
  DO JBLOC=1,NFPBLOCS
  
    IST =NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)

    DO JFLD=1,INFG
      IFLD=JFLD+IBFA-1
      DO JFP=IST,IEND
        ZGFP(JFP,IFLD)=ZREALL(NFPSORT(JFP,JBLOC),JFLD)
      ENDDO
    ENDDO
    
    CALL SC2WRGFP(NFPROMA,KFIELDS,PBIBUF2,KSTABUF(JBLOC),IST,IEND,ZGFP)

  ENDDO

  DEALLOCATE(ZGFP,ZREALL)
! ---

  DEALLOCATE(ZREAL)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZONE
