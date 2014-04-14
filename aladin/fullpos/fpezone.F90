SUBROUTINE FPEZONE(LDEP2A,LDBIP,PBIBUF,KFIELDS,LDBOYD,PBIBUF2)

!**** *FPEZONE* - Interface to FPBIPERE

! **    Purpose:
!       --------
!        To go from data on C+I to data on C+I+E by biperiodicization

!**    Interface.
!      ----------
!      *CALL* *FPEZONE(...)

!      Explicit arguments :
!      --------------------
!        LDEP2A  : .TRUE. to go from departure to arrival distribution
!                  .FALSE. to remain on arrival distribution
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
!     -------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LFPART2
USE YOMMP0   , ONLY : NPROC    ,MYPROC
USE YOMFPC   , ONLY : NFPBOYD
USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPLUX   ,NFPGUX,  &
 & NFPBLX, NFPBUX, NFPBWX, NFPBLY, NFPBUY, NFPBWY, RFPBSCAL
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPSTART ,NFPEND  ,NFPSORT  ,NFPBLOCS_DEP,  &
 & NFPSTART_DEP ,NFPEND_DEP,NFPSORT_DEP
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND,NFPRGPNUM_DEP,NFPRGPIND_DEP
USE YOMFPG   , ONLY : NFPRGPL  ,NFPRGPLX ,NFPRGPG ,NFPRGPL_DEP,NFPRGPLX_DEP , NFPRGPG_DEP
USE YOMFPEZO , ONLY : NSTREFP

!     ------------------------------------------------------------------

IMPLICIT NONE
LOGICAL           ,INTENT(IN)    :: LDEP2A
LOGICAL           ,INTENT(IN)    :: LDBIP(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBIBUF(:,:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
LOGICAL           ,INTENT(IN)    :: LDBOYD
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBIBUF2(:,:,:)

!     ------------------------------------------------------------------

!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

!     ZREALIN    : field distributed (C+I+E) data to biperiodicise
!     ZREALOUT   : biperiodic data in output
REAL(KIND=JPRB), ALLOCATABLE :: ZREALIN(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZREALOUT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZREALL(:,:)

!     IFLDSCH  : maximum number of fields in a chunk
!     ICHUNKS  : number of chunks of fields
!     IBFA     : Absolute first field to be extracted
!     IEFA     : Absolute last  field to be extracted
!     INFG     : total number of fields in the current chunk
!     INFL     : local number of fields in the current chunk
INTEGER(KIND=JPIM) :: IBFA, IBFAL, ICHUNKS, IEFA, IEFAL, IFIELD
INTEGER(KIND=JPIM) :: IFLDA, IFLDSCH, INFG, INFL, IPRBIP, JCH, JFIELD
INTEGER(KIND=JPIM) :: IFLD, IST, IEND, JBLOC, JFLD, JFP
INTEGER(KIND=JPIM) :: JLON, ILONF, ILATF, IND, IND1, IBWXO, IBWYO, JGL
LOGICAL :: LLCIE, LLBOYD
REAL(KIND=JPRB) :: ZLBOYD
INTEGER(KIND=JPIM) :: JBOYD(6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpbipere.h"

#include "extfpf.intfb.h"
#include "sumpioh.intfb.h"
#include "disgridfp.intfb.h"
#include "diwrgrfp.intfb.h"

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
LLBOYD=LDBOYD.AND..NOT.LFPART2
IF (NFPBOYD == -1) THEN
  JBOYD(1)=NFPBLX
  JBOYD(2)=NFPBUX
  JBOYD(3)=NFPBWX
  JBOYD(4)=NFPBLY
  JBOYD(5)=NFPBUY
  JBOYD(6)=NFPBWY
ELSE
  JBOYD(1)=0
  JBOYD(2)=0
  JBOYD(3)=NFPBWX
  JBOYD(4)=0
  JBOYD(5)=0
  JBOYD(6)=NFPBWY
ENDIF
ZLBOYD=RFPBSCAL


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

  ALLOCATE(ZREALIN(NFPRGPG_DEP,INFL))

!*       2.3 TRANSPOSITION FROM GRIDPOINT DISTRIBUTION TO FIELD DISTRIBUTION

  IF (LDEP2A) THEN
    ALLOCATE(ZREALL(NFPRGPL_DEP,INFG))
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JBLOC,IST,IEND,JFLD,IFLD,JFP)
    DO JBLOC=1,NFPBLOCS_DEP
      IST =NFPSTART_DEP(JBLOC)
      IEND=NFPEND_DEP(JBLOC)
      DO JFLD=1,INFG
        IFLD=JFLD+IBFA-1
        DO JFP=IST,IEND
          ZREALL(NFPSORT_DEP(JFP,JBLOC),JFLD)=PBIBUF(JFP,IFLD,JBLOC)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
    CALL DIWRGRFP(MTAGDISTGP,INFG,NFPRGPG_DEP,NFPRGPL_DEP,NFPRGPLX_DEP,INFL, &
     & NFPRGPIND_DEP,NFPRGPNUM_DEP,INFD,IFLDOFF,ZREALL,ZREALIN)
    DEALLOCATE(ZREALL)
  ELSE
    CALL EXTFPF(INFG,INFL,KFIELDS,PBIBUF,IBFA,ZREALIN,NFPRGPG_DEP,INFD,&
     & IFLDOFF)  
  ENDIF

!*       2.4 "E-ZONE" PROCESSORS BIPERIODICISE

  ALLOCATE(ZREALOUT(NFPRGPG,INFL))

  IF (INFL > 0) THEN

    IBFAL=IBFA+IFLDOFF(MYPROC)
    IEFAL=IBFA-1+IFLDOFF(MYPROC)+INFL

    IF (ALL(LDBIP(IBFAL:IEFAL))) THEN
      CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),INFL,NFPRGPG_DEP,ZREALIN,0,LDZON=LLCIE, &
       & LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD,PBIPOUT=ZREALOUT)
    ELSE
      IFIELD=1
      DO JFIELD=1,INFL
        IFLDA=IBFAL-1+JFIELD
        IF (LDBIP(IFLDA)) THEN
          CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),IFIELD,NFPRGPG_DEP,&
           & ZREALIN(1,JFIELD),0,LDZON=LLCIE,LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD, &
           & PBIPOUT=ZREALOUT(:,JFIELD:JFIELD))
        ELSE  
          IF (NFPBOYD /= 1) THEN
            ZREALOUT(:,JFIELD)=ZREALIN(:,JFIELD)
          ELSE
            IBWXO=2*NFPBWX+(NLON(1)-NFPLUX)
            IBWYO=2*NFPBWY+(NLAT(1)-NFPGUX)
            DO JLON=1+IBWXO,NLON(1)+IBWXO
              ILONF=MODULO(JLON-1-NFPBWX-(NLON(1)-NFPLUX),NLON(1))+1
              DO JGL=1+IBWYO,NLAT(1)+IBWYO
                ILATF=MODULO(JGL-1-NFPBWY-(NLAT(1)-NFPGUX),NLAT(1))+1
                IND1=(NFPLUX+2*NFPBWX+2*(NLON(1)-NFPLUX))*(JGL-1)+JLON
                IND=NLON(1)*(ILATF-1)+ILONF
                ZREALOUT(IND,JFIELD)=ZREALIN(IND1,JFIELD)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDIF

  ENDIF

  DEALLOCATE(ZREALIN)

!*       2.5 TRANSPOSITION FROM FIELD DISTRIBUTION TO GRIDPOINT DISTRIBUTION

  ALLOCATE(ZREALL(NFPRGPL,INFG))
  CALL DISGRIDFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL, &
   & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,ZREALOUT,ZREALL)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JBLOC,IST,IEND,JFLD,IFLD,JFP)
  DO JBLOC=1,NFPBLOCS
    IST =NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    DO JFLD=1,INFG
      IFLD=JFLD+IBFA-1
      DO JFP=IST,IEND
        PBIBUF2(JFP,IFLD,JBLOC)=ZREALL(NFPSORT(JFP,JBLOC),JFLD)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  DEALLOCATE(ZREALL)

  DEALLOCATE(ZREALOUT)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZONE
