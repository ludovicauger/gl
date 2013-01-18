SUBROUTINE FPEZONE(LDBIP,PBIBUF,KLENBUF,KSTABUF,PEBUF,KLENEBUF,KSTAEBUF,LDYN,PBIBUF2)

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
!        PEBUF   : E-zone buffer
!        KLENEBUF: length of E-zone buffer
!        KSTAEBUF: starting address of rows in E-zone buffer
!        LDYN    : dynamical fields requiring biper
!        PBIBUF2 : modified values in C+I zone, that should go back into HFPBUF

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
!     -------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC,LFPART2
USE YOMMP    , ONLY : MYPROC
USE YOMFPEZO , ONLY : NSTREFP  ,NFPEG    ,NFPEBLKS
USE YOMFPD   , ONLY : NFPSIZEG ,NLAT     ,NLON     ,NFPLUX   ,NFPGUX, &
 & NFPBLX, NFPBUX, NFPBWX, NFPBLY, NFPBUY, NFPBWY, RFPBSCAL
USE YOMFPC   , ONLY : NFPDOM, LFPBOYD
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPBLOCS, NFPROMA  ,NFPSTART ,NFPEND,NFPSORT
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND
USE YOMFPG   , ONLY : NFPRGPL  ,NFPRGPLX

USE MPL_MODULE


!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENEBUF 
LOGICAL           ,INTENT(IN)    :: LDBIP(NFPBFOUT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBIBUF(KLENBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NFPBLOCS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEBUF(KLENEBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAEBUF(NFPEBLKS) 
LOGICAL           ,INTENT(IN)    :: LDYN
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBIBUF2(KLENBUF)

!     ------------------------------------------------------------------

!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
!     IPTR0    : pointer of each subdomain in the global output array
!     ISIZEG   : global size of a field for each subdomain (including Ezone)
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: IPTR0(NFPDOM), ISIZEG(NFPDOM)

!     ZREAL    : field distributed (C+I)-zone data to biperiodicise
!     ZFIELDEG : field distributed extension zone
REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZREAL2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZREALL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFP(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZFIELDEG(:,:)

!     IFLDSCH  : maximum number of fields in a chunk
!     ICHUNKS  : number of chunks of fields
!     IBFA     : Absolute first field to be extracted
!     IEFA     : Absolute last  field to be extracted
!     INFG     : total number of fields in the current chunk
!     INFL     : local number of fields in the current chunk
!     IZVAL    : number of points in the global output array
INTEGER(KIND=JPIM) :: IBFA, IBFAL, ICHUNKS, IEFA, IEFAL, IFIELD,&
 & IFLDA, IFLDSCH, IND, IND1, INFG, &
 & INFL, IPRBIP, ISTART, IZVAL, JCH, JD, JDOM, &
 & JFIELD, JLAT, JLON
INTEGER(KIND=JPIM) :: IFLD, IST, IEND, JBLOC, JFLD, JFP, IND2
LOGICAL :: LLBOYD
REAL(KIND=JPRB) :: ZLBOYD
INTEGER(KIND=JPIM) :: JBOYD(6)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "fpbipere.h"
END INTERFACE

#include "extfpf.intfb.h"
#include "incfpezo.intfb.h"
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
  IFLDSCH=NFPBFOUT
ELSE
  IFLDSCH=NFPXFLD
ENDIF
ICHUNKS=(NFPBFOUT-1)/IFLDSCH+1

DO JD=1,NFPDOM
  ISIZEG(JD)=NFPSIZEG(JD)+NFPEG
ENDDO
IPTR0(1)=1
DO JD=2,NFPDOM
  IPTR0(JD)=IPTR0(JD-1)+ISIZEG(JD-1)
ENDDO
IZVAL=0
DO JD=1,NFPDOM
  IZVAL=IZVAL+ISIZEG(JD)
ENDDO

! Boyd options
LLBOYD=.FALSE.
IF (LFPBOYD.AND..NOT.LFPART2) THEN
  LLBOYD=.TRUE.
  JBOYD(1)=NFPBLX
  JBOYD(2)=NFPBUX
  JBOYD(3)=NFPBWX
  JBOYD(4)=NFPBLY
  JBOYD(5)=NFPBUY
  JBOYD(6)=NFPBWY
  ZLBOYD=RFPBSCAL
ENDIF


!*       2. EXTRACTION OF (C+I), BIPERIODICISATION AND INCLUSION OF (E)
!           -----------------------------------------------------------

DO JCH=1,ICHUNKS

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR COMPUTING E-ZONE (<=> INFL>0)

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,NFPBFOUT)
  INFG=IEFA-IBFA+1
  IPRBIP=NSTREFP ! but it could be NSTROUT, NSTRIN, NPROC ... as well
  CALL SUMPIOH(NPROC,IPRBIP,INFG,INFD,IFLDOFF)
  INFL=INFD(MYPROC)

!*       2.2 ALLOCATE FIELD-DISTRIBUTED ARRAYS

  ALLOCATE(ZREAL(IZVAL,INFL))
  ALLOCATE(ZFIELDEG(NFPEG,INFL))

!*       2.3 EXTRACT CORE AND DISTRIBUTE IT TO PROCESSOR COMPUTING E-ZONE

  CALL EXTFPF(INFG,INFL,NFPBFOUT,PBIBUF,KLENBUF,KSTABUF,IBFA,ZREAL,IZVAL,INFD,&
   & IFLDOFF)  

!*       2.4 "E-ZONE" PROCESSORS BIPERIODICISE THEN EXTRACT GLOBAL E-ZONE

  IF (INFL > 0) THEN

    IBFAL=IBFA+IFLDOFF(MYPROC)
    IEFAL=IBFA-1+IFLDOFF(MYPROC)+INFL

    IF (ALL(LDBIP(IBFAL:IEFAL))) THEN
      CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),INFL,IZVAL,ZREAL,0, &
       & LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD)
    ELSE
      IFIELD=1
      DO JFIELD=1,INFL
        IFLDA=IBFAL-1+JFIELD
        IF (LDBIP(IFLDA)) THEN
          CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),IFIELD,IZVAL,&
           & ZREAL(1,JFIELD),0,LDBOYD=LLBOYD,KDBOYD=JBOYD,PLBOYD=ZLBOYD)
        ENDIF
      ENDDO
    ENDIF

    DO JFIELD=1,INFL
      IFLDA=IBFAL-1+JFIELD
      IF (LDBIP(IFLDA)) THEN
        IND1=1
        DO JDOM=1,NFPDOM
          IF(LNOEXTZ) THEN
            IFPGUX=NFPGUX
            IFPLUX=NFPLUX
          ELSE
            IFPGUX=NLAT(JDOM)
            IFPLUX=NLON(JDOM)
          ENDIF
          DO JLAT=1,IFPGUX
            ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
            DO JLON=ISTART,IFPLUX
              IND=IPTR0(JDOM)-1 + (JLAT-1)*IFPLUX + JLON
              ZFIELDEG(IND1,JFIELD)=ZREAL(IND,JFIELD)
              IND1=IND1+1
            ENDDO
          ENDDO
        ENDDO
      ELSE
!             Fill array for safety
        ZFIELDEG(:,JFIELD)=0.0_JPRB
      ENDIF
    ENDDO

  ENDIF

  ! Boyd business: put zreal back into buffer, since values in C+I zone are changed ...
  IF (LFPBOYD.AND..NOT.LFPART2.AND.LDYN) THEN
  
    ! inverse  from FPBIPERE
    ALLOCATE(ZREAL2(IZVAL,INFL))
    ! reorder to from C+I+E zone to C+I zone
    DO JFLD=1,INFL
      DO JLAT=1,NFPGUX
        DO JLON=1,NFPLUX
          IND1=(NLON(1)+0)*(JLAT-1)+JLON
          IND2=NFPLUX*(JLAT-1)+JLON
          ZREAL2(IND2,JFLD)=ZREAL(IND1,JFLD)
        ENDDO
      ENDDO
    ENDDO
  
    ! inverse of EXTFPF
    ALLOCATE(ZGFP(NFPROMA,NFPBFOUT), ZREALL(NFPRGPL,INFG))

    ! 1. transpose field-distributed arrays to gridpoint-distributed arrays
    CALL DISGRIDFP(MTAGDISTGP,INFG,IZVAL,NFPRGPL,NFPRGPLX,INFL, &
     & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,ZREAL2,ZREALL)
     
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
      
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,PBIBUF2,KSTABUF(JBLOC),IST,IEND,ZGFP)

    ENDDO
    
    DEALLOCATE(ZREAL2,ZGFP,ZREALL)
  ENDIF

  DEALLOCATE(ZREAL)

!*      2.5 GO FROM FIELD-DISTRIBUTED E-ZONE TO E-ZONE-DISTRIBUTED FIELDS

  CALL INCFPEZO(INFG,INFL,NFPBFOUT,PEBUF,KLENEBUF,KSTAEBUF,IBFA,ZFIELDEG,INFD,&
   & IFLDOFF)  

  DEALLOCATE(ZFIELDEG)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZONE
