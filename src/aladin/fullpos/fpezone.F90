SUBROUTINE FPEZONE(LDBIP,PBIBUF,KLENBUF,KSTABUF,PEBUF,KLENEBUF,KSTAEBUF)

!**** *FPEZONE* - Interface to FPBIPERE

! **    Purpose:
!       --------
!        To go from data on C+I to data on C+I+E by biperiodicization

!**    Interface.
!      ----------
!      *CALL* *FPEZONE(LDBIP,PBIBUF,KLENBUF,KSTABUF,
!                      PEBUF,KLENEBUF,KSTAEBUF)

!      Explicit arguments :
!      --------------------
!        LDBIP   : logical array: TRUE if the given field is to be biperiodicized
!        PBIBUF  : biperiodicisation buffer
!        KLENBUF : length of biperiodicisation buffer
!        KSTABUF : starting address of rows in biperiodicisation buffer
!        PEBUF   : E-zone buffer
!        KLENEBUF: length of E-zone buffer
!        KSTAEBUF: starting address of rows in E-zone buffer

!      Implicit arguments :  see USE above
!      --------------------

!      Externals: EXTFPF, FPBIPERE, INCFPEZO.
!      ---------
!      Author.
!      -------
!        G. Radnoti

!      Modifications.
!      --------------
!        Original : 98-09-29
!        R. El Khatib 99-02-03 new interface to EXTFPF ; reunification SM/DM ;
!                              symetry EXTFPEZO/INCFPEZO.
!        R. Randriamampianina Remove all *IO* 
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC
USE YOMFPEZO , ONLY : NSTREFP  ,NFPEG    ,NFPEBLKS
USE YOMFPD   , ONLY : NFPSIZEG ,NLAT     ,NLON     ,NFPLUX   ,NFPGUX
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMDIM   , ONLY : LNOEXTZ
USE YOMFPSC2 , ONLY : NFPBLOCS
USE YOMFPDIM , ONLY : NFPBFOUT

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENEBUF 
LOGICAL           ,INTENT(IN)    :: LDBIP(NFPBFOUT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBIBUF(KLENBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NFPBLOCS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEBUF(KLENEBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAEBUF(NFPEBLKS) 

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
 & JFIELD, JLAT, JLON , IFPGUX , IFPLUX 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "fpbipere.h"
END INTERFACE

#include "extfpf.intfb.h"
#include "incfpezo.intfb.h"
#include "sumpioh.intfb.h"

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

!*       2. EXTRACTION OF (C+I)
!           -----------------------------------------------------------

DO JCH=1,ICHUNKS

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR COMPUTING E-ZONE (<=> INFL>0)

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,NFPBFOUT)
  INFG=IEFA-IBFA+1
  IPRBIP=NSTREFP ! but it could be NSTROUT, NSTRIN, NPROC ... as well
  CALL SUMPIOH(INFG,NPROC,IPRBIP,INFD,IFLDOFF)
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

    IF(.NOT.LNOEXTZ) THEN
      IF(ALL(LDBIP(IBFAL:IEFAL))) THEN
        CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),INFL,IZVAL,ZREAL,0)
      ELSE
        IFIELD=1
        DO JFIELD=1,INFL
          IFLDA=IBFAL-1+JFIELD
          IF(LDBIP(IFLDA)) THEN
            CALL FPBIPERE(NFPLUX,NFPGUX,NLON(1),NLAT(1),IFIELD,IZVAL,&
             & ZREAL(1,JFIELD),0)
          ENDIF
        ENDDO
      ENDIF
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

  DEALLOCATE(ZREAL)

!*      2.5 GO FROM FIELD-DISTRIBUTED E-ZONE TO E-ZONE-DISTRIBUTED FIELDS

  CALL INCFPEZO(INFG,INFL,NFPBFOUT,PEBUF,KLENEBUF,KSTAEBUF,IBFA,ZFIELDEG,INFD,&
   & IFLDOFF)  

  DEALLOCATE(ZFIELDEG)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZONE',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZONE
