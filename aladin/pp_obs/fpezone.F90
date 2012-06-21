SUBROUTINE FPEZONE(LDBIP,KFIELDS,KFLDST,LDIO,KIO,KBLIO,KIOBFR,&
                   &PBIBUF,KLENBUF,KSTABUF,KPCK,KEXP,LDEIO,KEIO,&
                   &KEBLIO,KEIOBFR,PEBUF,KLENEBUF,KSTAEBUF,KEPCK,&
                   &KEEXP)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC
USE YOMFPEZO , ONLY : NSTREFP  ,NFPEG    ,NFPEBLKS
USE YOMFPD   , ONLY : NFPSIZEG ,NLAT     ,NLON     ,NFPLUN &
           &,NFPGUN   ,NFPLUX   ,NFPGUX
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPSC2 , ONLY : NFPTBSRL

#ifdef DOC

!**** *FPEZONE* - Interface to FPBIPER

! **    Purpose:
!       --------
!        To go from data on C+I to data on C+I+E by biperiodicization

!**    Interface.
!      ----------
!      *CALL* *FPEZONE(LDBIP,KFIELDS,KFLDST,LDIO,KIO,KBLIO,KIOBFR,
!                      KIOBFR,PBIBUF,KLENBUF,KSTABUF,KPCK,KEXP,LDEIO,KEIO,
!                      KEBLIO,KEIOBFR,PEBUF,KLENEBUF,KSTAEBUF,KEPCK,
!                      KEEXP)

!      Explicit arguments :
!      --------------------
!        LDBIP   : logical array: TRUE if the given field is to be biperiodicized
!        KFIELDS : total number of fields in buffer/workfile
!        KFLDST  : number of fields to be extracted from buffer/workfile
!        LDIO    : .TRUE. for I/O scheme on biperiodicisation data
!        KIO     : workfile number for biperiodicisation buffer if I/O
!        KBLIO   : buffer length for biperiodicisation workfile
!        KIOBFR  : number of buffers for biperiodicisation workfile
!        PBIBUF  : biperiodicisation buffer
!        KLENBUF : length of biperiodicisation buffer
!        KSTABUF : starting address of rows in biperiodicisation buffer
!        KPCK    : packing factor for biperiodicisation data
!        KEXP    : number of bits used for expone,t when packing biperiodicisation data
!        LDEIO   : .TRUE. for I/O scheme on E-zone data
!        KEIO    : workfile number for E-zone buffer if I/O
!        KEBLIO  : buffer length for E-zone workfile
!        KEIOBFR : number of buffers for E-zone workfile
!        PEBUF   : E-zone buffer
!        KLENEBUF: length of E-zone buffer
!        KSTAEBUF: starting address of rows in E-zone buffer
!        KEPCK   : packing factor for E-zone data
!        KEEXP   : number of bits used for expone,t when packing E-zone data

!      Implicit arguments :  see USE above
!      --------------------

!      Externals: EXTFPF, FPBIPER, INCFPEZO.
!      ---------
!      Author.
!      -------
!        G. Radnoti

!      Modifications.
!      --------------
!        Original : 98-09-29
!        R. El Khatib 99-02-03 new interface to EXTFPF ; reunification SM/DM ;
!                              symetry EXTFPEZO/INCFPEZO.
!     -------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M,   INTENT(IN)  :: KFIELDS, KFLDST, KLENBUF, KLENEBUF
INTEGER_M,   INTENT(IN)  :: KSTABUF(NFPTBSRL), KSTAEBUF(NFPEBLKS)
INTEGER_M,   INTENT(IN)  :: KIO, KBLIO, KIOBFR, KPCK, KEXP
INTEGER_M,   INTENT(IN)  :: KEIO, KEBLIO, KEIOBFR, KEPCK, KEEXP
LOGICAL,   INTENT(IN)  :: LDIO, LDEIO, LDBIP(KFLDST)
REAL_B,      INTENT(IN)  :: PBIBUF(KLENBUF)
REAL_B,      INTENT(OUT) :: PEBUF(KLENEBUF)

!     IFIELDST : Number of fields to be extracted from buffer/workfile :
!     IFLDSCH  : maximum number of fields in a chunk
!     ICHUNKS  : number of chunks of fields
!     IBFA     : Absolute first field to be extracted
!     IEFA     : Absolute last  field to be extracted
!     INFG     : total number of fields in the current chunk
!     INFL     : local number of fields in the current chunk
!     INFD     : number of fields in the current chunk for each processor
!     IFLDOFF  : fields offset after distribution among procs in charge of biperiodicisation.
!     IPTR     : pointer of each subdomain in the global output array
!     ISIZEG   : global size of a field for each subdomain (including Ezone)
!     IZVAL    : number of points in the global output array
!     ZREAL    : field distributed (C+I)-zone data to biperiodicise
!     ZFIELDEG : field distributed extension zone

INTEGER_M :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER_M :: IPTR0(NFPDOM), ISIZEG(NFPDOM)

REAL_B, ALLOCATABLE :: ZREAL(:,:)
REAL_B, ALLOCATABLE :: ZFIELDEG(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFA, IBFAL, ICHUNKS, IEFA, IEFAL, IFIELD,&
             &IFIELDST, IFLDA, IFLDSCH, IND, IND1, INFG, &
             &INFL, IPRBIP, ISTART, IZVAL, JCH, JD, JDOM, &
             &JFIELD, JLAT, JLON

!     ------------------------------------------------------------------

!*       1. INITIALISATIONS
!           ---------------

IFIELDST=KFLDST
IFLDSCH=NFPXFLD
ICHUNKS=(IFIELDST-1)/IFLDSCH+1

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

!*       2. EXTRACTION OF (C+I), BIPERIODICISATION AND INCLUSION OF (E)
!           -----------------------------------------------------------

CHUNKS_LOOP : DO JCH=1,ICHUNKS
!     -----------

!*       2.1 SETUP DISTRIBUTION AMONG PROCESSOR COMPUTING E-ZONE (<=> INFL>0)

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,IFIELDST)
  INFG=IEFA-IBFA+1
  IPRBIP=NSTREFP ! but it could be NSTROUT, NSTRIN, NPROC ... as well
  CALL SUMPIOH(INFG,NPROC,IPRBIP,INFD,IFLDOFF)
  INFL=INFD(MYPROC)

!*       2.2 ALLOCATE FIELD-DISTRIBUTED ARRAYS

  ALLOCATE(ZREAL(IZVAL,INFL))
  ALLOCATE(ZFIELDEG(NFPEG,INFL))

!*       2.3 EXTRACT CORE AND DISTRIBUTE IT TO PROCESSOR COMPUTING E-ZONE

  CALL EXTFPF(INFG,INFL,KFIELDS,KIO,KIOBFR,KBLIO,LDIO,PBIBUF,&
   &KLENBUF,KSTABUF,IBFA,KPCK,KEXP,ZREAL,IZVAL,INFD,IFLDOFF)

!*       2.4 "E-ZONE" PROCESSORS BIPERIODICISE THEN EXTRACT GLOBAL E-ZONE

  IF (INFL > 0) THEN

    IBFAL=IBFA+IFLDOFF(MYPROC)
    IEFAL=IBFA-1+IFLDOFF(MYPROC)+INFL

    IF (ALL(LDBIP(IBFAL:IEFAL))) THEN
      CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),&
       &INFL,IZVAL,ZREAL,.TRUE.,.TRUE.)
    ELSE
      IFIELD=1
      DO JFIELD=1,INFL
        IFLDA=IBFAL-1+JFIELD
        IF (LDBIP(IFLDA)) THEN
          CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),&
           &NLAT(1),IFIELD,IZVAL,ZREAL(1,JFIELD),.TRUE.,.TRUE.)
        ENDIF
      ENDDO
    ENDIF

    DO JFIELD=1,INFL
      IFLDA=IBFAL-1+JFIELD
      IF (LDBIP(IFLDA)) THEN
        IND1=1
        DO JDOM=1,NFPDOM
          DO JLAT=1,NLAT(JDOM)
            ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
            DO JLON=ISTART,NLON(JDOM)
              IND=IPTR0(JDOM)-1 + (JLAT-1)*NLON(JDOM) + JLON
              ZFIELDEG(IND1,JFIELD)=ZREAL(IND,JFIELD)
              IND1=IND1+1
            ENDDO
          ENDDO
        ENDDO
      ELSE
!             Fill array for safety
        ZFIELDEG(:,JFIELD)=_ZERO_
      ENDIF
    ENDDO

  ENDIF

  DEALLOCATE(ZREAL)

!*      2.5 GO FROM FIELD-DISTRIBUTED E-ZONE TO E-ZONE-DISTRIBUTED FIELDS

  CALL INCFPEZO(INFG,INFL,KFIELDS,KEIO,KEIOBFR,KEBLIO,LDEIO,PEBUF,&
   &KLENEBUF,KSTAEBUF,IBFA,KEPCK,KEEXP,ZFIELDEG,INFD,IFLDOFF)

  DEALLOCATE(ZFIELDEG)


ENDDO CHUNKS_LOOP
!     -----------------

RETURN
END SUBROUTINE FPEZONE
