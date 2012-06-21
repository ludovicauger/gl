SUBROUTINE EXTFPF(KNFG,KNFL,KFIELDS,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,&
                  &PGPBUF,KLENGPB,KSTAGPB,KSTAF,KPCKF,KEXPB,PREALG,&
                  &KFPD1,KNFD,KFLDOFF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAL
USE YOMSC2   , ONLY : NSLBR
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
USE YOMFPG   , ONLY : NFPRGPL, NFPRGPLX
USE YOMCT0   , ONLY : NPROC
USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND
#ifdef DOC

!**** *EXTFPF*  - extracts 2-D fields from gridpoint post-processing file

!     PURPOSE.
!     --------
!        Write out the post-processed fields of the post-processing gridpoint
!        buffer. 
!        Performs a transposision from ordering by the NFPROMAL-based
!        sub-rows of packets used in the gridpoint calculations to an ordering
!        by fields. The result is in the form of an array PREALG dimensioned
!        PREALG containing the global extracted fields sorted out from the 
!        first subdomain to the last subdomain.
!        Before leaving the subroutine, the data is distributed by fields
!        among the "I/O" processors.

!**   INTERFACE.
!     ----------
!       *CALL* *EXTFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!          KNFG     - number of fields to be extracted from work file
!          KNFL     - (local) number of global field treated by my proc.
!          KFIELDS  - number of fields in work file
!          KIOGP    - MIO file reference number
!          KIOBFGP  - number of buffers for IO
!          KBLIOGP  - buffer length for IO
!          LDIOGP   - .TRUE. for real IO
!          PGPBUF   - memory buffer ( used in case of no real IO)
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KSTAF    - first field to be extracted
!          KPCKF    - packing factor
!          KEXPB    - number of bits used for exponent when packing
!          KFPD1    - first dimension of output array PREALG
!          KNFD     - number of fields for each processor
!          KFLDOFF  - offset before the first global field belonging to my proc.
!        OUTPUT:
!          PREALG   - extracted fields (output)

!        IMPLICIT ARGUMENTS
!        --------------------
!          YOMCT0 PARDIM YOMDIM YOMSC2 YOMFPSC2 YOMFPSC2B

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls SC2RDG, MIOBUFR, MIOSREC.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : R. El Khatib 98-08-20 : cleanups ; Remove poles aspect
!                   G. Radnoti   98-09-21: go from circular to continuous
!                                          distribution (optional for the
!                                                       time being)
!        R. El Khatib : 98-10-07 Simplified scanning
!        R. El Khatib : 99-02-04 Remove KFLDPTP, cleanups
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KNFG, KFIELDS, KIOGP, KIOBFGP, KBLIOGP, KNFL
INTEGER_M,INTENT(IN) :: KLENGPB, KSTAF, KPCKF, KEXPB, KFPD1
INTEGER_M,INTENT(IN) :: KNFD(NPROC), KFLDOFF(NPROC)
INTEGER_M,INTENT(IN) :: KSTAGPB(NFPTBSRL)
LOGICAL,INTENT(IN) :: LDIOGP
REAL_B,   INTENT(IN) :: PGPBUF(KLENGPB)

REAL_B,INTENT(OUT)   :: PREALG(KFPD1,KNFL)

!     LOCAL:
REAL_B :: ZGFP(NFPROMAL,KFIELDS), ZREALL(NFPRGPL,KNFG)
INTEGER_M :: IAFPIO(KNFG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLD, IFPCT, IREADS, ISORT, IST, JBSR, JFLD, JFP, JSLBR

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1. INFORMATION ON WORKFILE
!           -----------------------

IF(LDIOGP) THEN
  IREADS=0
  CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
  CALL MIOSREC(KIOGP,IREADS,0,NFPTBSRL,0,0)
ENDIF

!     ------------------------------------------------------------------

!*       2. COPY FROM LOCAL NFPROMAL FORMAT TO LOCAL FIELD FORMAT
!           -----------------------------------------------------

DO JSLBR=NDGSAL,NSLBR
  DO JBSR=1,NFPBSR(JSLBR)

    IFPCT=NFPSTAP(JSLBR)+JBSR
    IST =NFPINT(IFPCT,1)
    IEND=NFPINT(IFPCT,2)

    CALL SC2RDG(NFPROMAL,IFPCT,KFIELDS,KIOGP,1,PGPBUF,KLENGPB,&
     &KSTAGPB(IFPCT),1,LDIOGP,IST,IEND,KPCKF,KEXPB,ZGFP)

    DO JFLD=1,KNFG
      IFLD=JFLD+KSTAF-1
      DO JFP=IST,IEND
        ISORT=NFPSORT(JFP,IFPCT)
        IF (ISORT > 0) THEN
          ZREALL(ISORT,JFLD)=ZGFP(JFP,IFLD)
        ENDIF
      ENDDO
    ENDDO

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3. DISTRIBUTE FIELDS TO "I/O" PROCESSORS
!           -------------------------------------

CALL DIWRGRFP(PREALG,ZREALL,KNFG,KFPD1,NFPRGPL,NFPRGPLX,&
 &NFPRGPIND,NFPRGPNUM,KNFL,KNFD,KFLDOFF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTFPF
