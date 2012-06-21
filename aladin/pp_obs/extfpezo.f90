SUBROUTINE EXTFPEZO(KNFG,KNFL,KFIELDS,KIOGP,KIOBFGP,KBLIOGP,LDIO,&
                    &PGPBUF,KLENGPB,KSTAGPB,KSTAF,KPCKF,KEXPB,&
                    &PREALG,KNFD,KFLDOFF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMFPEZO , ONLY : NFPEL    ,NFPEX    ,NFPEG    ,NSTREFP  ,&
            &NFPROMEL ,NFPEBLKS
#ifdef DOC

!**** *EXTFPEZO*  - extracts 2-D fields from gridpoint ezone buffer/workfile

!     PURPOSE.
!     --------
!        Extract the extension zone of fields from the post-processing
!        gridpoint biperiodicisation buffer.
!        Performs a transposision from ordering by the NFPROMEL-based
!        rows used in the gridpoint calculations to an ordering by fields.
!        The result is in the form of an array PREALG containing the
!        global extracted fields sorted out from the first subdomain to
!        the last subdomain.
!        Before leaving the subroutine, the data is distributed by fields
!        among the "I/O" processors.

!**   INTERFACE.
!     ----------
!       *CALL* *EXTFPEZO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!          KNFG     - number of fields to be extracted from buffer/work file
!          KNFL     - number of extracted fields going to local processor
!          KFIELDS  - total number of fields in buffer/work file
!          KIOGP    - MIO file reference number
!          KIOBFGP  - number of buffers for IO
!          KBLIOGP  - buffer length for IO
!          LDIO     - .TRUE. for real IO
!          PGPBUF   - memory buffer ( used in case of no real IO)
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KSTAF    - first field to be extracted
!          KPCKF    - packing factor
!          KEXPB    - number of bits used for exponent when packing
!          KNFD     - number of fields in each processor
!          KFLDOFF  - offset before the first global field belonging to my proc.
!        OUTPUT:
!          PREALG   - extracted fields (output)

!        IMPLICIT ARGUMENTS
!        --------------------
!           See modules above.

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
!        G. Radnoti: 98:09:24
! based on Mr RYAD's famous routine: EXTFPF

!     MODIFICATIONS.
!     --------------
!       R. El Khatib 99-01-28 Contigus distribution + simplifications
!     -----------------------------------------------------------------
#endif


IMPLICIT NONE


LOGICAL, INTENT(IN)  :: LDIO
INTEGER_M, INTENT(IN)  :: KNFL, KNFG, KFIELDS, KSTAF
INTEGER_M, INTENT(IN)  :: KIOGP, KIOBFGP, KBLIOGP, KPCKF, KEXPB
INTEGER_M, INTENT(IN)  :: KLENGPB, KSTAGPB(NFPEBLKS)
INTEGER_M, INTENT(IN)  :: KFLDOFF(NPROC), KNFD(NPROC)
REAL_B,    INTENT(IN)  :: PGPBUF(KLENGPB)
REAL_B,    INTENT(OUT) :: PREALG(NFPEG,KNFL)

!     ZEFP    : local row from buffer/workfile
!     ZEZONEL : local extension zone for the current chunk of fields
!     IFPED   : number of points treted in each processor
!     IEGPIND : index of each point for each processor
!     IEGPOFF : gridpoint offset after distribution among E-zone processors

REAL_B :: ZEFP(NFPROMEL,KFIELDS), ZEZONEL(NFPEL,KNFG)

INTEGER_M :: IEGPIND(NFPEX,NPROC),IFPED(NPROC),IEGPOFF(NPROC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEBLK, IEND, IFLD, IOFF, IREADS, IST, ISTBLK,&
             &JE, JEL, JFLD, JFP, JROC

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1. INFORMATION ON WORKFILE
!           -----------------------
IF(LDIO) THEN
  IREADS=0
  CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
  CALL MIOSREC(KIOGP,IREADS,0,NFPEBLKS,0,0)
ENDIF


!*       2. COPY FROM LOCAL NFPROMEL FORMAT TO LOCAL FIELD FORMAT
!           -----------------------------------------------------

ISTBLK=1
DO JEL=1,NFPEL,NFPROMEL

  IEBLK=(JEL-1)/NFPROMEL + 1
  IOFF=JEL-1
  IST=1
  IEND=MIN(NFPROMEL,NFPEL-JEL+1)

  CALL SC2RDG(NFPROMEL,IEBLK,KFIELDS,KIOGP,ISTBLK,PGPBUF,&
   &KLENGPB,KSTAGPB(IEBLK),1,LDIO,IST,IEND,KPCKF,KEXPB,ZEFP)

  DO JFLD=1,KNFG
    IFLD=JFLD+KSTAF-1
    DO JFP=IST,IEND
      ZEZONEL(IOFF+JFP,JFLD)=ZEFP(JFP,IFLD)
    ENDDO
  ENDDO

ENDDO


!*       3. TRANSPOSE FROM EZONE-DISTRIBUTED FIELDS TO FIELD-DISTIBUTED EZONE
!           -----------------------------------------------------------------

IF (NFPEL == NFPEG.AND.KNFL == KNFG) THEN

!       Single processor case : plain copy
  PREALG(:,:)=ZEZONEL(:,:)

ELSE

  CALL SUMPIOH(NFPEG,NPROC,NSTREFP,IFPED,IEGPOFF)
  DO JROC=1,NPROC
    IF (IFPED(JROC) > 0) THEN
      DO JE=1,IFPED(JROC)
        IEGPIND(JE,JROC)=IEGPOFF(JROC)+JE
      ENDDO
    ENDIF
  ENDDO

  CALL DIWRGRFP(PREALG,ZEZONEL,KNFG,NFPEG,NFPEL,NFPEX,IEGPIND,&
   &IFPED,KNFL,KNFD,KFLDOFF)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTFPEZO
