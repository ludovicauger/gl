SUBROUTINE INCFPEZO(KNFG,KNFL,KFIELDS,KIOGP,KIOBFGP,KBLIOGP,LDIO,&
                    &PGPBUF,KLENGPB,KSTAGPB,KSTAF,KPCKF,KEXPB,&
                    &PREALG,KNFD,KFLDOFF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMFPEZO , ONLY : NFPEL    ,NFPEX    ,NFPEG    ,NSTREFP  ,&
            &NFPROMEL ,NFPEBLKS
#ifdef DOC

!**** *INCFPEZO*  - include 2-D fields in gridpoint ezone buffer/workfile

!     PURPOSE.
!     --------
!        Include the global extension zone of fields in the post-processing
!        gridpoint E-zone distributed buffer.
!        Performs a transposision from ordering by fields to an ordering by the
!        NFPROMEL-based rows used in the gridpoint calculations.
!        Before leaving the subroutine, the data is distributed by fields
!        among the "I/O" processors.

!**   INTERFACE.
!     ----------
!       *CALL* *INCFPEZO*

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
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KSTAF    - first field to be extracted
!          KPCKF    - packing factor
!          KEXPB    - number of bits used for exponent when packing
!          KNFD     - number of fields in each processor
!          KFLDOFF  - offset before the first global field belonging to my proc.
!          PREALG   - extracted fields (output)
!        OUTPUT:
!          PGPBUF   - memory buffer ( used in case of no real IO)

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
!       R. El Khatib 99-02-16 Symetry with EXTFPEZO
!     -----------------------------------------------------------------
#endif


IMPLICIT NONE


LOGICAL, INTENT(IN)  :: LDIO
INTEGER_M, INTENT(IN)  :: KNFL, KNFG, KFIELDS, KSTAF
INTEGER_M, INTENT(IN)  :: KIOGP, KIOBFGP, KBLIOGP, KPCKF, KEXPB
INTEGER_M, INTENT(IN)  :: KLENGPB, KSTAGPB(NFPEBLKS)
INTEGER_M, INTENT(IN)  :: KFLDOFF(NPROC), KNFD(NPROC)
REAL_B,    INTENT(IN)  :: PREALG(NFPEG,KNFL)
REAL_B,    INTENT(OUT) :: PGPBUF(KLENGPB)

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
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1. TRANSPOSE FROM FIELD-DISTIBUTED EZONE TO EZONE-DISTRIBUTED FIELDS
!           -----------------------------------------------------------------

IF (NFPEL == NFPEG.AND.KNFL == KNFG) THEN

!       Single processor case : plain copy
  ZEZONEL(:,:)=PREALG(:,:)

ELSE

  CALL SUMPIOH(NFPEG,NPROC,NSTREFP,IFPED,IEGPOFF)
  DO JROC=1,NPROC
    IF (IFPED(JROC) > 0) THEN
      DO JE=1,IFPED(JROC)
        IEGPIND(JE,JROC)=IEGPOFF(JROC)+JE
      ENDDO
    ENDIF
  ENDDO

  CALL DISGRIDFP(PREALG,ZEZONEL,KNFG,NFPEG,NFPEL,NFPEX,IEGPIND,&
   &IFPED,KNFL,KNFD,KFLDOFF)

ENDIF


!*       2. INFORMATION ON WORKFILE
!           -----------------------

IF(LDIO) THEN
  IREADS=0
  CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
  CALL MIOSREC(KIOGP,IREADS,0,NFPEBLKS,0,0)
ENDIF


!*       3. COPY FROM FIELD FORMAT TO LOCAL NFPROMEL FORMAT
!           ------------------------------------------------

ISTBLK=1
DO JEL=1,NFPEL,NFPROMEL

  IEBLK=(JEL-1)/NFPROMEL + 1
  IOFF=JEL-1
  IST=1
  IEND=MIN(NFPROMEL,NFPEL-JEL+1)

  IF (KFIELDS /= KNFG) THEN
!         Read the fields that will not be overwritten
    CALL SC2RDG(NFPROMEL,IEBLK,KFIELDS,KIOGP,ISTBLK,PGPBUF,&
     &KLENGPB,KSTAGPB(IEBLK),1,LDIO,IST,IEND,KPCKF,KEXPB,ZEFP)
  ENDIF

  DO JFLD=1,KNFG
    IFLD=JFLD+KSTAF-1
    DO JFP=IST,IEND
      ZEFP(JFP,IFLD)=ZEZONEL(IOFF+JFP,JFLD)
    ENDDO
  ENDDO

  CALL SC2WRG(NFPROMEL,IEBLK,KFIELDS,KIOGP,ISTBLK,PGPBUF,&
   &KLENGPB,KSTAGPB(IEBLK),1,LDIO,IST,IEND,KPCKF,KEXPB,ZEFP)

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE INCFPEZO
