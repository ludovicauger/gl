SUBROUTINE EXTFPEZO(KNFG,KNFL,KFIELDS,PGPBUF,KLENGPB,KSTAGPB,KSTAF,PREALG,&
 & KNFD,KFLDOFF)  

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
!          PGPBUF   - memory buffer ( used in case of no real IO)
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KSTAF    - first field to be extracted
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
!      Calls SC2RDGFP.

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
!       R. Randriamampianina 00-11-02 Remove all *IO* 
!       R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!       K. Yessad    : 31-01-2007 Cleanings + adapt call to DIWRGRFP.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMFPEZO , ONLY : NFPEL    ,NFPEX    ,NFPEG    ,NSTREFP  ,&
 & NFPROMEL ,NFPEBLKS,NEFPSTART,NEFPEND
USE YOMTAG   , ONLY : MTAGDISTGP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNFL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLENGPB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPBUF(KLENGPB) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAGPB(NFPEBLKS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAF 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PREALG(NFPEG,KNFL) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFD(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDOFF(NPROC) 

!     ------------------------------------------------------------------

!     ZEFP    : local row from buffer/workfile
!     ZEZONEL : local extension zone for the current chunk of fields
!     IFPED   : number of points treted in each processor
!     IEGPIND : index of each point for each processor
!     IEGPOFF : gridpoint offset after distribution among E-zone processors

REAL(KIND=JPRB) :: ZEFP(NFPROMEL,KFIELDS), ZEZONEL(NFPEL,KNFG)

INTEGER(KIND=JPIM) :: IEGPIND(NFPEX,NPROC),IFPED(NPROC),IEGPOFF(NPROC)

INTEGER(KIND=JPIM) :: JBLOC, IEND, IFLD, IOFF, IST, JE, JFLD, JFP, JROC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "diwrgrfp.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sumpioh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EXTFPEZO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. COPY FROM LOCAL NFPROMEL FORMAT TO LOCAL FIELD FORMAT
!           -----------------------------------------------------

DO JBLOC=1,NFPEBLKS

  IST =NEFPSTART(JBLOC)
  IEND=NEFPEND(JBLOC)
  IOFF=(JBLOC-1)*NFPROMEL

  CALL SC2RDGFP(NFPROMEL,KFIELDS,PGPBUF,KSTAGPB(JBLOC),IST,IEND,ZEFP)

  DO JFLD=1,KNFG
    IFLD=JFLD+KSTAF-1
    DO JFP=IST,IEND
      ZEZONEL(IOFF+JFP,JFLD)=ZEFP(JFP,IFLD)
    ENDDO
  ENDDO

ENDDO

!     ------------------------------------------------------------------

!*       2. TRANSPOSE FROM EZONE-DISTRIBUTED FIELDS TO FIELD-DISTIBUTED EZONE
!           -----------------------------------------------------------------

IF (NFPEL == NFPEG.AND.KNFL == KNFG) THEN

  ! Single processor case : plain copy
  DO JFLD=1,KNFG
    DO JFP=1,NFPEG
      PREALG(JFP,JFLD)=ZEZONEL(JFP,JFLD)
    ENDDO
  ENDDO

ELSE

  CALL SUMPIOH(NFPEG,NPROC,NSTREFP,IFPED,IEGPOFF)
  DO JROC=1,NPROC
    IF (IFPED(JROC) > 0) THEN
      DO JE=1,IFPED(JROC)
        IEGPIND(JE,JROC)=IEGPOFF(JROC)+JE
      ENDDO
    ENDIF
  ENDDO

  CALL DIWRGRFP(MTAGDISTGP,KNFG,NFPEG,NFPEL,NFPEX,KNFL, &
   & IEGPIND,IFPED,KNFD,KFLDOFF,ZEZONEL,PREALG)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EXTFPEZO',1,ZHOOK_HANDLE)
END SUBROUTINE EXTFPEZO
