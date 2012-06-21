SUBROUTINE INCFPEZO(KNFG,KNFL,KFIELDS,PGPBUF,KLENGPB,KSTAGPB,KSTAF,PREALG,&
 & KNFD,KFLDOFF)  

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
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KSTAF    - first field to be extracted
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
!       R. Randriamampianina 00-11-02 remove all *IO*  
!       R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!       K. Yessad    : 31-01-2007 Cleanings + adapt call to DISGRIDFP.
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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPBUF(KLENGPB) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAGPB(NFPEBLKS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREALG(NFPEG,KNFL) 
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

#include "disgridfp.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"
#include "sumpioh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INCFPEZO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. TRANSPOSE FROM FIELD-DISTIBUTED EZONE TO EZONE-DISTRIBUTED FIELDS
!           -----------------------------------------------------------------

IF (NFPEL == NFPEG.AND.KNFL == KNFG) THEN

  ! Single processor case : plain copy
  DO JFLD=1,KNFG
    DO JFP=1,NFPEG
      ZEZONEL(JFP,JFLD)=PREALG(JFP,JFLD)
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

  CALL DISGRIDFP(MTAGDISTGP,KNFG,NFPEG,NFPEL,NFPEX,KNFL, &
   & IEGPIND,IFPED,KNFD,KFLDOFF,PREALG,ZEZONEL)

ENDIF

!     ------------------------------------------------------------------

!*       2. COPY FROM FIELD FORMAT TO LOCAL NFPROMEL FORMAT
!           ------------------------------------------------

DO JBLOC=1,NFPEBLKS

  IST =NEFPSTART(JBLOC)
  IEND=NEFPEND(JBLOC)
  IOFF=(JBLOC-1)*NFPROMEL

  IF (KFIELDS /= KNFG) THEN
    ! Read the fields that will not be overwritten
    CALL SC2RDGFP(NFPROMEL,KFIELDS,PGPBUF,KSTAGPB(JBLOC),IST,IEND,ZEFP)
  ENDIF

  DO JFLD=1,KNFG
    IFLD=JFLD+KSTAF-1
    DO JFP=IST,IEND
      ZEFP(JFP,IFLD)=ZEZONEL(IOFF+JFP,JFLD)
    ENDDO
  ENDDO

  CALL SC2WRGFP(NFPROMEL,KFIELDS,PGPBUF,KSTAGPB(JBLOC),IST,IEND,ZEFP)

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INCFPEZO',1,ZHOOK_HANDLE)
END SUBROUTINE INCFPEZO
