SUBROUTINE EXBIP(KBF,KNFG,PREAL,KDIM,KNFL,KNFD,KFLDOFF,KFIELDS,KHDRS)

!**** *EXBIP*  - Extract biperiodicised data

!     PURPOSE.
!     --------
!        To extract biperiodicised data and merge it with the core data
!        in one single array
!        (in input, the core data is stored on the left hand side of the array)

!**   INTERFACE.
!     ----------
!       *CALL* *EXBIP*

!        EXPLICIT ARGUMENTS
!        ------------------
!            KBF    : Absolute adress of first field to be extracted
!            KNFG   : Global number of fields to be extracted
!            PREAL  : Data on C+I in input ; on C+I+E in output
!            KDIM   : horizontal dimension of PREAL
!            KNFL   : Local number of fields to be extracted
!            KNFD   : number of fields in each processor
!            KFLDOFF: offset before the first global field belonging to my proc.
!            KFIELDS: Number of fields in buffer to extract

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls EXTFPEZO

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!       G. Radnoti

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P. Marguinaud 26-Apr-2012 Add extra argument KHDRS (IO server header size)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPDOM
USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPLUX   ,NFPGUX
USE YOMFPEZO , ONLY : NFPEG
USE YOMDFPB  , ONLY : HEFPBUF  ,NESTAHFP ,NELENHFP
USE YOMCT0   , ONLY : NPROC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFG 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PREAL(:,:) ! KHDRS+KDIM,KNFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFD(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDOFF(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL :: KHDRS

!     ------------------------------------------------------------------

!     ZEZONE : extracted and field-distributed global extension zone
!     ZWORK  : working array
REAL(KIND=JPRB) :: ZWORK(KDIM), ZEZONE(NFPEG,KNFL)

INTEGER(KIND=JPIM) :: ISTART, ISUM, ISUMCI, ISUME, JDOM, JFLD, JLAT, JLON, IHDRS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "extfpezo.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EXBIP',0,ZHOOK_HANDLE)

IHDRS = 0
IF (PRESENT (KHDRS)) IHDRS = KHDRS

!     ------------------------------------------------------------------

!*    1. EXTRACT EXTENSION ZONE FROM BUFFER AND DISTRIBUTE TO "I/O" PROCS
!        ----------------------------------------------------------------

CALL EXTFPEZO(KNFG,KNFL,KFIELDS,HEFPBUF,NELENHFP,NESTAHFP,KBF,ZEZONE,KNFD, &
 & KFLDOFF)  

!*    2. MOVE C+I+E DATA AT THE RIGHT PLACE IN THE OUTPUT ARRAY
!        ------------------------------------------------------

DO JFLD=1,KNFL
  ISUM=0
  ISUMCI=0
  ISUME=0
  DO JDOM=1,NFPDOM
    DO JLAT=1,NLAT(JDOM)
      ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
      DO JLON=1,ISTART-1
        ISUMCI=ISUMCI+1
        ISUM=ISUM+1
        ZWORK(ISUM)=PREAL(IHDRS+ISUMCI,JFLD)
      ENDDO
      DO JLON=ISTART,NLON(JDOM)
        ISUME=ISUME+1
        ISUM=ISUM+1
        ZWORK(ISUM)=ZEZONE(ISUME,JFLD)
      ENDDO
    ENDDO
  ENDDO
  PREAL(IHDRS+1:IHDRS+ISUM,JFLD)=ZWORK(1:ISUM)
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EXBIP',1,ZHOOK_HANDLE)
END SUBROUTINE EXBIP
