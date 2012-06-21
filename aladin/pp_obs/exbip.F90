SUBROUTINE EXBIP(LDYN,KBF,KNFG,PREAL,KDIM,KNFL,KNFD,KFLDOFF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPLUX   ,NFPGUX
USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,&
            &NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,&
            &NEXPBFPP ,LIOFPD   ,LIOFPP
USE YOMFPIOE , ONLY : CIOFPE   ,NIOFPE   ,NBLIOFPE ,NIOBFFPE ,&
            &NPCKFFPE ,NEXPBFPE ,LIOFPEZO ,NIOFPED  ,NIOFPEP  ,&
            &NBLIOEDFP,NBLIOEPFP,CIOFPEP  ,CIOFPED  ,LIOFPEP  ,&
            &LIOFPED
USE YOMFPEZO , ONLY : NFPEG    ,EZOBUF   ,NFPEBLKS ,NSTAEDFPB,&
            &NSTAEPFPB,NLENEDFPBL,NLENEPFPBL
USE YOMCT0   , ONLY : NPROC

#ifdef DOC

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
!            LDYN   : .TRUE. if dynamic fields conf. ; else physical fields
!            KBF    : Absolute adress of first field to be extracted
!            KNFG   : Global number of fields to be extracted
!            PREAL  : Data on C+I in input ; on C+I+E in output
!            KDIM   : horizontal dimension of PREAL
!            KNFL   : Local number of fields to be extracted
!            KNFD   : number of fields in each processor
!            KFLDOFF: offset before the first global field belonging to my proc.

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
!       R. El Khatib 99-01-28 Contigus distribution + simplifications
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN)    :: KBF, KNFG, KDIM, KNFL
INTEGER_M, INTENT(IN)    :: KFLDOFF(NPROC), KNFD(NPROC)
LOGICAL, INTENT(IN)    :: LDYN
REAL_B,    INTENT(INOUT) :: PREAL(KDIM,KNFL)

!     ZEZONE : extracted and field-distributed global extension zone
!     ZWORK  : working array
REAL_B :: ZWORK(KDIM), ZEZONE(NFPEG,KNFL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISTART, ISUM, ISUMCI, ISUME, JDOM, JFLD, JLAT, JLON


!     ------------------------------------------------------------------


!*    1. EXTRACT EXTENSION ZONE FROM BUFFER AND DISTRIBUTE TO "I/O" PROCS
!        ----------------------------------------------------------------

IF (LDYN) THEN
  CALL EXTFPEZO(KNFG,KNFL,NFPDYNB,NIOFPED,NIOBFFPE,NBLIOEDFP,&
   &LIOFPED,EZOBUF,NLENEDFPBL,NSTAEDFPB,KBF,NPCKFFPE,NEXPBFPE,&
   &ZEZONE,KNFD,KFLDOFF)
ELSE
  CALL EXTFPEZO(KNFG,KNFL,NFPPHYB,NIOFPEP,NIOBFFPE,NBLIOEPFP,&
   &LIOFPEP,EZOBUF,NLENEPFPBL,NSTAEPFPB,KBF,NPCKFFPE,NEXPBFPE,&
   &ZEZONE,KNFD,KFLDOFF)
ENDIF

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
        ZWORK(ISUM)=PREAL(ISUMCI,JFLD)
      ENDDO
      DO JLON=ISTART,NLON(JDOM)
        ISUME=ISUME+1
        ISUM=ISUM+1
        ZWORK(ISUM)=ZEZONE(ISUME,JFLD)
      ENDDO
    ENDDO
  ENDDO
  PREAL(1:ISUM,JFLD)=ZWORK(1:ISUM)
ENDDO

END SUBROUTINE EXBIP
