SUBROUTINE COMMSPNORM1(KFIELDSL,KFIELDSG,PMLOCAL,PMGLOBAL,KSMAX,KIOMASTER,&
 &KSETV,KLOC)

!**** *COMMSPNORM1* Communicates spectral norm data for fullpos


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMSPNORM1(...)

!        Explicit arguments : KFIELDSL  - local number of fields (input)
!        -------------------- KFIELDSG  - global number of fields (input)
!                             PMLOCAL   - local m wave data   (input)
!                             PMGLOBAL  - global m wave data  (output)
!                             KSMAX     - truncation
!                             KIOMASTER - processor receiving data
!                             KSETV     - V-set each global field belongs to 
!                             KLOC      - local adress for each global field

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-08-08 
!        R. El Khatib 99-02-03 KSMAX and KIOMASTER as arguments 
!        D.Dent       00-01-10 corrections to partitioning in wave space
!        D.Dent       00-09-01 MPE to MPL conversion
!    R. El Khatib : 02-21-20 Fullpos B-level distribution
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRTRW   ,NPRTRV   ,NPROC
USE YOMDIM   , ONLY : NUMP
USE YOMMP    , ONLY : MYSETV   ,NPRCIDS  ,MYPROC   ,NPTRMS   ,NALLMS, NUMPP
USE YOMTAG   , ONLY : MTAGSPNO
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KSMAX, KIOMASTER, KFIELDSL, KFIELDSG
INTEGER_M, INTENT(IN)  :: KSETV(KFIELDSG),KLOC(KFIELDSG)
REAL_B,    INTENT(IN)  :: PMLOCAL(KFIELDSL,NUMP)
REAL_B,    INTENT(OUT) :: PMGLOBAL(KFIELDSG,0:KSMAX)

REAL_B, ALLOCATABLE :: ZSENDBUF(:),ZRECVBUF(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IMSGLEN, ILEN, JFLD, JMLOC, IFLDL
INTEGER_M :: IRECVSETA,IRECVSETB,IOFF,ILENR,IA,IB,JROC
INTEGER_M :: IRECVCOUNTS(NPROC)

! ------------------------------------------------------------------

!     1.    SEND LOCAL DATA TO I/O MASTER PROC.
!           ----------------------------------

ILEN=SIZE(PMLOCAL)
IF(NPROC > 1) THEN
  ALLOCATE(ZSENDBUF(ILEN))
  ZSENDBUF(:) = RESHAPE(PMLOCAL,SHAPE(ZSENDBUF))
  ILENR=0
  DO JROC=1,NPROC
    CALL PE2SET(JROC,IA,IB,IRECVSETA,IRECVSETB)
    IFLDL=COUNT(KSETV==IRECVSETB)
    ILEN=IFLDL*NUMPP(IRECVSETA)
    IRECVCOUNTS(JROC)=ILEN
    ILENR=ILENR+ILEN
  ENDDO
  ALLOCATE(ZRECVBUF(ILENR))
  IF (.NOT.LSYNCSTATS) CALL GSTATS(608,0)
  CALL MPL_GATHERV(ZSENDBUF,KROOT=KIOMASTER,&
   & PRECVBUF=ZRECVBUF,KRECVCOUNTS=IRECVCOUNTS, &
   & CDSTRING='COMMSPNORM1:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(608,1)

  IF (SIZE(PMGLOBAL) > 0 .AND. MYPROC == KIOMASTER) THEN
    IOFF=0
    DO JROC=1,NPROC
      CALL PE2SET(JROC,IA,IB,IRECVSETA,IRECVSETB)
      IFLDL=COUNT(KSETV==IRECVSETB)
      DO JFLD=1,KFIELDSG
        IF (KSETV(JFLD) == IRECVSETB) THEN
          DO JMLOC=1,NUMPP(IRECVSETA)
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            PMGLOBAL(JFLD,IM)=ZRECVBUF(IOFF+(JMLOC-1)*IFLDL+KLOC(JFLD))
          ENDDO
        ENDIF
      ENDDO
      IOFF=IOFF+IRECVCOUNTS(JROC)
    ENDDO
  ENDIF
  DEALLOCATE(ZSENDBUF)
  DEALLOCATE(ZRECVBUF)
ELSE
  PMGLOBAL(:,:)=PMLOCAL(:,:)
ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE COMMSPNORM1
