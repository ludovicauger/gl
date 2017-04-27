SUBROUTINE DISGRIDFP(KTAGDISTGP,KNFG,KDIMGP,KGPL,KGPLX,KNFL, &
 & KGPIND,KGPD,KNFD,KFLDOFF,PREALG,PREALL)

!**** *DISGRIDFP* - Routine to send and receive all distributed output 
!                  grid point fields for FULL-POS fields

!     Purpose.
!     --------
!       To transpose a field-distributed set of global gridpoint fields to 
!       a gridpoint-distributed set of fields.

!**   Interface.
!     ----------
!        *CALL* *DISGRIDFP*

!        Explicit arguments :
!        --------------------

!        * INPUT:
!        KTAGDISTGP: tag for processor communication.
!        KNFG   : global number of fields
!        KDIMGP : first dimension of PREALG (over-dimensioning for gridpoints)
!        KGPL   : number of gridpoints on the processor at output distribution
!        KGPLX  : maximum number of gridpoints (taken among all processors)
!        KNFL   : number of local fields on output distribution
!        KGPIND : KGPIND(i,j)=k mean: i-th gridpoint on j-th processor is k-th
!                 global gp 
!        KGPD   : number of gridpoints on each processor
!        KNFD   : number of fields on output distribution for each processor
!        KFLDOFF: offset to the first local field for each processor
!        PREALG : field-distributed gridpoints

!        * OUTPUT:
!        PREALL : gridpoint-distributed fields

!        Implicit arguments :
!        --------------------
!           See modules above.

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
!      G. Radnoti
!      Original : 98-10

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad   : 31-Jan-2007: cleaning, tag becomes dummy argument.
!      R. El Khatib 07-Aug-2013 Optimization
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     -------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMMP0    , ONLY : MYPROC, NPRCIDS, NPROC
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_WAIT, JP_NON_BLOCKING_STANDARD

!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KTAGDISTGP
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMGP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPIND(KGPLX,NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPD(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFD(NPROC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDOFF(NPROC) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREALG(KDIMGP,KNFL)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PREALL(KGPL,KNFG)

!     -------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ITAG, JROC, IR, IRMAX, II, IFLDLOC, IFLDG, JI
INTEGER(KIND=JPIM) :: ISENDS(NPROC), IRECVS(NPROC), IOFFPROC

REAL(KIND=JPRB) :: ZDUM(2)

INTEGER(KIND=JPIM), ALLOCATABLE :: IREQ(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -------------------------------------------------------------------------

#include "abor1.intfb.h"

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DISGRIDFP',0,ZHOOK_HANDLE)

!     -------------------------------------------------------------------------

!*     0. PREPARATIONS
!         ------------

IF (KNFL /= KNFD(MYPROC)) THEN
  CALL ABOR1('DISGRIDFP : INTERNAL ERROR KNFL/KNFD')
ENDIF
IF (KGPL /= KGPD(MYPROC)) THEN
  CALL ABOR1('DISGRIDFP : INTERNAL ERROR KGPL/KGPD')
ENDIF
IF (KGPLX < MAXVAL(KGPD)) THEN
  CALL ABOR1('DISGRIDFP : INTERNAL ERROR KGPLX/KGPD')
ENDIF

!     -------------------------------------------------------------------------

!*     1. NON-BLOCKING PEER-TO-PEER COMMUNICATIONS
!         ----------------------------------------

IRMAX=2*NPROC*KNFG ! Maximum number of send/recv requests
ALLOCATE(IREQ(IRMAX))
IR=0

!      1.1 Post recv first

DO JROC = 1, NPROC
  IRECVS(JROC)=KGPL*KNFD(JROC)
ENDDO
DO JROC = 1, NPROC
  IF (IRECVS(JROC) > 0 .AND. JROC /= MYPROC) THEN
    ITAG = KTAGDISTGP + JROC
    IR=IR+1
    CALL MPL_RECV(PREALL(:,KFLDOFF(JROC)+1:KFLDOFF(JROC)+KNFD(JROC)), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQ(IR), &
     & KOUNT=IRECVS(JROC),KSOURCE=NPRCIDS(JROC),KTAG=ITAG,CDSTRING='DISGRIDFP:')  
  ENDIF
ENDDO

!      1.2 Sends

DO JROC = 1, NPROC
  ISENDS(JROC)=KGPD(JROC)*KNFL
ENDDO
ALLOCATE(ZBUF(SUM(ISENDS(:))))
IOFFPROC=0
DO JROC = 1, NPROC
  IF (ISENDS(JROC) > 0 .AND. JROC /= MYPROC) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JI,IFLDLOC,II)
    DO JI=1,KGPD(JROC)*KNFL
      IFLDLOC=(JI-1)/KGPD(JROC)+1
      II=JI-((IFLDLOC-1)*KGPD(JROC))
      ZBUF(JI+IOFFPROC)=PREALG(KGPIND(II,JROC),IFLDLOC)
    ENDDO
!$OMP END PARALLEL DO
    ITAG = KTAGDISTGP + MYPROC
    IR=IR+1
    CALL MPL_SEND(ZBUF(IOFFPROC+1:IOFFPROC+ISENDS(JROC)),KDEST=NPRCIDS(JROC), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQ(IR), &
     & KTAG=ITAG,CDSTRING='DISGRIDFP:')  
    IOFFPROC=IOFFPROC+ISENDS(JROC)
  ENDIF
ENDDO

!      1.3 Local contribution

IF (KGPL*KNFL > 0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JI,IFLDLOC,II,IFLDG)
  DO JI=1,KGPL*KNFL
    IFLDLOC=(JI-1)/KGPL+1
    II=JI-((IFLDLOC-1)*KGPL)
    IFLDG=KFLDOFF(MYPROC)+IFLDLOC
    PREALL(II,IFLDG)=PREALG(KGPIND(II,MYPROC),IFLDLOC)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!      1.4 Wait completion of communications

IF (IR > 0) THEN
  CALL MPL_WAIT(ZDUM,KREQUEST=IREQ(1:IR),CDSTRING='DISGRIDFP: WAIT FOR SENDS/RECVS')
ENDIF
DEALLOCATE(IREQ)
DEALLOCATE(ZBUF)

!     ------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DISGRIDFP',1,ZHOOK_HANDLE)
END SUBROUTINE DISGRIDFP
