SUBROUTINE SUMP_DILA(KDGLG,KDGNH,KPROC,KMYPROC,KOUTENV,&
 & KDGNHX,KDGNHL0,KDGNHL,KDGLL,KPROCGL,KGLG,KGLG0)

!**** *SUMP_DILA * - Routine to initialize parallel environment for conf 911
!                    Distribution for latitudes.

!     Purpose.
!     --------
!      see above

!**   Interface.
!     ----------
!        *CALL* *SUMP_DILA*

!        Explicit arguments :
!        --------------------

!          INPUT:
!           KDGLG     : DM-global number of latitudes.
!           KDGNH     : DM-global number of latitudes (North hem. only).
!           KPROC     : Number of processors.
!           KMYPROC   : My processor.
!           KOUTENV   : Contains printings environment variables.

!          OUTPUT:
!           KDGNHX    : Max of DM-local number of latitudes (North hem. only).
!           KDGNHL0   : DM-local number of latitudes for all procs
!                       (North hem. only).
!           KDGNHL    : DM-local number of latitudes for the current proc
!                       (North hem. only).
!           KDGLL     : DM-local number of latitudes for the current proc.
!           KPROCGL   : number of the proc. which treats the current latitude.
!           KGLG      : gives the DM-global latitude from the DM-local one
!                       (current processor only).
!           KGLG0     : gives the DM-global latitude from the DM-local one
!                       (all processors).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad (CNRM/GMAP)

!     Modifications.
!     --------------
!        Original   : July 2005
!        K. Yessad (June 2009): externalisation.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)   :: KDGLG
INTEGER(KIND=JPIM),INTENT(IN)   :: KDGNH
INTEGER(KIND=JPIM),INTENT(IN)   :: KPROC
INTEGER(KIND=JPIM),INTENT(IN)   :: KMYPROC
INTEGER(KIND=JPIM),INTENT(IN)   :: KOUTENV(4)
INTEGER(KIND=JPIM),INTENT(OUT)  :: KDGNHX
INTEGER(KIND=JPIM),INTENT(OUT)  :: KDGNHL0(KPROC)
INTEGER(KIND=JPIM),INTENT(OUT)  :: KDGNHL
INTEGER(KIND=JPIM),INTENT(OUT)  :: KDGLL
INTEGER(KIND=JPIM),INTENT(OUT)  :: KPROCGL(KDGLG)
INTEGER(KIND=JPIM),INTENT(OUT)  :: KGLG(KDGLG)
INTEGER(KIND=JPIM),INTENT(OUT)  :: KGLG0(KDGLG,KPROC)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROC, IGLG, JGLLOC, JGLG
INTEGER(KIND=JPIM) :: IULOUT, IPRINTLEV
LOGICAL :: LLP2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMP_DILA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IULOUT=KOUTENV(1) ! output logical unit
IPRINTLEV=KOUTENV(2) ! option for printings
LLP2 = IPRINTLEV>0 .AND. (KOUTENV(4) == 1)

KDGNHX=KDGNH/KPROC+1
IF(KPROC*(KDGNH/KPROC) == KDGNH) KDGNHX=KDGNHX-1

! * Compute the number of latitudes (Northern hemisphere)
!   used by each processor.
DO JROC=1,KPROC
  KDGNHL0(JROC)=KDGNH/KPROC
ENDDO
DO JROC=1,MOD(KDGNH,KPROC)
  KDGNHL0(JROC)=KDGNHL0(JROC)+1
ENDDO
KDGNHL=KDGNHL0(KMYPROC)
KDGLL=2*KDGNHL

! * KPROCGL: number of the processor which treats the current latitude.
!   KGLG(jglloc): gives the DM-global latitude.
KGLG(1:KDGLG)=-999
IGLG=0
DO JROC=1,KPROC
  DO JGLLOC=1,KDGNHL0(JROC)
    IGLG=IGLG+1
    KPROCGL(IGLG)=JROC
    KPROCGL(KDGLG+1-IGLG)=JROC
    IF (JROC == KMYPROC) THEN
      KGLG(JGLLOC)=IGLG
      KGLG(KDGLL+1-JGLLOC)=KDGLG+1-IGLG
    ENDIF
    KGLG0(JGLLOC,JROC)=IGLG
    KGLG0(2*KDGNHL0(JROC)+1-JGLLOC,JROC)=KDGLG+1-IGLG
  ENDDO
ENDDO

!     ------------------------------------------------------------------

! * Printings:

IF (LLP2) THEN
  WRITE(IULOUT,'(A)')
  WRITE(IULOUT,'(A)') ' --- SUMP_DILA:'
  WRITE(IULOUT,'(A)') ' KDGNHL0:'
  WRITE(IULOUT,'(16(1X,I4))') (KDGNHL0(JROC), JROC=1,KPROC)
  WRITE(IULOUT,'(A,1X,I4)') ' KDGNHL:',KDGNHL
  WRITE(IULOUT,'(A,1X,I4)') ' KDGLL:',KDGLL
  WRITE(IULOUT,'(A)') ' KPROCGL:'
  WRITE(IULOUT,'(16(1X,I4))') (KPROCGL(JGLG), JGLG=1,KDGLG)
  WRITE(IULOUT,'(A)') ' KGLG:'
  WRITE(IULOUT,'(16(1X,I4))') (KGLG(JGLLOC), JGLLOC=1,KDGLL)
  CALL FLUSH(IULOUT)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMP_DILA',1,ZHOOK_HANDLE)
END SUBROUTINE SUMP_DILA
