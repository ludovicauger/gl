SUBROUTINE OBSOP_VARNO_SUBSET(KVNMRQ,KDLEN,KMXBDY,KVNM,KCOUNT,KMXCOUNT,KPNLV)

! Find the subset of observations associated with one varno, i.e.
! the set of data that will be treated by a single observation operator

! This is a transitional approach during OOPS cleaning. New ODB access
! functions should remove the need for this in the future.

! MODIFICATIONS
! -------------

! A. Geer      27 May 2015  FIRST VERSION: code moved out of old "hop"

! -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KVNMRQ(KDLEN,KMXBDY) ! Varnos from ODB
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN                ! Number of obs
INTEGER(KIND=JPIM),INTENT(IN) :: KMXBDY               ! Max number of datums
INTEGER(KIND=JPIM),INTENT(IN) :: KVNM                ! Required varno
INTEGER(KIND=JPIM),INTENT(OUT) :: KCOUNT(KDLEN)       ! Number of matching varnos per obs
INTEGER(KIND=JPIM),INTENT(OUT) :: KMXCOUNT            ! Required varno
INTEGER(KIND=JPIM),INTENT(OUT) :: KPNLV(KDLEN,KMXBDY) ! Indexing back to the full ODB array

INTEGER(KIND=JPIM) :: JBODY, JOBS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('OBSOP_VARNO_SUBSET',0,ZHOOK_HANDLE)

KCOUNT(:)=0
DO JBODY=1,KMXBDY
  DO JOBS = 1,KDLEN
    IF(KVNMRQ(JOBS,JBODY) == KVNM) THEN
      KCOUNT(JOBS)=KCOUNT(JOBS)+1
      KPNLV(JOBS,KCOUNT(JOBS))=JBODY
    ENDIF
  ENDDO
ENDDO
KMXCOUNT=MAXVAL(KCOUNT)

IF (LHOOK) CALL DR_HOOK('OBSOP_VARNO_SUBSET',1,ZHOOK_HANDLE)

END SUBROUTINE OBSOP_VARNO_SUBSET
