SUBROUTINE DIWRGRIDALLTOALL (PBUF, KNFD, KFLDOFF, KHDRS, PGPG)


! A substitute to diwgrid_mod.F90 using mpi_alltoallv
! 17/01/2011 : P.Marguinaud

! All arguments have the meaning as in diwrgrid_mod.F90
! It may be necessary to do several alltoall operations,
! depending on the maximum value of KNFD.
! It is assumed here that PBUF elements are contiguous; otherwise
! this routine will not work. 
! On output, field elements are not ordered properly

USE PARKIND1,   ONLY : JPIM, JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK

USE YOMCT0,     ONLY : NPROC
USE YOMMP,      ONLY : MYPROC
USE YOMGEM,     ONLY : NGPTOT
USE YOMMPEXTRA, ONLY : NGPTOTBYPROC

USE MPL_MPIF,   ONLY : MPI_REAL8
USE MPL_DATA_MODULE, &
              & ONLY : OML_MY_THREAD, MPL_COMM_OML

IMPLICIT NONE

REAL (KIND=JPRB),    INTENT (IN)   :: PBUF (:,:)     ! Assume this array is contiguous
INTEGER (KIND=JPIM), INTENT (IN)   :: KNFD (:)
INTEGER (KIND=JPIM), INTENT (IN)   :: KFLDOFF (:)
INTEGER (KIND=JPIM), INTENT (IN)   :: KHDRS
REAL (KIND=JPRB),    INTENT (OUT), &
                & OPTIONAL, TARGET :: PGPG (:,:)

#include "abor1.intfb.h"

INTEGER (KIND=JPIM) :: ISENDCOUNTS (NPROC)
INTEGER (KIND=JPIM) :: ISDISPLS    (NPROC)
INTEGER (KIND=JPIM) :: IRECVCOUNTS (NPROC)
INTEGER (KIND=JPIM) :: IRDISPLS    (NPROC)

INTEGER (KIND=JPIM)       :: JROC
REAL (KIND=JPRB), POINTER :: ZGPG(:)
REAL (KIND=JPRB), TARGET  :: ZDUM(1)
INTEGER (KIND=JPIM)       :: IROUND
INTEGER (KIND=JPIM)       :: IROUNDTOT
LOGICAL                   :: LLRECV
INTEGER (KIND=JPIM)       :: ICOMM
INTEGER (KIND=JPIM)       :: ITID
INTEGER (KIND=JPIM)       :: IERROR

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('DIWRGRIDALLTOALL',0,ZHOOK_HANDLE)

ITID  = OML_MY_THREAD ()
ICOMM = MPL_COMM_OML (ITID)


IROUNDTOT = MAXVAL (KNFD)

DO IROUND = 1, IROUNDTOT

  LLRECV = KNFD (MYPROC) >= IROUND

  IF (LLRECV) THEN
    IF (PRESENT (PGPG)) THEN
      ZGPG => PGPG (KHDRS+1:,IROUND)
    ELSE
      CALL ABOR1 ("DIWRGRIDALLTOALL: PGPG IS MANDATORY WHEN KNFD(MYPROC) >= 1")
    ENDIF
  ELSE
    ZGPG => ZDUM
  ENDIF


! Send parameters

  DO JROC = 1, NPROC
    IF (KNFD (JROC) >= IROUND) THEN
      ISENDCOUNTS (JROC) = NGPTOT
      ISDISPLS    (JROC) = (KFLDOFF (JROC) + (IROUND-1)) * NGPTOT
    ELSE
      ISENDCOUNTS (JROC) = 0
      ISDISPLS    (JROC) = 0
    ENDIF
  ENDDO

! Recv parameters

  IF (LLRECV) THEN

    DO JROC = 1, NPROC
            
      IRECVCOUNTS (JROC) = NGPTOTBYPROC (JROC)

      IF (JROC == 1) THEN
        IRDISPLS (JROC) = 0
      ELSE
        IRDISPLS (JROC) = IRDISPLS (JROC-1) + IRECVCOUNTS (JROC-1)
      ENDIF

    ENDDO

  ELSE

    IRECVCOUNTS = 0
    IRDISPLS    = 0

  ENDIF

! AllToAll
 
  CALL MPI_ALLTOALLV(PBUF(1,1), ISENDCOUNTS, ISDISPLS,   & 
                   & MPI_REAL8, ZGPG(1),                 &
                   & IRECVCOUNTS, IRDISPLS, MPI_REAL8,   &
                   & ICOMM, IERROR)


ENDDO


IF (LHOOK) CALL DR_HOOK ('DIWRGRIDALLTOALL',1,ZHOOK_HANDLE)


END SUBROUTINE DIWRGRIDALLTOALL
