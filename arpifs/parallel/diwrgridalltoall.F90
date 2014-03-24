SUBROUTINE DIWRGRIDALLTOALL (PGPL, KNFD, KFLDOFF, YDGPLG)

!**** *DIWRGRIDALLTOALL*  - A substitute to diwgrid_mod.F90 using mpi_alltoallv

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      18/06/2012 : P.Marguinaud : Cleaning + refactor
!      11/09/2012 : P.Marguinaud : Refactor using IOMULTIBUF_MOD
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!---------------------------------------------------------------------------------

! All arguments have the meaning as in diwrgrid_mod.F90
! It may be necessary to do several alltoall operations,
! depending on the maximum value of KNFD.
! It is assumed here that PGPL elements are contiguous; otherwise
! this routine will not work. 
! On output, field elements are not ordered properly

USE PARKIND1,   ONLY : JPIM, JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMMP0,     ONLY : NPROC, MYPROC, LWRGRIDUNSCRAMBLE
USE YOMMPEXTRA, ONLY : NGPTOTBYPROC
USE YOMGEM    , ONLY : YRGEM
USE MPL_MPIF,   ONLY : MPI_REAL8
USE MPL_MODULE, ONLY : MPL_COMM_OML
USE OML_MOD,    ONLY : OML_MY_THREAD
USE IOMULTIBUF_MOD, ONLY : IOMULTIBUF,          &
                         & IOMULTIBUF_SIZE_IDX, & 
                         & IOMULTIBUF_INIT_IDX, & 
                         & IOMULTIBUF_INCR_IDX

IMPLICIT NONE

REAL (KIND=JPRB),    INTENT (IN)   :: PGPL (:,:) ! Assume this array is contiguous; YRGEM%NGPTOT,number of fields
INTEGER (KIND=JPIM), INTENT (IN)   :: KNFD (:)
INTEGER (KIND=JPIM), INTENT (IN)   :: KFLDOFF (:)
TYPE (IOMULTIBUF),   INTENT (INOUT), &
                & OPTIONAL, TARGET :: YDGPLG (:)

#include "abor1.intfb.h"
#include "diwrgridunscramble.intfb.h"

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
LOGICAL                   :: LLOUT
LOGICAL                   :: LLALC
INTEGER (KIND=JPIM)       :: ICOMM
INTEGER (KIND=JPIM)       :: ITID
INTEGER (KIND=JPIM)       :: IFNUM
INTEGER (KIND=JPIM)       :: IERROR
INTEGER (KIND=JPIM)       :: IY, JY
TYPE (IOMULTIBUF), POINTER :: YLGPIL (:), YLGPOL (:)


REAL (KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK ('DIWRGRIDALLTOALL',0,ZHOOK_HANDLE)

LLOUT = PRESENT (YDGPLG)
LLALC = .FALSE.

IF (LLOUT) THEN
 
  CALL IOMULTIBUF_SIZE_IDX (YDGPLG, IFNUM)

  IF (LWRGRIDUNSCRAMBLE) THEN
    ALLOCATE (YLGPIL (1))
    LLALC = .TRUE.
    ALLOCATE (YLGPIL (1)%P (NGPTOTG, IFNUM))
    YLGPOL => YDGPLG
  ELSE
    YLGPIL => YDGPLG
  ENDIF

ENDIF

ITID  = OML_MY_THREAD ()
ICOMM = MPL_COMM_OML (ITID)

IROUNDTOT = MAXVAL (KNFD)

CALL IOMULTIBUF_INIT_IDX (YLGPIL, IY, JY)

DO IROUND = 1, IROUNDTOT

  LLRECV = KNFD (MYPROC) >= IROUND

  IF (LLRECV) THEN

    CALL IOMULTIBUF_INCR_IDX (YLGPIL, IY, JY)

    IF (LLOUT) THEN
      ZGPG => YLGPIL (IY)%P (:,JY)
    ELSE
      CALL ABOR1 ("DIWRGRIDALLTOALL: YDGPLG IS MANDATORY WHEN KNFD(MYPROC) >= 1")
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
 
  CALL MPI_ALLTOALLV(PGPL(1,1), ISENDCOUNTS, ISDISPLS,   & 
                   & MPI_REAL8, ZGPG(1),                 &
                   & IRECVCOUNTS, IRDISPLS, MPI_REAL8,   &
                   & ICOMM, IERROR)


ENDDO

IF (LLOUT) THEN
  IF (LWRGRIDUNSCRAMBLE) THEN
    CALL DIWRGRIDUNSCRAMBLE (YDGPIL=YLGPIL, YDGPOL=YLGPOL)
    DEALLOCATE (YLGPIL(1)%P)
  ENDIF
ENDIF

IF (LLALC) DEALLOCATE (YLGPIL)

IF (LHOOK) CALL DR_HOOK ('DIWRGRIDALLTOALL',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE DIWRGRIDALLTOALL
