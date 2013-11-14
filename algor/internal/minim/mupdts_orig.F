      subroutine mupdts_orig (sscale,inmemo,n,m,nrz)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!         arguments
!
      IMPLICIT NONE
      integer nrz,n,m
      logical sscale,inmemo
!----
!
!     This routine has to return:
!       m:      the numer of updates to form the approximate Hessien H,
!       inmemo = .true.  if the vectors y and s used to form H are
!                        stored in core memory,
!                .false. otherwise,
!     When inmemo=.false., the routine `ystbl', which stores and
!     restores (y,s) pairs, has to be rewritten.
!
!----
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('MUPDTS_ORIG',0,ZHOOK_HANDLE)
      m=(nrz-4*n)/(2*n+1)
      inmemo=.true.
      IF (LHOOK) CALL DR_HOOK('MUPDTS_ORIG',1,ZHOOK_HANDLE)
      endsubroutine mupdts_orig
