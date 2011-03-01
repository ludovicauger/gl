      subroutine mupdts_1dv (sscale,inmemo,n,m,nrz)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
c
c         arguments
c      
      implicit none
      
      integer nrz,n,m
      
      logical sscale,inmemo
c----
c
c     This routine has to return:
c       m:      the numer of updates to form the approximate Hessien H,
c       inmemo = .true.  if the vectors y and s used to form H are
c                        stored in core memory,
c                .false. otherwise,
c     When inmemo=.false., the routine `ystbl', which stores and
c     restores (y,s) pairs, has to be rewritten.
c
c----
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('MUPDTS_1DV',0,ZHOOK_HANDLE)
      m=(nrz-4*n)/(2*n+1)
      inmemo=.true.
      IF (LHOOK) CALL DR_HOOK('MUPDTS_1DV',1,ZHOOK_HANDLE)
      end
