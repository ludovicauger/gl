SUBROUTINE UNCOMPACT(PVALCO_COMPACT,KNELEM,KBITEXPONENT,KBITRADICAL,KPACK)
!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK , DR_HOOK
IMPLICIT NONE
!     ------------------------------------------------------------------
REAL(KIND=8), INTENT(OUT)   :: PVALCO_COMPACT(:)
INTEGER(KIND=4), INTENT(IN) :: KNELEM
INTEGER(KIND=4), INTENT(IN) :: KBITEXPONENT,KBITRADICAL
INTEGER(KIND=8), INTENT(IN) :: KPACK(1:KNELEM)
!     ------------------------------------------------------------------
REAL(KIND=4) :: ZTMPBUF
INTEGER(KIND=4) :: ILENPACK
INTEGER(KIND=4) :: ITMPBUF
INTEGER(KIND=8) :: ICMPBUF
INTEGER(KIND=4),ALLOCATABLE :: IBUF(:)
INTEGER(KIND=4) :: IPROMA,IPTRTAB,IPTRBIT,IENDBIT
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
EQUIVALENCE(ZTMPBUF,ITMPBUF)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UNCOMPACT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
IPTRBIT=0
IPTRTAB=2
!     ------------------------------------------------------------------
!retrieve the length of the uncompressed data
ILENPACK=KPACK(1)
!     ------------------------------------------------------------------
IF (.NOT. ALLOCATED(IBUF)) ALLOCATE(IBUF(ILENPACK))
!     ------------------------------------------------------------------
!cdir NOVECTOR
DO IPROMA=1,ILENPACK
   IF (IPTRBIT+KBITRADICAL+2+KBITEXPONENT<64) THEN
      IBUF(IPROMA)=IBITS(KPACK(IPTRTAB),IPTRBIT,KBITRADICAL+2+KBITEXPONENT)
      IPTRBIT=IPTRBIT+KBITRADICAL+2+KBITEXPONENT
   ELSE
      IENDBIT=64-IPTRBIT
      IBUF(IPROMA)=IBITS(KPACK(IPTRTAB),IPTRBIT,IENDBIT)
      IPTRTAB=IPTRTAB+1
      IBUF(IPROMA)=IBUF(IPROMA)+ISHFT(IBITS(KPACK(IPTRTAB),0,KBITRADICAL+2+KBITEXPONENT-IENDBIT),IENDBIT)
      IPTRBIT=KBITRADICAL+2+KBITEXPONENT-IENDBIT
   END IF
END DO
!     ------------------------------------------------------------------
!cdir NOVECTOR
DO IPROMA=1,ILENPACK
  ITMPBUF=0
  ITMPBUF=ISHFT(IBITS(IBUF(IPROMA),0,KBITRADICAL),23-KBITRADICAL)+ISHFT(IBITS(IBUF(IPROMA),KBITRADICAL,KBITEXPONENT),23) &
      & +ISHFT(2**(7-KBITEXPONENT)-1+IBITS(IBUF(IPROMA),KBITRADICAL+KBITEXPONENT,1),23+KBITEXPONENT) &
      & +ISHFT(IBITS(IBUF(IPROMA),KBITRADICAL+KBITEXPONENT+1,1),31)
  PVALCO_COMPACT(IPROMA)=ZTMPBUF
END DO
!     ------------------------------------------------------------------
DEALLOCATE(IBUF)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UNCOMPACT',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE UNCOMPACT
