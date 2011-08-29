SUBROUTINE COMPACT(PVALCO_COMPACT,KNELEM,KBITEXPONENT,KBITRADICAL,PVALCO)
!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK , DR_HOOK
IMPLICIT NONE
!     ------------------------------------------------------------------
REAL(KIND=JPRB), DIMENSION(:), INTENT(IN) :: PVALCO_COMPACT
INTEGER(KIND=4), INTENT(INOUT) :: KNELEM
INTEGER(KIND=4), INTENT(IN)    :: KBITEXPONENT,KBITRADICAL
REAL(KIND=8)   , INTENT(OUT)   :: PVALCO(:)
!     ------------------------------------------------------------------
INTEGER(KIND=8),ALLOCATABLE :: KPACK(:)
REAL(KIND=4) :: ZTMPBUF
REAL(KIND=8) :: ZPACKBUF
INTEGER(KIND=4) :: ITMPBUF
INTEGER(KIND=8) :: ICMPBUF,IPACKBUF
INTEGER(KIND=4),ALLOCATABLE :: IBUF(:)
INTEGER(KIND=4) :: IPROMA,IPTRTAB,IPTRBIT,IENDBIT
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
EQUIVALENCE(ZTMPBUF,ITMPBUF)
EQUIVALENCE(ZPACKBUF,IPACKBUF)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COMPACT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
IF (.NOT. ALLOCATED(IBUF)) ALLOCATE(IBUF(KNELEM))
IF (.NOT. ALLOCATED(KPACK)) ALLOCATE(KPACK(KNELEM))
!     ------------------------------------------------------------------
!cdir NOVECTOR
DO IPROMA=1,KNELEM
   ZTMPBUF=PVALCO_COMPACT(IPROMA)
   IBUF(IPROMA)=IBITS(ITMPBUF,23-KBITRADICAL,KBITRADICAL)&
        &+ISHFT(IBITS(ITMPBUF,23,KBITEXPONENT),KBITRADICAL)&
        &+ISHFT(IBITS(ITMPBUF,30,2),KBITRADICAL+KBITEXPONENT)
END DO
!     ------------------------------------------------------------------
IPTRBIT=0
IPTRTAB=1
KPACK=0
!     ------------------------------------------------------------------
!cdir NOVECTOR
DO IPROMA=1,KNELEM
   IF (IPTRBIT+KBITRADICAL+2+KBITEXPONENT<64) THEN
      ICMPBUF=IBUF(IPROMA)
      KPACK(IPTRTAB)=KPACK(IPTRTAB)+ISHFT(IBITS(ICMPBUF,0,KBITRADICAL+2+KBITEXPONENT),(IPTRBIT))
      IPTRBIT=IPTRBIT+KBITRADICAL+2+KBITEXPONENT
   ELSE
      IENDBIT=64-IPTRBIT
      ICMPBUF=IBUF(IPROMA)
      
      KPACK(IPTRTAB)=KPACK(IPTRTAB)+ISHFT(IBITS(ICMPBUF,0,IENDBIT),(IPTRBIT))
      IPTRBIT=0
      IPTRTAB=IPTRTAB+1
      KPACK(IPTRTAB)=IBITS(ICMPBUF,IENDBIT,KBITRADICAL+2+KBITEXPONENT-IENDBIT)
      IPTRBIT=IPTRBIT+KBITRADICAL+2+KBITEXPONENT-IENDBIT
   END IF
END DO
!     ------------------------------------------------------------------
!record the length of the uncompressed data
IPACKBUF=KNELEM
PVALCO(1)=ZPACKBUF
KNELEM=IPTRTAB
!     ------------------------------------------------------------------
!cdir NOVECTOR
DO IPROMA=1,KNELEM
  IPACKBUF=KPACK(IPROMA)
  PVALCO(IPROMA+1)=ZPACKBUF
END DO
!     ------------------------------------------------------------------
KNELEM=KNELEM+1
!     ------------------------------------------------------------------
DEALLOCATE(KPACK)
DEALLOCATE(IBUF)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COMPACT',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE COMPACT
