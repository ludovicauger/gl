SUBROUTINE mapvardb(kctxid, kit, kj)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE CONTEXT
implicit none
INTEGER(KIND=JPIM), intent(in) :: kctxid, kit, kj
INTEGER(KIND=JPIM) :: icols, iret
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MAPVARDB',0,ZHOOK_HANDLE)
icols = size(ctx(kctxid,kit)%view(kj)%mdbaddr)
CALL cmdb_vecset(ctx(kctxid,kit)%view(kj)%mdbaddr, icols, iret)
IF (LHOOK) CALL DR_HOOK('MAPVARDB',1,ZHOOK_HANDLE)
END SUBROUTINE mapvardb
