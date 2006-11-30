FUNCTION isopendb(cdname)
!*** Returns index > 0, if database is already opened, otherwise =0
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none
character(len=*), intent(in) :: cdname
INTEGER(KIND=JPIM) :: isopendb, j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISOPENDB',0,ZHOOK_HANDLE)
isopendb = 0
if (NUMSIMDB > 0 .AND. NACTIVEDB >= 1 .AND. NACTIVEDB <= JPMAXSIMDB) then
  LOOP: do j=1,JPMAXSIMDB
    if (NHANDLEDB(j) > 0 .AND. COPENDB(j) == cdname) then
      isopendb = j
      exit LOOP
    endif
  enddo LOOP
endif
IF (LHOOK) CALL DR_HOOK('ISOPENDB',1,ZHOOK_HANDLE)
END FUNCTION isopendb
