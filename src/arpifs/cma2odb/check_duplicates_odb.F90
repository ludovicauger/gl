SUBROUTINE check_duplicates_odb(log_io,&
 & name, key,&
 & obs, number_of_obs,&
 & duplicates_exist) 


<<<<<<< HEAD:src/odb/cma2odb/check_duplicates_odb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/check_duplicates_odb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPARALLEL, ONLY : MYPROC

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
character(len=*), intent(in) :: name
INTEGER(KIND=JPIM), intent(in) :: key
INTEGER(KIND=JPIM), intent(in) :: number_of_obs
REAL(KIND=JPRD), intent(in)    :: obs(:,0:)
logical , intent(out) :: duplicates_exist
! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: n_duplicates, k
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CHECK_DUPLICATES_ODB',0,ZHOOK_HANDLE)
duplicates_exist = .FALSE.

if (number_of_obs <= 1 .AND. LHOOK) CALL DR_HOOK('CHECK_DUPLICATES_ODB',1,ZHOOK_HANDLE)
if (number_of_obs <= 1) return

if (MYPROC == 1) then
  write(log_io,*) &
   & 'CHECK_DUPLICATES_ODB: Name="'//trim(adjustl(name))//'", key=',key 
endif

n_duplicates = 0

if (number_of_obs > 1) then
  do k=2,number_of_obs
    if (obs(k,key) == obs(k-1,key)) n_duplicates = n_duplicates + 1
  enddo
  if (n_duplicates > 0) then
    do k=2,number_of_obs
      if (obs(k,key) == obs(k-1,key)) then
        write(log_io,*)myproc,': Duplicate entry @',k,', value=',&
         & int(obs(k,key))
      endif
    enddo
  endif
endif

duplicates_exist = (n_duplicates > 0)
if (duplicates_exist) then
  write(log_io,*)myproc,': CHECK_DUPLICATES_ODB: There were ',&
   & n_duplicates,' duplicates with key=',key 
endif
IF (LHOOK) CALL DR_HOOK('CHECK_DUPLICATES_ODB',1,ZHOOK_HANDLE)

END subroutine check_duplicates_odb





