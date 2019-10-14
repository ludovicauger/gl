SUBROUTINE print_obs_odb(log_io,&
 & nfirst_to_print,&
 & message,&
 & obs, number_of_obs,&
 & title, is_hollerith) 

<<<<<<< HEAD:src/odb/cma2odb/print_obs_odb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/print_obs_odb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: nfirst_to_print
character(len=*), intent(in)   :: message
INTEGER(KIND=JPIM), intent(in) :: number_of_obs
REAL(KIND=JPRD), intent(in)    :: obs(:,0:)
character(len=*), intent(in), optional :: title(:)
logical,          intent(in), optional :: is_hollerith(:)
! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: n, k, i, j, dim2, itmp
CHARACTER (LEN = 80) ::  fmt
CHARACTER (LEN = 4) ::   c
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PRINT_OBS_ODB',0,ZHOOK_HANDLE)
#ifdef VPP
IF (LHOOK) CALL DR_HOOK('PRINT_OBS_ODB',1,ZHOOK_HANDLE)
return
#endif

if (nfirst_to_print == 0 .AND. LHOOK) CALL DR_HOOK('PRINT_OBS_ODB',1,ZHOOK_HANDLE)
if (nfirst_to_print == 0) return

write(log_io,9000) message,number_of_obs

if (nfirst_to_print < 0) then
  n = number_of_obs
else
  n = min(nfirst_to_print,number_of_obs)
endif

dim2 = size(obs,dim=2)-1
if (present(title)) then
  dim2 = max(0,min(size(title),dim2))
  write(fmt,'("(1x,",i3,"(4x,5H(Key=,i2,1H)))")') dim2
  write(log_io,fmt=fmt) (j,j=1,dim2)
  write(fmt,'("(1x,",i3,"a12)")') dim2
  write(log_io,fmt=fmt) title(1:dim2)
endif

if (n <= 0 .AND. LHOOK) CALL DR_HOOK('PRINT_OBS_ODB',1,ZHOOK_HANDLE)
if (n <= 0) return

if (n > 0) then

  if (.not.present(is_hollerith)) then
    write(fmt,'("(1x,",i3,"i12)")') dim2

    do j=1,n
      write(log_io,fmt=fmt) int(obs(j,1:dim2))
    enddo

  else
    dim2 = max(0,min(size(is_hollerith),dim2))

#ifdef SGI

!..   SGI's "crappy" f90-compiler cannot deal with A8 outputs when
!     the variable in concern has a non-character type

    do j=1,n
      write(log_io,'(1x)',advance='no')
      do i=1,dim2
        itmp = obs(j,i)
        if (is_hollerith(i)) then
          c = transfer(itmp,c)
          write(log_io,'(8x,a4)',advance='no') c
        else
          write(log_io,'(i12)',advance='no') itmp
        endif
      enddo
      write(log_io,'(1x)',advance='yes')
    enddo
#else
    fmt = "(1x"
    do j=1,dim2
      k = len_trim(fmt)
      if (is_hollerith(j)) then
        write(fmt(k+1:),'(",4x,a8")')
      else
        write(fmt(k+1:),'(",i12")')
      endif
    enddo
    fmt = trim(adjustl(fmt))//")"

    do j=1,n
      write(log_io,fmt=fmt) int(obs(j,1:dim2))
    enddo
#endif
  endif
endif

write(log_io,*)
IF (LHOOK) CALL DR_HOOK('PRINT_OBS_ODB',1,ZHOOK_HANDLE)

9000 format(1x,'PRINT_OBS_ODB: ',a,' # of obs.=',i7)
9001 format((1x,7i11))

END SUBROUTINE print_obs_odb
