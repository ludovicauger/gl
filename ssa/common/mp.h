!disable    integer mp_my_threadnum, mp_numthreads
!disable    integer mp_is_master
!disable    integer getpid

INTEGER_M, parameter :: mpcom_kill_signal = 6 ! Abort
INTEGER_M, parameter :: mpcom_maxproc = 128
INTEGER_M :: mpcom_myproc, mpcom_nproc, mpcom_master_proc
INTEGER_M :: mpcom_pid(mpcom_maxproc)
logical mpcom_is_master

common /mpcom/ mpcom_nproc, mpcom_master_proc, mpcom_pid

!--   Local common

common /local_mpcom/ mpcom_myproc, mpcom_is_master
