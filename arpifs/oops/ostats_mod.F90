module ostats_mod

USE PARKIND1  ,ONLY : JPIM,JPRB,JPIB
USE MPL_MODULE, ONLY : MPL_allreduce, MPL_myrank, mpl_nproc, mpl_barrier
! USE MPL_allreduce_mod
! USE MPL_myrank_mod
! use mpl_nproc_mod

IMPLICIT NONE
INTEGER(KIND=JPIM),PARAMETER :: OMAX=200
INTEGER(KIND=JPIM) :: OCALL(OMAX)=0
REAL(KIND=JPRB)    :: OTIME(0:OMAX)=0.d0
character*40       :: C(OMAX)=" "
REAL(KIND=JPRB),ALLOCATABLE    :: otmp1(:),otmp2(:)
REAL(KIND=JPRB)    :: tfirst=-1.d0
REAL(KIND=JPRB)    :: tt=0.d0
REAL(KIND=JPRB)    :: t0=0.d0
REAL(KIND=JPRB)    :: t1=0.d0

public

contains

subroutine ostats(M,N,CC)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
INTEGER(KIND=JPIM) :: M,N
character(*),optional :: CC
INTEGER(KIND=JPIM) ::  ii,me,np
REAL(KIND=JPRB) :: global_timef
INTEGER(KIND=JPIB) ::   elapsed, jio_time
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('OSTATS_MOD:OSTATS',0,ZHOOK_HANDLE)

if(present(CC).and.C(M).eq." ") C(M)=CC
if(N==0) then
  elapsed=jio_time()
  t0=elapsed
  if(tfirst < 0.d0) tfirst=t0
! write(0,*) "JJJ OSTATS: M,t0=",M,t0
elseif(N==1) then
  elapsed=jio_time()
  t1=elapsed
  tt=t1-t0
  ocall(M)=ocall(M)+1
  otime(M)=otime(M)+tt
  otime(0)=otime(0)+tt
! write(0,*) "JJJ OSTATS: M,t0,t1=",M,t0,t1,tt
! write(0,*) "JJJ OSTATS: M,calls,time=",M,ocall(M),otime(M),otime(0),C(M)
elseif(N==3) then
  otime=otime*1.d-9
! write(0,'(a)') "JJJ OSTATS:  Num  Calls   Time"
! do ii=1,OMAX
!   if(ocall(ii).ne.0) then
!     write(0,'(a, i4,i7,f10.2,a,a)') "JJJ OSTATS:",ii,ocall(ii),otime(ii)," ",C(ii)
!   endif
! enddo
  elapsed=jio_time()
  tt=elapsed
  tt=tt-tfirst
  allocate(otmp1(OMAX))
  allocate(otmp2(OMAX))
  otmp1(:)=otime(1:OMAX)
  otmp2(:)=otime(1:OMAX)
  call mpl_barrier()
! write(0,*) "JJJ OSTATS: calling mpl_allreduce max"
  call mpl_allreduce(otmp2,'MAX',LDREPROD=.FALSE.,CDSTRING='OSTATS:')
! write(0,*) "JJJ OSTATS: calling mpl_allreduce sum"
  call mpl_allreduce(otmp1,'SUM',LDREPROD=.FALSE.,CDSTRING='OSTATS:')
  me = mpl_myrank()
  np = mpl_nproc()
  if(me==1) then
    write(0,'(a)') "JJJ OSTATS:     ----Self----  -----All----"
    write(0,'(a)') "JJJ OSTATS: Num Calls   Time    Avg    Max Routine"
    do ii=1,OMAX
      if(ocall(ii).ne.0) then
        otmp1(ii)=otmp1(ii)/np
        write(0,'(a,i4,i6,3f7.2,a,a)') "JJJ OSTATS:",ii,ocall(ii),otime(ii),otmp1(ii),otmp2(ii)," ",C(ii)
      endif
    enddo
    write(0,'(a,f7.2)') "JJJ OSTATS: SUM      ",otime(0)
    write(0,'(a,f7.2)') "JJJ OSTATS: TOTAL    ",tt*1.d-9
  endif
endif
IF (LHOOK) CALL DR_HOOK('OSTATS_MOD:OSTATS',1,ZHOOK_HANDLE)
end subroutine ostats

end module ostats_mod
