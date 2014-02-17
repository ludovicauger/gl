module stack_overwrite 
!----------------------------------------------------------------------------------
! This module allows you to check whether an application thread is writing into 
! the stack of its neighbouring thread
!   To use
!     Set N= parthds value in XLSMPOPTS environment variable
!     Set NN= to that area of stack which should not be used
!       <---thread 1----------> <-----thread 2-------> <---...
!       !======|===============|========|==============|====...
!       <--NN-->                <--NN--> 
!       <---------N-----------> <---------N---------->
!     Add "CALL STACK_OWRITE_SET" in first routine
!     Add "CALL STACK_OWRITE_CHK" to any routines called after stack may have been corrupted
!     Add "USE STACK_OVERWRITE" to all modified routines
!   Compile this routine and all modified routines
!   Link and run
!     Get "STACK_OWRITE_CHK: nt,ii,zstk=" if stack overwriten
!----------------------------------------------------------------------------------
  USE PARKIND1 , ONLY : JPIM
  save
  integer*8 :: stack_owrite_beg(16)         ! Change if max threads > 16
  INTEGER(KIND=JPIM) N,NN
  parameter(N=25*1000*1000,NN=5*1000*1000)

  contains
  subroutine stack_owrite_set
  implicit none
  INTEGER(KIND=JPIM) N,NN,nt,mt,ier
  INTEGER(KIND=JPIM) omp_get_thread_num,omp_get_max_threads
  parameter(N=25*1000*1000)
  parameter(NN=5*1000*1000)
  include "mpif.h"
  INTEGER(KIND=JPIM) zstk(N)
  INTEGER(KIND=JPIM) ii,zoff,nnn
  integer*8 ztmp
  nt=omp_get_thread_num()
  mt=omp_get_max_threads()
  zstk(1:NN)=9999
  if(nt>0) then
    ztmp=loc(zstk(1))
    stack_owrite_beg(nt)=ztmp
    zoff=(stack_owrite_beg(nt)-ztmp)/4
!   write(0,*) "STACK_OWRITE_SET: nt,stack_owrite_beg,loc(zstk(1)),zoff=",nt,stack_owrite_beg(nt),loc(zstk(1)),zoff
!   do ii=1,2
!     if(zstk(zoff+ii).ne.9999) then
!       write(0,*) "STACK_OWRITE_SET: nt,ii,zstk=",nt,ii,zstk(zoff+ii)
!     endif
!   enddo
!-----deliberate overwrite of neighbouring stack---------
    nnn=N+NN/2
    write(0,*) "mt,nnn=",mt,nnn
    if(nt<mt-1) zstk(nnn)=0
!-----------------------------------
  endif
  call stack_owrite_dum(zstk)
  end subroutine stack_owrite_set

  subroutine stack_owrite_chk
  implicit none
  INTEGER(KIND=JPIM) omp_get_thread_num
  INTEGER(KIND=JPIM) N,NN,nt,ii
  INTEGER(KIND=JPIM) zoff
  parameter(N=25*1000*1000)
  parameter(NN=5*1000*1000)
  INTEGER(KIND=JPIM) zstk(N)
  integer*8 ztmp
  nt=omp_get_thread_num()
  if(nt>0) then
    ztmp=loc(zstk(1))
    zoff=(stack_owrite_beg(nt)-ztmp)/4
!   write(0,*) "STACK_OWRITE_CHK: nt,owrite_beg,loc(zstk(1)),zoff=",nt,stack_owrite_beg(nt),loc(zstk(1)),zoff
!   write(0,*) "STACK_OWRITE_CHK: nt,1,zstk=",nt,1,zstk(zoff+1)
    do ii=1,NN
      if(zstk(zoff+ii).ne.9999) then
        write(0,*) "STACK_OWRITE_CHK: nt,ii,zstk=",nt,ii,zstk(zoff+ii)
      endif
    enddo
!   write(0,*) "STACK_OWRITE_CHK: nt,NN,zstk=",nt,NN,zstk(zoff+NN)
  endif
  end subroutine stack_owrite_chk
  
  subroutine stack_owrite_dum(idum)
  INTEGER(KIND=JPIM) idum(N)
  end subroutine stack_owrite_dum

end module stack_overwrite
