#ifdef RS6K
  SUBROUTINE JFH_BIND()
! MPI should be initialised before calling this routine
 implicit none
 integer omp_get_max_threads
 integer omp_get_thread_num
 integer, allocatable :: ita(:), MAP(:), JCPU(:)
 integer ip,np,it,nt,mp,iproc,nmap
 integer icpu,ier
 integer i,ii,mdum
 integer ismt, is_smt_on  
!integer jz(32)
 CHARACTER*120 C,C1,C2
 CHARACTER*3 CB
 CHARACTER*1000 CBM
 SAVE        CB,CBM
!data jz/0,16,3,17,5,18,7,19,9,20,11,21,13,22,15,23,4,24,12,25,1,26,8,27,14,28,10,29,6,30,2,31/
 include "mpif.h"

 CALL SYSTEM("hostname")

 CALL MPI_COMM_RANK(MPI_COMM_WORLD,ip,ier)
 CALL MPI_COMM_SIZE(MPI_COMM_WORLD,np,ier)

 call aff(mdum,mp)
 allocate(map(mp+1))
 allocate(jcpu(mp))
 nt=omp_get_max_threads()
 allocate(ita(nt))
!write(0,*) "np,ip,mp,nt=",np,ip,mp,nt

 CALL GETENV("JFH_BIND",CB)
 IF(CB.EQ."yes".OR.CB.EQ."YES".OR.CB.EQ."map".OR.CB.EQ."MAP") THEN

   do i=1,mp
     jcpu(i)=i-1
   enddo
!---------Must reset jcpu if SMT ON-----------------------------
   ismt=is_smt_on()
   if(ismt .ne. -99) then
     CALL GETENV("JFH_SMTFILE",C)
     do i=1,120
       if(C(i:i) .eq. " ") exit
     enddo
     write(0,*) "SMT ON, so reading file ", C(1:i-1)," for binding"
     open(99,file=C(1:i-1),status="old",iostat=ier)
     if(ier .ne. 0) then
       write(0,*) "Cannot find file:",C(1:i-1)
       stop 99
     endif
     ii=0
 10  continue
       read(99,'(a)',end=99) C
       if (C(1:14) .eq. "Bind processor") then
         ii=ii+1
         if(ii .gt. mp)then
            write(0,*) "Too many cpus: =",ii
            stop 99
         endif
         read(C,*)c1,c2,jcpu(ii)
       endif
     go to 10
   endif
99 continue
!---------------------------------------------------------------
   write(0,*) "jcpu=",jcpu

   map(1)=-1
   NMAP=mp
   IF(CB.EQ."map".OR.CB.EQ."MAP") THEN
      CALL GETENV("JFH_BMAP",CBM)
!     READ(CBM,*) (MAP(I),I=1,NT*NP)
      READ(CBM,*) NMAP,(MAP(I),I=1,MIN(mp,NMAP))
!     write(6,*) "NMAP,Map=",NMAP,(MAP(I),I=1,NMAP)
   ENDIF


!$OMP PARALLEL PRIVATE(IT,IPROC)
   IT=OMP_GET_THREAD_NUM()
   IPROC=nt*ip+IT
!  IPROC=MOD(IPROC,mp)
   IPROC=MOD(IPROC,NMAP)
!  write(0,*) "i,it,IPROC=",i,it,IPROC
!  CALL JBIND(IPROC)

!  write(0,*) "it,IPROC,MAP,jcpu,MAP",it,IPROC,MAP(IPROC+1),jcpu(MAP(IPROC+1)+1)
   IF(MAP(1).EQ.-1) CALL JBIND(jcpu(IPROC+1))
   IF(MAP(1).NE.-1) CALL JBIND(jcpu(MAP(IPROC+1)+1))
!$OMP END PARALLEL 

 ENDIF

!$OMP PARALLEL PRIVATE(it,icpu,mdum)
   it=omp_get_thread_num()
   call aff(icpu,mdum)
   ita(it+1)=icpu
!$OMP END PARALLEL
 write(0,*) "CPUs = ",(ita(i),i=1,nt)
 deallocate(ita,map,jcpu)

 end
#else
  SUBROUTINE JFH_BIND()
  RETURN
  END SUBROUTINE JFH_BIND
#endif
