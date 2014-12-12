 SUBROUTINE JFH_BIND()
#ifndef RS6K
 write(0,*) "JFH_BIND compiled without -DRS6K so not binding"
 return
 end
#else
!     PURPOSE.
!     --------
!       Binds task and threads to CPUs for LL submitted jobs 
!       (not for interactive jobs)

!     INTERFACE.
!     ----------
!       CALL JFH_BIND() 

!     METHOD.
!     -------
!       The first call to JFH_BIND routine binds CPUs according to 
!       the env vars 
!         JFH_BIND=map
!         JFH_BMAP="N 0 1 2 ..."  where N is number of entries
!       and prints out the binding
!         e.g. for 4 threads: CPUs = 0 32 1 33

!       Subsequent calls, and calls without env vars set, will not bind, 
!       but will print out the binding

!       JFH_BIND may be called before or after mpi_init

!       Note that IFS may also call EC_BIND, which binds differently to 
!       jfh_bind, but it will not be called (in CY37R3) if:
!         mpi_init is called before mpl_init
!         the job is not run on whole nodes

!       Serial (non MPI) version can be created by compiling with -DSERIAL

!     EXTERNALS.   
!     ----------   
!       SYSTEM             Get host name
!       MPI_INITIALIZED    Check if mpi iniitalised
!       MPI_COMM_RANK      Get rank of mpi tasK
!       GETENV             Get environment variable
!       OMP_GET_THREAD_NUM Get thread num
!       --- following in jfhc.c-----
!       AFF                Get cpu num & CPUs per node
!       SMTCTL             Get CPU ids for SMT id
!       IS_SMT_ON          Check for SMT 
!       JBIND              Bind thread to processor

!     AUTHOR.
!     -------
!        J.Hague,  IBM,  Aug 2011  
!     ------------------------------------------------------------------

 implicit none
 integer omp_get_max_threads
 integer omp_get_thread_num
 integer, allocatable :: ita(:), MAP(:)
 integer, allocatable :: jcpu(:), id0(:), id1(:)
 integer ip,it,nt,mp,iproc,nmap
 integer icpu,ier
 integer i,ii,mdum
 integer ismt, is_smt_on  
 integer ifirst, iprt, ira
 logical lflg
 CHARACTER*120 C,C1,C2
 CHARACTER*3 CB, CC
 CHARACTER*1000 CBM
 SAVE        CB,CBM
 data ifirst/0/
#ifndef SERIAL
#include "mpif.h"
#endif

 CALL SYSTEM("hostname")

#ifndef SERIAL
 CALL MPI_INITIALIZED(LFLG,IER)
 IF(LFLG) THEN
   CALL MPI_COMM_RANK(MPI_COMM_WORLD,ip,ier)
 ELSE
#ifdef RS6K
  CALL GET_ENVIRONMENT_VARIABLE("MP_CHILD",VALUE=C)
#endif
  READ(C,*) ip
 ENDIF
!write(0,*) "LFLG,ip=",LFLG,ip
#else
 ip=0
#endif

 call aff(mdum,mp)
 allocate(map(mp+1))
 allocate(jcpu(mp))
 allocate(id0(mp/2))
 allocate(id1(mp/2))
 nt=omp_get_max_threads()
 allocate(ita(nt))

 CALL GET_ENVIRONMENT_VARIABLE("JFH_BIND",CB)
 IF(IFIRST.EQ.0) THEN
   IFIRST=1
   IF(CB.EQ."yes".OR.CB.EQ."YES".OR.CB.EQ."map".OR.CB.EQ."MAP") THEN
     do i=1,mp
       jcpu(i)=i-1
     enddo

!---------Must reset jcpu if SMT ON-----------------------------
     ismt=is_smt_on()
!    write(0,*) "ismt=",ismt
     if(ismt .ne. -99) then
       call smtctl(mp/2, id0, id1)
       do i=1,mp/2
        jcpu(2*i-1)=id0(i)
        jcpu(2*i  )=id1(i)
       enddo
     endif
!---------------------------------------------------------------
!    write(0,*) "jcpu=",jcpu

     map(1)=-1
     NMAP=mp
     IF(CB.EQ."map".OR.CB.EQ."MAP") THEN
        CALL GET_ENVIRONMENT_VARIABLE("JFH_BMAP",CBM)
      READ(CBM,*) NMAP,(MAP(I),I=1,MIN(mp,NMAP))
!       write(6,*) "NMAP,Map=",NMAP,(MAP(I),I=1,NMAP)
     ENDIF

     ira=0
     CALL GET_ENVIRONMENT_VARIABLE("JFH_RA_DET",CC)
     IF(CC.EQ."yes".OR.CC.EQ."YES") ira=1
!    write(0,*) "CC,ira=",CC,ira
     iprt=0
     CALL GET_ENVIRONMENT_VARIABLE("JFH_RA_PRT",CC)
     IF(CC.EQ."yes".OR.CC.EQ."YES") iprt=1

!$OMP PARALLEL 
     if(ira==1) then
!      write(0,*) "Calling ra_det"
       call ra_det(2,iprt)
     endif
!$OMP END PARALLEL 

!$OMP PARALLEL PRIVATE(IT,IPROC)
     IT=OMP_GET_THREAD_NUM()
     if(ira==1) call ra_check(2,iprt)
     IPROC=nt*ip+IT
     IPROC=MOD(IPROC,NMAP)
!    write(0,*) "i,it,IPROC=",i,it,IPROC
!    write(0,*) "it,IPROC,MAP,jcpu,MAP",it,IPROC,MAP(IPROC+1),jcpu(MAP(IPROC+1)+1)
     IF(MAP(1).EQ.-1) CALL JBIND(jcpu(IPROC+1))
     IF(MAP(1).NE.-1) CALL JBIND(jcpu(MAP(IPROC+1)+1))
!$OMP END PARALLEL 

   ENDIF
 ENDIF

!$OMP PARALLEL PRIVATE(it,icpu,mdum)
   it=omp_get_thread_num()
   call aff(icpu,mdum)
   ita(it+1)=icpu
!$OMP END PARALLEL
 write(0,*) "CPUs = ",(ita(i),i=1,nt)
 deallocate(ita,map,jcpu,id0,id1)
 end
#endif
