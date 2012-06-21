subroutine satellite_sum(log_io, KSATIDS, KNOSATOB, len_v,nproc, myproc)

!     integer datatype
!     parameter (datatype = 1)  ! Integer 

!     integer i, j, recv_count, recv_from, recv_tag
!     integer nchilds, parent_proc, rootproc
!     integer len_v2
!     integer jj, ifree, ilast
!     integer ISATID, NSATS
#ifdef T3D
!     integer    len_tmp
!     parameter (len_tmp = 1024)
!     integer tmp, vdef
!     common /Global_IntDef_Buffer/ vdef(len_tmp), tmp(len_tmp)
#else
!     integer tmp(2*len_v)
#endif
!     integer msgtag
!     save msgtag
!*    ^^^^ ! Note
!     data msgtag /-2/

!     if (.not. LMPP) then
!        write(log_io,*)'*** Error in SATELLITE_SUM ***'
!        write(log_io,*)'    Routine should have never been called '//
!    $        'in non-parallel execution'
!        call endrun
!     endif

!     rootproc = 1
!     parent_proc = myproc/2
!     len_v2 = 2*len_v

!     msgtag = 6000 + mod(msgtag + 2,1000)

!     if ( 2*myproc + 1 <= nproc ) then
!       nchilds = 2
!     else if ( 2*myproc <= nproc ) then
!       nchilds = 1
!     else
!       nchilds = 0
!     endif

!     write(log_io,*) '*** satellite_sum: ',
!    &     len_v, msgtag, nchilds, parent_proc

!     if (len_v2 < 1 .or. nproc <= 1) return

!     ilast = 0
!     do j=1,len_v
!       if (KSATIDS(j) == 0) then
!         ilast = j-1
!         exit ! do j=1,len_v
!       endif
!     enddo

#ifdef T3D
!     if (len_v2 > len_tmp) then
!       write(log_io,*) 'len_v2 > len_tmp; ',len_v2, len_tmp
!       call endrun
!     endif

!     vdef(      1:len_v)  = KSATIDS(1:len_v)
!     vdef(len_v+1:len_v2) = KNOSATOB(1:len_v)

!     call mpl_barrier

!     if (myproc == rootproc) then ! i.e. parent_proc == 0

!       do i=1,nproc
!         if (i /= myproc) then
!           call shmem_get(tmp, vdef, len_v2, i - 1)

!           do j=1,len_v
!             ISATID = vdef(j)
!             NSATS  = vdef(j+len_v)
!             if (ISATID == 0) exit ! do j=1,len_v
!             ifree = ilast + 1
!             do jj=1,len_v
!               if (KSATIDS(jj) == ISATID) then
!                 ifree = jj
!                 exit    ! do jj=1,len_v
!               endif
!             enddo
!             if (ifree > len_v) then
!               write(log_io,*)
!    &           'satellite_sum: Too many satellites'
!               call endrun
!             endif
!             KSATIDS(ifree)  = ISATID
!             KNOSATOB(ifree) = KNOSATOB(ifree) + NSATS
!             if (ifree > ilast) ilast = ifree
!           enddo

!         endif
!       enddo

!       call mpl_barrier             ! After this data is ready

!     else

!       call mpl_barrier             ! After this data is ready
!       call shmem_get(vdef, vdef, len_v2, rootproc-1)

!     endif

!     call mpl_barrier             ! After this everybody has received data

!     KSATIDS(1:len_v)  = vdef(      1:len_v) 
!     KNOSATOB(1:len_v) = vdef(len_v+1:len_v2)

#else

!     do i=1,nchilds
!       call mpl_recv(tmp(1:len_v2),ktag=msgtag,kount=recv_count, &
!    &   krecvtag=recv_tag,kfrom=recv_from)

!       if (recv_count /= len_v2) goto 99

!       do j=1,len_v
!         ISATID = tmp(j)
!         NSATS  = tmp(j+len_v)
!         if (ISATID == 0) exit ! do j=1,len_v
!         ifree = ilast + 1
!         do jj=1,len_v
!           if (KSATIDS(jj) == ISATID) then
!             ifree = jj
!             exit          ! do jj=1,len_v
!           endif
!         enddo
!         if (ifree > len_v) then
!           write(log_io,*)'satellite_sum: Too many satellites'
!           call endrun
!         endif
!         KSATIDS(ifree)  = ISATID
!         KNOSATOB(ifree) = KNOSATOB(ifree) + NSATS
!         if (ifree > ilast) ilast = ifree
!       enddo

!     enddo

!     tmp(      1:len_v)  = KSATIDS(1:len_v)
!     tmp(len_v+1:len_v2) = KNOSATOB(1:len_v)

!     if (myproc == rootproc) then ! i.e. parent_proc == 0

!       call mpl_broadcast(tmp(1:len_v2),kroot=1,ktag=msgtag + 1)

!     else

!       call mpl_send(tmp(1:len_v2),kdest=parent_proc,ktag=msgtag)

!       call mpl_recv(tmp(1:len_v2),ktag=msgtag + 1,kount=recv_count)

!       if (recv_count /= len_v2) goto 99

!       KSATIDS(1:len_v)  = tmp(      1:len_v) 
!       KNOSATOB(1:len_v) = tmp(len_v+1:len_v2)

!     endif

#endif /* T3D */

!     return

!99   continue

!*    Error processing

!     write(log_io,*)'*** Error in satellite_sum'
!     write(log_io,*)'    Recv-count does not match the '//
!    &     '# of items to be recv''d'
!     write(log_io,*)'len_v2, recv_count, recv_from, recv_tag=',
!    &     len_v2, recv_count, recv_from, recv_tag

!     call endrun

!     END

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE MPL_MODULE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KNOSATOB
INTEGER(KIND=JPIM) :: KSATIDS
INTEGER(KIND=JPIM) :: len_v
INTEGER(KIND=JPIM) :: log_io
INTEGER(KIND=JPIM) :: myproc
INTEGER(KIND=JPIM) :: nproc


!     USE COMRUN , ONLY : LMPP

!-- 2/10/95

!     implicit none
!     integer, intent(in)    :: log_io
!     integer, intent(in)    :: len_v
!     integer, intent(inout) :: KSATIDS(len_v)
!     integer, intent(inout) :: KNOSATOB(len_v)
!     integer, intent(in)    :: nproc, myproc
! === END OF INTERFACE BLOCK ===
write(log_io,*)'*** Error in satellite_sum'
write(log_io,*)'    Should have never been called'
call endrun
return
END
