#if INT_VERSION == 4

#define GEN_TYPE          INTEGER_M
#define GEN_MSGTYPE       1
#define GEN_GLOPER_SC     ODBMP_iglobal_scalar
#define GEN_GLOPER        ODBMP_iglobal
#define GEN_GLOPER_2D     ODBMP_iglobal_2d
#define GEN_GLOPER_3D     ODBMP_iglobal_3d
#define GEN_XCHANGE       ODBMP_iexchange
#define GEN_GLOPER_NAME  'ODBMP_iglobal'
#define GEN_XCHANGE_NAME 'ODBMP_iexchange'
#define GEN_DISTRIBUTE_1D       ODBMP_idistribute
#define GEN_DISTRIBUTE_1D_NAME 'ODBMP_idistribute'

#elif REAL_VERSION == 4

#define GEN_TYPE          REAL_M
#define GEN_MSGTYPE       4
#define GEN_GLOPER_SC     ODBMP_rglobal_scalar
#define GEN_GLOPER        ODBMP_rglobal
#define GEN_GLOPER_2D     ODBMP_rglobal_2d
#define GEN_GLOPER_3D     ODBMP_rglobal_3d
#define GEN_XCHANGE       ODBMP_rexchange
#define GEN_GLOPER_NAME  'ODBMP_rglobal'
#define GEN_XCHANGE_NAME 'ODBMP_rexchange'
#define GEN_DISTRIBUTE_1D       ODBMP_rdistribute
#define GEN_DISTRIBUTE_1D_NAME 'ODBMP_rdistribute'

#elif REAL_VERSION == 8

#define GEN_TYPE          REAL_B
#define GEN_MSGTYPE       8
#define GEN_GLOPER_SC     ODBMP_dglobal_scalar
#define GEN_GLOPER        ODBMP_dglobal
#define GEN_GLOPER_2D     ODBMP_dglobal_2d
#define GEN_GLOPER_3D     ODBMP_dglobal_3d
#define GEN_XCHANGE       ODBMP_dexchange
#define GEN_GLOPER_NAME  'ODBMP_dglobal'
#define GEN_XCHANGE_NAME 'ODBMP_dexchange'
#define GEN_DISTRIBUTE_1D       ODBMP_ddistribute
#define GEN_DISTRIBUTE_1D_NAME 'ODBMP_ddistribute'

#else

#error No datatype given

#endif

#if defined(INT_VERSION) || defined(REAL_VERSION)

SUBROUTINE GEN_GLOPER_SC &
    &(operation,&
    &v, root)

implicit none
character(len=*), intent(in)  :: operation
GEN_TYPE,       intent(inout) :: v
INTEGER_M, intent(in), optional :: root
GEN_TYPE v1d(1)
v1d(1) = v
CALL &
    GEN_GLOPER (operation, v1d, root)
v = v1d(1)
END SUBROUTINE GEN_GLOPER_SC

SUBROUTINE GEN_GLOPER_2D &
    &(operation,&
    &v, root)
implicit none
character(len=*), intent(in)  :: operation
GEN_TYPE,       intent(inout) :: v(:,:)
INTEGER_M, intent(in), optional :: root
GEN_TYPE, allocatable :: v1d(:)
INTEGER_M :: nr, nc
INTEGER_M :: i, j, k
nr = size(v,dim=1)
nc = size(v,dim=2)
allocate(v1d(nr*nc))
k = 0
do j=1,nc
do i=1,nr
k = k + 1
v1d(k) = v(i,j)
enddo
enddo
CALL &
     GEN_GLOPER (operation, v1d, root)
k = 0
do j=1,nc
do i=1,nr
k = k + 1
v(i,j) = v1d(k)
enddo
enddo
deallocate(v1d)
END SUBROUTINE GEN_GLOPER_2D

SUBROUTINE GEN_GLOPER_3D &
    &(operation,&
    &v, root)
implicit none
character(len=*), intent(in)  :: operation
GEN_TYPE,       intent(inout) :: v(:,:,:)
INTEGER_M, intent(in), optional :: root
GEN_TYPE, allocatable :: v1d(:)
INTEGER_M :: nr, nc, nt
INTEGER_M :: i, j, t, k
nr = size(v,dim=1)
nc = size(v,dim=2)
nt = size(v,dim=3)
allocate(v1d(nr*nc*nt))
k = 0
do t=1,nt
do j=1,nc
do i=1,nr
k = k + 1
v1d(k) = v(i,j,t)
enddo
enddo
enddo
CALL &
     GEN_GLOPER (operation, v1d, root)
k = 0
do t=1,nt
do j=1,nc
do i=1,nr
k = k + 1
v(i,j,t) = v1d(k)
enddo
enddo
enddo
deallocate(v1d)
END SUBROUTINE GEN_GLOPER_3D

SUBROUTINE GEN_GLOPER &
    &(operation,&
    &v, root)
USE MPL_MODULE
implicit none
character(len=*), intent(in)  :: operation
GEN_TYPE,       intent(inout) :: v(:)
INTEGER_M, intent(in), optional :: root

INTEGER_M, parameter :: datatype = GEN_MSGTYPE
GEN_TYPE, allocatable :: tmp(:)
INTEGER_M :: ichild(ntree), nchilds, rootproc, parent_proc
INTEGER_M :: recv_count, recv_from, recv_tag, rc
INTEGER_M :: i, to, from, pseudo_root, len_v, info(4)
INTEGER_M, save :: msgtag = -2
logical oper_SUM, oper_MIN, oper_MAX
logical LLdist

if (nproc <= 1) return

CALL ODBMP_sync()

len_v = size(v)
allocate(tmp(len_v))

oper_SUM  = (operation == 'SUM' .or. operation == 'sum')
oper_MIN  = (operation == 'MIN' .or. operation == 'min')
oper_MAX  = (operation == 'MAX' .or. operation == 'max')

pseudo_root = -1
if (present(root)) pseudo_root = root

LLdist = (pseudo_root == -1)

msgtag = datatype * 1000 + mod(msgtag + 2,1000)

if (LLdist) then
rootproc = 1
else
rootproc = max(1,min(pseudo_root,nproc))
endif

!--   Currently works only for rootproc = 1

if (rootproc /= 1) then
rootproc = 1
LLdist = .TRUE.
endif

rootproc = 1

parent_proc = (myproc + (ntree - 2))/ntree

do i=1,ntree
ichild(i) = myproc * ntree + (i+1-ntree)
enddo
nchilds = count(ichild(:) <= nproc)

do i=1,nchilds
from = -1
!--         from = ichild(i)
      if (mp_trace) then
        info(1) = from
        info(2) = len_v
        info(3) = msgtag
        info(4) = datatype
        CALL cODB_trace(-1, 1,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):recv#1',info,4)
      endif
CALL mpl_recv(tmp(1:len_v),ktag=msgtag,&
       &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
      if (mp_trace) then
        info(1) = recv_from
        info(2) = recv_count
        info(3) = recv_tag
        info(4) = rc
        CALL cODB_trace(-1, 0,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):recv#1',info,4)
      endif

if (recv_count /= len_v) goto 9999

if (oper_SUM)  v = v + tmp
if (oper_MIN)  v = min(v,tmp)
if (oper_MAX)  v = max(v,tmp)
enddo

if (myproc /= rootproc) then
      if (mp_trace) then
        info(1) = parent_proc
        info(2) = len_v
        info(3) = msgtag
        info(4) = datatype
        CALL cODB_trace(-1, 2,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):send#1',info,4)
      endif
CALL mpl_send(v(1:len_v),kdest=parent_proc,ktag=msgtag,kerror=rc)
if (LLdist) then
      if (mp_trace) then
        info(1) = parent_proc
        info(2) = len_v
        info(3) = msgtag+1
        info(4) = datatype
        CALL cODB_trace(-1, 1,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):recv#2',info,4)
      endif
CALL mpl_recv(v(1:len_v),ksource=parent_proc,ktag=msgtag+1,&
          &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
      if (mp_trace) then
        info(1) = recv_from
        info(2) = recv_count
        info(3) = recv_tag
        info(4) = rc
        CALL cODB_trace(-1, 0,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):recv#2',info,4)
      endif

if (recv_count /= len_v) goto 9999
endif
endif

if (LLdist) then
do i=1,nchilds
to = ichild(i)
      if (mp_trace) then
        info(1) = to
        info(2) = len_v
        info(3) = msgtag+1
        info(4) = datatype
        CALL cODB_trace(-1, 2,&
           & GEN_GLOPER_NAME &
           & //'('//operation//'):send#2',info,4)
      endif
CALL mpl_send(v(1:len_v),kdest=to,ktag=msgtag+1,kerror=rc)
enddo
endif

deallocate(tmp)

return

9999 continue
!      write(0,*)'*** Error in '//GEN_GLOPER_NAME//
!     $     operation//' failed for datatype#',datatype
CALL ODBMP_abort(&
    &GEN_GLOPER_NAME,operation//&
    &' failed for datatype code#',datatype)

END SUBROUTINE GEN_GLOPER



SUBROUTINE GEN_XCHANGE &
    &(targetPE, &
    &to, nlastrow, &
    &from, nrows, ncols, &
    &takethis)
USE MPL_MODULE
implicit none

INTEGER_M, intent(in)    :: targetPE, nrows, ncols
INTEGER_M, intent(inout) :: nlastrow
GEN_TYPE, intent(out)  :: to(:,0:)
GEN_TYPE, intent(in)   :: from(:,0:)
logical , intent(in)   :: takethis(0:)

INTEGER_M, parameter :: datatype = GEN_MSGTYPE
INTEGER_M :: ldimto, ldimfrom, info(5)
INTEGER_M :: freerows, msgtag, i, j, PE, rc
INTEGER_M :: recv_count, recv_from, recv_tag

ldimto   = size(to, dim=1)
ldimfrom = size(from, dim=1)

msgtag   = targetPE * 100

if (targetPE == myproc) then

  PE_LOOP: do PE=1,nproc
    freerows = ldimto - nlastrow

    if (PE == myproc) then
      if (freerows < nrows) then
        write(0,*) myproc, &
          &': Error in '//&
          & GEN_XCHANGE_NAME &
          &//': Not enough free rows in targetPE for local copy: '//&
          &'freerows < nrows'
        write(0,*)'*** targetPE, freerows, nrows=',&
          &targetPE, freerows, nrows
        CALL ODBMP_abort(&
          &GEN_XCHANGE_NAME,&
          &'Not enough free rows in targetPE for local copy')
      endif

      do j=0,ncols
        if (j > 0 .and. .not. takethis(j)) cycle ! Always take col#0, however!
        do i=1,nrows
          to(nlastrow+i,j) = from(i,j)
        enddo
      enddo

      nlastrow = nlastrow + nrows
      cycle PE_LOOP
    endif

    if (mp_trace) then
      info(1) = PE
      info(2) = 1
      info(3) = msgtag
      info(4) = datatype
      info(5) = freerows
      CALL cODB_trace(-1, 2,&
         & GEN_XCHANGE_NAME &
         & //':send # of freerows',info,5)
    endif
    CALL mpl_send(freerows,kdest=PE,ktag=msgtag,kerror=rc)
    recv_count = 0
    RECV_LOOP: do j=0,ncols
      if (j > 0 .and. .not. takethis(j)) cycle RECV_LOOP ! Always take col#0, however!
      if (mp_trace) then
        info(1) = PE
        info(2) = freerows
        info(3) = msgtag + j + 1
        info(4) = datatype
        info(5) = j
        CALL cODB_trace(-1, 1,&
           & GEN_XCHANGE_NAME &
           & //':recv column',info,5)
      endif
      CALL mpl_recv(to(nlastrow+1:,j),ksource=PE,ktag=msgtag + j + 1,&
           &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
      if (mp_trace) then
        info(1) = recv_from
        info(2) = recv_count
        info(3) = recv_tag
        info(4) = rc
        CALL cODB_trace(-1, 0,&
           & GEN_XCHANGE_NAME &
           & //':recv column',info,4)
      endif
      if (j == 0 .and. recv_count == 0) exit RECV_LOOP
    enddo RECV_LOOP
    nlastrow = nlastrow + recv_count
  enddo PE_LOOP

else   ! targetPE /= myproc

  if (mp_trace) then
    info(1) = targetPE
    info(2) = 1
    info(3) = msgtag
    info(4) = datatype
    CALL cODB_trace(-1, 1,&
        & GEN_XCHANGE_NAME &
        & //':recv # of freerows',info,4)
  endif
  CALL mpl_recv(freerows,ksource=targetPE,ktag=msgtag,&
       &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
  if (mp_trace) then
    info(1) = recv_from
    info(2) = recv_count
    info(3) = recv_tag
    info(4) = rc
    info(5) = freerows
    CALL cODB_trace(-1, 0,&
        & GEN_XCHANGE_NAME &
        & //':recv # of freerows',info,5)
  endif

  if (freerows < nrows) then
    write(0,*) myproc, &
       &': Error in '//&
       & GEN_XCHANGE_NAME &
       &//'Not enough free rows in targetPE: '//&
       &'freerows < nrows'
    write(0,*)'*** targetPE, freerows, nrows=',&
       &targetPE, freerows, nrows
    CALL ODBMP_abort(&
       &GEN_XCHANGE_NAME,&
       &'Not enough free rows in targetPE')
  endif

  SEND_LOOP: do j=0,ncols
    if (j > 0 .and. .not. takethis(j)) cycle SEND_LOOP ! Always take col#0, however!
    if (mp_trace) then
      info(1) = targetPE
      info(2) = nrows
      info(3) = msgtag + j + 1
      info(4) = datatype
      info(5) = j
      CALL cODB_trace(-1, 2,&
          & GEN_XCHANGE_NAME &
          & //':send column',info,5)
    endif
    CALL mpl_send(from(1:nrows,j),kdest=targetPE,ktag=msgtag + j + 1,kerror=rc)
    if (j == 0 .and. nrows == 0) exit SEND_LOOP
  enddo SEND_LOOP
endif

END SUBROUTINE GEN_XCHANGE

SUBROUTINE GEN_DISTRIBUTE_1D &
  (s, slen, with, rc)
USE MPL_MODULE
implicit none
INTEGER_M, intent(in)    :: slen, with
GEN_TYPE , intent(inout) :: s(slen)
INTEGER_M, intent(out)   :: rc
INTEGER_M, parameter :: msgtype = GEN_MSGTYPE
INTEGER_M, parameter :: msgtag = 1997
INTEGER_M :: target, info(4)
INTEGER_M :: recv_count, recv_from, recv_tag
if (nproc > 1) then
  if (with == 0) then
!--   PE#1 (=rootPE) distributes, all other PEs receive;
!     All in one routine
    if (mp_trace) then
      info(1) = rootPE
      info(2) = slen
      info(3) = msgtag
      info(4) = msgtype
      CALL cODB_trace(-1, 1, &
          & GEN_DISTRIBUTE_1D_NAME &
          & //':broadcast',info,4)
    endif
    CALL mpl_broadcast(s(:),kroot=rootPE,ktag=msgtag,kerror=rc)
    if (mp_trace) then
      info(1) = rootPE
      info(2) = slen
      info(3) = msgtag
      info(4) = rc
      CALL cODB_trace(-1, 0, &
          & GEN_DISTRIBUTE_1D_NAME &
          & //':broadcast',info,4)
    endif
    if (rc == Success) rc = slen
  else
    target = max(1,min(abs(with),nproc))
    if (with > 0) then
!--   I'll send()
      if (mp_trace) then
        info(1) = target
        info(2) = slen
        info(3) = msgtag
        info(4) = msgtype
        CALL cODB_trace(-1, 2, &
          & GEN_DISTRIBUTE_1D_NAME &
          & //':send',info,4)
      endif
      CALL mpl_send(s(:),kdest=target,ktag=msgtag,kerror=rc)
      if (rc == Success) rc = slen
    else
!--   I'll recv()
      if (mp_trace) then
        info(1) = target
        info(2) = slen
        info(3) = msgtag
        info(4) = msgtype
        CALL cODB_trace(-1, 1, &
          & GEN_DISTRIBUTE_1D_NAME &
          & //':recv',info,4)
      endif
      CALL mpl_recv(s(:),ksource=target,ktag=msgtag,&
       &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
      if (mp_trace) then
        info(1) = recv_from
        info(2) = recv_count
        info(3) = recv_tag
        info(4) = rc
        CALL cODB_trace(-1, 0, &
          & GEN_DISTRIBUTE_1D_NAME &
          & //':recv',info,4)
      endif
      if (rc == Success) rc = recv_count
    endif
  endif
else
!--   Only one PE; do nothing
  rc = slen
endif
END SUBROUTINE GEN_DISTRIBUTE_1D

#ifndef NO_UNDEF
#undef GEN_TYPE
#undef GEN_MSGTYPE
#undef GEN_GLOPER_SC
#undef GEN_GLOPER
#undef GEN_GLOPER_2D
#undef GEN_GLOPER_3D
#undef GEN_XCHANGE
#undef GEN_GLOPER_NAME
#undef GEN_XCHANGE_NAME
#undef GEN_DISTRIBUTE_1D
#undef GEN_DISTRIBUTE_1D_NAME
#endif

#endif
