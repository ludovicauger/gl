!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE ctxprint(print_it, msg, cdname)
#include "tsmbkind.h"
USE context, only : ctx, NMAXCTX,NMAXCTX_ALLOC,case2str
USE YOMDB
USE odbmp, only : ODBMP_locking
implicit none
INTEGER_M       , intent(in) :: print_it
character(len=*), intent(in) :: msg, cdname
INTEGER_M idctx, j, isize, inull, jj, ntbl, ivalue, iret
INTEGER_M idlock

#include "inumtdef.h"

if (print_it /= 1) return

idlock = 3
iret = ODBMP_locking(idlock, 1) ! One PE at a time

!ss: removed!$OMP SINGLE

inull = len_trim(msg)
if (inull > 0) then
  if (msg(inull:inull) == char(0)) inull = inull - 1
endif
if (.not.allocated(ctx)) then
!  write(0,'(a)') '***Warning: Context processing was not initialized'
  goto 9999
endif
if (inull > 0) then
  write(0,'(a)') 'ctxprint: '//msg(1:inull)//' '//trim(cdname)
else
  write(0,'(a)') 'ctxprint: '//trim(cdname)
endif
write(0,*) 'NMAXCTX,NMAXCTX_ALLOC,shape(ctx)=',NMAXCTX,NMAXCTX_ALLOC,shape(ctx)
do it=1,inumt
 write(0,*) '=== Thread#',it,' ==='
 do idctx=1,NMAXCTX
  if (.not.ctx(idctx,it)%activated) cycle
  if (cdname /= ' ' .and. cdname /= ctx(idctx,it)%dbname) cycle
  write(0,1000) idctx, &
                ctx(idctx,it)%master, &
                ctx(idctx,it)%hashid, &
                ctx(idctx,it)%version, &
                trim(ctx(idctx,it)%dbname), &
                trim(ctx(idctx,it)%retrieval), &
                trim(ctx(idctx,it)%PEvar), &
                ctx(idctx,it)%activated, &
                ctx(idctx,it)%poolno, ctx(idctx,it)%replicate_PE, &
                ctx(idctx,it)%numview
  do j=1,ctx(idctx,it)%numview
    write(0,1100) j, &
                  trim(ctx(idctx,it)%view(j)%name), &
                  ctx(idctx,it)%view(j)%handle, &
                  ctx(idctx,it)%view(j)%execute, &
                  ctx(idctx,it)%view(j)%processed, &
                  ctx(idctx,it)%view(j)%cancel, &
                  ctx(idctx,it)%view(j)%putdb, &
                  ctx(idctx,it)%view(j)%swapout, &
                  ctx(idctx,it)%view(j)%update_col_flip, &
                  ctx(idctx,it)%view(j)%shared_index, ctx(idctx,it)%view(j)%shared_array, &
                  ctx(idctx,it)%view(j)%mlnkh2b, ctx(idctx,it)%view(j)%mlnkh2sat, &
                  ctx(idctx,it)%view(j)%ncase, &
                  case2str(ctx(idctx,it)%view(j)%ncase), &
                  ctx(idctx,it)%view(j)%nra, &
                  ctx(idctx,it)%view(j)%nrows, ctx(idctx,it)%view(j)%ncols, &
                  ctx(idctx,it)%view(j)%nghost, &
                  ctx(idctx,it)%view(j)%kset, ctx(idctx,it)%view(j)%tslot, &
                  ctx(idctx,it)%view(j)%obstype, ctx(idctx,it)%view(j)%codetype,&
                  ctx(idctx,it)%view(j)%hdr_min, ctx(idctx,it)%view(j)%hdr_max, &
                  ctx(idctx,it)%view(j)%all
    write(0,1300) (ctx(idctx,it)%view(j)%cdate(jj), &
                   ctx(idctx,it)%view(j)%ctime(jj),jj=1,2)
    if (ctx(idctx,it)%view(j)%get_count > 0) then
      jj = 3
      write(0,1400)  'Get',&
                     ctx(idctx,it)%view(j)%cdate(jj), &
                     ctx(idctx,it)%view(j)%ctime(jj), &
                     ctx(idctx,it)%view(j)%get_count
    endif
    if (ctx(idctx,it)%view(j)%put_count > 0) then
      jj = 4
      write(0,1400)  'Put',&
                     ctx(idctx,it)%view(j)%cdate(jj), &
                     ctx(idctx,it)%view(j)%ctime(jj), &
                     ctx(idctx,it)%view(j)%put_count
    endif
    if (ctx(idctx,it)%view(j)%ncols > 0 .and. &
        associated(ctx(idctx,it)%view(j)%colput) .and. &
        associated(ctx(idctx,it)%view(j)%colnames) .and. &
        associated(ctx(idctx,it)%view(j)%mdbnames)) then
      isize = min(size(ctx(idctx,it)%view(j)%colnames),&
                  size(ctx(idctx,it)%view(j)%mdbnames),&
                  size(ctx(idctx,it)%view(j)%colput),&
                  ctx(idctx,it)%view(j)%ncols)
      do jj=1,isize
        CALL cmdb_get(trim(ctx(idctx,it)%view(j)%colnames(jj)), ivalue, it, iret)
        if (iret < 0) ivalue = UNDEFDB
        write(0,1200) jj, ctx(idctx,it)%view(j)%colput(jj), &
                      trim(ctx(idctx,it)%view(j)%colnames(jj)), &
                      trim(ctx(idctx,it)%view(j)%mdbnames(jj)), &
                      ivalue
     enddo
    endif
    if (associated(ctx(idctx,it)%view(j)%update_col)) then
      isize = size(ctx(idctx,it)%view(j)%update_col)
      do jj=1,isize
        write(0,1250) jj, trim(ctx(idctx,it)%view(j)%update_col(jj))
      enddo
    endif
  enddo
 enddo ! do idctx=1,NMAXCTX
enddo ! do it=1,inumt

 1000 format(1x,i4,', master#',i2,', hash#=',i4,', version#=',i12,', db="',a,&
             '", retr="',a,'"',/,&
            10x,'PEvar="',a,'", active ? ',L1,&
                ', pool#',i4,', replicate_PE=',i4,', # of views=',i3)
 1100 format(5x,i5,' "',a,'" :',i12,/,&
            15x,'execute=',L1,', processed=',L1,', cancel=',L1,&
               ', putdb=',L1,', swapout=',L1,', update_col_flip=',L1,/,&
            15x,'shared_idx=',i3,', shared_arr=',i3,&
                ', h2b=',i3,', h2sat=',i3,', ncase=',i2,/,10x,' "',a,'"',&
             5x,'nra=',i12,'  nrows=',i12,'  ncols=',i5,'  nghost=',i5,/,&
            15x,'kset=',i12,'  tslot=',i12,'  obstype=',i12,'  codetype=',i10,/,&
            15x,'hdr_min=',i12,'  hdr_max=',i12,'  all=',i12)
 1200 format(10x,'  colname(',i4,', update ? ',L1,')="',a,'"',&
                            '  i.e.  ',a,' = ',i12)
 1250 format(10x,'  update_col(',i4,') = "',a,'"')
 1300 format(10x,' Created  : ',a8,1x,a10,' Last Select : ',a8,1x,a10)
 1400 format(10x,' Last ',a3,' : ',a8,1x,a10,' : call count = ',i8)
 9999 continue
   CALL prtarraydb(0)
!ss: removed!$OMP END SINGLE NOWAIT

iret = ODBMP_locking(idlock, 0) ! Release the lock

END SUBROUTINE ctxprint
