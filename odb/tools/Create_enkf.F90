PROGRAM create_enkf
  !
  !*** create_enkf ***
  !*** create and fill ENKFNENS enkf tables in ODB
  !
  USE PARKIND1  ,ONLY : JPIM, JPRB
  USE odb_module
  USE MPL_MODULE

  implicit none
  REAL(kind=JPRB), ALLOCATABLE :: x(:,:)
  REAL(kind=JPRB)              :: mdi ! Missing data indicator ("NULL")
  INTEGER(kind=JPIM)           :: myproc,nproc,npools,jp,h, jt
  INTEGER(kind=JPIM)           :: nrows_body, ncols_body, nrows, ncols, rc, nmxenkf, ienkfnens
  character(len=64)         :: tblname
  character(len=20)         :: clenv, ch
  character(len=64)         :: colname(2)
  integer(kind=JPIM)           :: colidx(2), idx_len_body, idx_offset_body

  CALL MPL_init(LDINFO=.FALSE.)

  nproc  = MPL_NPROC()
  myproc = MPL_MYRANK()

  npools = 0 ! Gets true value from ODB_open()
  h = ODB_open('CCMA','OLD', npools)

  mdi = abs(ODB_getval(h, '$mdi'))
  nmxenkf = ODB_getval(h, '$nmxenkf')

  CALL getenv('ENKFNENS', clenv)
  if (clenv /= ' ') then
     read(clenv,*) ienkfnens
  end if
  if (ienkfnens > nmxenkf) then
     write(0,*) 'Error! You have more ENKFNENS than the maximum defined in cma.h', ienkfnens, nmxenkf
     call ODB_abort('CREATE_ENKF','update $nmxenkf in cma.h; parcma.F90, etc.')
  end if

  do jp=myproc,npools,nproc ! Round-robin, "my" pools only
     tblname='@body'
     rc = ODB_getsize(h,tblname,nrows_body,ncols_body,poolno=jp)

     do jt=1, ienkfnens     
        write(ch,'(i20)') jt
        tblname = '@enkf_'//trim(adjustl(ch))

        rc = ODB_getsize(h,tblname,nrows,ncols,poolno=jp)
        write(0,*) 'table - ', trim(tblname)   
        write(0,*) 'nrows = ', nrows_body, ' ncols = ', ncols

        allocate(x(nrows_body,0:ncols))
        x(:, 1:ncols) = mdi
          
        ! Note: the following APPENDs after the existing data
        rc = ODB_put(h,tblname,x,nrows_body,ncols,poolno=jp)  
        deallocate(x)     
     end do
! update links for all ensembles
     rc = ODB_select(h,'update_enkf_links',nrows,ncols,poolno=jp)
     if (nrows > 0) then
        allocate(x(nrows,0:ncols))
        rc = ODB_get(h,'update_enkf_links',x,nrows,ncols,poolno=jp)
        colname(1)='LINKLEN(body)@hdr'
        colname(2)='LINKOFFSET(body)@hdr'
        rc = ODB_varindex(h,'update_enkf_links',colname(:),idx=colidx(:))
        idx_len_body = colidx(1)
        idx_offset_body = colidx(2)
!!$        write(0,*) trim(colname(1)), ' ', colidx(1)
!!$        write(0,*) trim(colname(2)), ' ', colidx(2)
        do jt=1, ienkfnens     
           write(ch,'(i20)') jt
           colname(1) = 'LINKLEN(enkf_'//trim(adjustl(ch))//')@hdr'
           colname(2) = 'LINKOFFSET(enkf_'//trim(adjustl(ch))//')@hdr'
           rc = ODB_varindex(h,'update_enkf_links',colname(:),idx=colidx(:))
!!$           write(0,*) trim(colname(1)), ' ', colidx(1)
!!$           write(0,*) trim(colname(2)), ' ', colidx(2)
           x(:, colidx(1)) = x(:, idx_len_body)
           x(:, colidx(2)) = x(:, idx_offset_body)
        end do
        rc = ODB_put(h,'update_enkf_links',x,nrows,ncols,poolno=jp)
        deallocate(x)
     end if
     rc = ODB_cancel(h,'update_enkf_links',poolno=jp)
     rc = ODB_release(h,poolno=jp)
  end do


  rc = ODB_close(h,save=.TRUE.)
  rc = ODB_end()
END PROGRAM create_enkf
