!-----------------------------------------------------------------------------------------
! 
!  odb2 type definition, and some routines to read/manipulate odb-2 data
!  Hans Hersbach, ECMWF, October 2011
! 
!-----------------------------------------------------------------------------------------

module odb2

# ifdef ODB_API_SUPPORT
!! Contains information in one odb-2 database
   implicit none

   integer, parameter :: _integer_ =1
   integer, parameter :: _real_    =2
   integer, parameter :: _string_  =3
   integer, parameter :: _bitfield_=4

   type todb2
     integer :: ncol,nrow
     character(len=128), pointer :: cname(:) => NULL()  ! column names
     integer           , pointer :: itype(:) => NULL()  ! column type
     real*8            , pointer :: data(:,:)=> NULL()  ! odb2 contents
   end type todb2

contains

!-----------------------------------------------------------------------------------------

subroutine odb2_delete(db2)
  implicit none
  type (todb2)   :: db2

  db2%ncol=0
  db2%nrow=0
  if(associated(db2%cname))deallocate(db2%cname)
  if(associated(db2%itype))deallocate(db2%itype)
  if(associated(db2%data ))deallocate(db2%data)

end subroutine odb2_delete

!-----------------------------------------------------------------------------------------

subroutine odb2_init(db2,ncol,nrow)
  implicit none
  type (todb2)    :: db2
  integer        :: ncol,nrow 

  call odb2_delete(db2)
  db2%ncol=ncol
  db2%nrow=nrow
  allocate(db2%cname(ncol))
  allocate(db2%itype(ncol))

  allocate(db2%data(nrow,0:ncol))

end subroutine odb2_init

!-----------------------------------------------------------------------------------------

subroutine odb2_header(db2)
  implicit none
  type (todb2)    :: db2

  integer :: i
  character*8 :: ctypes(4),ctype
  data ctypes / "INTEGER", "REAL", "STRING", "BITFIELD" /
  character*128 :: crange

  write(*,'(A)')"ODB-2 Header information:"
  write(*,'(A,2I10)')"  Number of columns/rows:",db2%ncol,db2%nrow
  do i=1, db2%ncol
     ctype="" ; write(ctype,'(A)')ctypes(db2%itype(i))
     crange=""
     if (trim(ctype)=="INTEGER") &
      &  write(crange,'("range=<",I15,",",I15,">")')&
      &  int(minval(db2%data(1:db2%nrow,i))),int(maxval(db2%data(1:db2%nrow,i)))
     if (trim(ctype)=="BITFIELD") &
      &  write(crange,'("range=<",I15,",",I15,">")')&
      &  int(minval(db2%data(1:db2%nrow,i))),int(maxval(db2%data(1:db2%nrow,i)))
     if (trim(ctype)=="REAL") &
      &  write(crange,'("range=<",E15.8,",",E15.8,">")')&
      &  minval(db2%data(1:db2%nrow,i)),maxval(db2%data(1:db2%nrow,i))
     if (trim(ctype)=="STRING") &
      &  write(crange,'("First Value: <",A,">")')&
      &  transfer(db2%data(1,i),ctype)

     write(*,'(i4,", name: ",A30,", type: ",A8,", ",A)')&
     &  i,trim(db2%cname(i)),trim(ctype),trim(crange)

  enddo

end subroutine odb2_header

!-----------------------------------------------------------------------------------------

subroutine odb2_read(db2,fodb2)
  use, intrinsic :: iso_c_binding
  use odb_c_binding
  implicit none

  type (todb2) :: db2
  integer, parameter :: max_varlen = 128
  character(len=max_varlen)                     :: fodb2
  character(kind=C_CHAR, len=max_varlen)        :: odb2file, config=C_NULL_CHAR
  type(C_PTR)                                   :: odb_handle, odb_it
  integer(kind=C_INT)                           :: cerr, len_string
  type(C_PTR)                                   :: ptr_colname
  character(kind=C_CHAR,len=1), dimension(:), pointer :: f_ptr_colname
  integer(kind=4)                               :: i,j,k
  integer(kind=C_INT)                           :: c_ncolumns,c_nrows,idum
  real(kind=C_DOUBLE), dimension(:), allocatable:: one_row
  character(len=8)                              :: tmp_str,tmp_str2
  real*8                                        :: tmp_dbl

  call odb_start()
  odb_handle = odb_read_new(config, cerr)

! Open odb2 file
  write(*,'(2A)') 'odb2_read file: ',trim(fodb2)
  odb2file="" ; write(odb2file,'(2A)')trim(fodb2),achar(0)
  odb_it = odb_read_iterator_new(odb_handle, odb2file, cerr);
  
! Get # rows and columns
  cerr = odb_read_get_no_of_columns(odb_it, c_ncolumns)
  allocate(one_row(c_ncolumns))

  !  For # columns the entire odb-2 file has to be scanned? No function for this?
  c_nrows=0
  do
    cerr = odb_read_get_next_row(odb_it, c_ncolumns, one_row,idum)
       if ( cerr /= 0) exit
  c_nrows=c_nrows+1
  enddo

  ! 'Rewind' odb-2 file
  cerr  = odb_read_iterator_delete(odb_it)
  odb_it= odb_read_iterator_new(odb_handle, odb2file, cerr);

! Allocate memory for db2
  call odb2_init(db2,c_ncolumns,c_nrows)
  
! Fill column names and type
  do j=1,c_ncolumns
     cerr = odb_read_get_column_type(odb_it, j-1, db2%itype(j))
     cerr = odb_read_get_column_name(odb_it, j-1, ptr_colname, len_string)
     call C_F_POINTER(CPTR=ptr_colname, FPTR=f_ptr_colname, shape=(/len_string/));
     db2%cname(j)=""
     do i=1, len(db2%cname(j))
        if (f_ptr_colname(i) .eq. char(0)) exit
        db2%cname(j)(i:i)  = f_ptr_colname(i)
     end do
  enddo

! Fill data array
  do i=1,c_nrows
    cerr = odb_read_get_next_row(odb_it, c_ncolumns,  one_row, idum)
    db2%data(i,1:c_ncolumns)=one_row(1:c_ncolumns)
  enddo
  deallocate(one_row)

! Remove '\0' characters
  do j=1,c_ncolumns
     if(db2%itype(j)/=_string_)cycle
     do i=1,c_nrows
        tmp_str=transfer(db2%data(i,j),tmp_str)
        tmp_str2=""
        do k=1,len(tmp_str) ! not pretty, but doesn't seem slow
          if (tmp_str(k:k) .eq. char(0)) exit
          tmp_str2(k:k)=tmp_str(k:k)
        enddo
        db2%data(i,j)=transfer(tmp_str2,tmp_dbl)
     enddo
  enddo
 
! Close odb2 file
  cerr = odb_read_iterator_delete(odb_it)
  cerr = odb_read_delete(odb_handle)

end subroutine odb2_read

!-----------------------------------------------------------------------------------------
#endif

end module odb2

