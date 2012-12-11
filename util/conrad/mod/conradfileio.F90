
!>
!! @file conradfileio.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Apr 11 12:30:55 2011
!! 
!! @brief I/O routines for conrad debugging
!! 
!! 
!<

!>
!! @brief I/O routines for conrad debugging
!! 
!! @verbatim
!! Changelog:
!! 2011-04-11 Initial (MartinG)
!! 2012-03-29 Extended array2matrixfile* (MartinG)
!!
!! @endverbatim
!<
module conradfileio
  use conrad_kinds
  use conrad_vars,only:COUT,CERR,CWRN
  use parkind
  implicit none

  save
  private
!!$  public::array2file
  public::array2matrixfile

  !>
  !! Interface to dump various datatypes to file. For debugging purposes.
  !<
!!$  interface array2file
!!$     module procedure array2fileJPRB
!!$     module procedure array2fileKindOfInt
!!$  end interface

  !>
  !! Interface to dump matrix to file
  !<
  interface array2matrixfile
     module procedure array2matrixfilekindOfReal
     module procedure array2matrixfilekindOfInt
     module procedure array2matrixfileColsRowskindOfInt
     module procedure array2matrixfileColsRowskindOfReal
  end interface

contains

  !> 
  !! Dumping an array to file. Dumps full size of array.
  !! @param array array of kind JPBR
  !! @param filename filename
  !! @param append append to file or not
  !! 
  !<
  subroutine array2fileJPRB(array,filename,append)
    real(kind=JPRB),intent(in)::array(:)
    character(len=255),intent(in)::filename
    logical,intent(in),optional::append

    logical::doappend=.false.
    character(len=255)::fname
    integer::iunit=10
    integer::i


    fname = trim(filename)
    if(present(append)) doappend = append

    if(doappend) then
       open(iunit, FILE = trim(fname), STATUS = 'OLD', POSITION='APPEND')
       !@warning: using append mode, makes the formatting in the
       !write statment to be ignored (for some strange reason,
       !gfortran)
    else
       open(iunit, FILE = trim(fname), STATUS = 'REPLACE')
    endif

    do i=1,size(array)
       write(iunit,'(I8,ES13.3E3)',advance='YES') i, array(i)
    enddo
    close(iunit)
  end subroutine array2fileJPRB

  !> 
  !! Dumping an array to file. Dumps full size of array.
  !! @param array array of kind kindOfInt
  !! @param filename filename
  !! @param append append to file or not
  !! 
  !<
  subroutine array2fileKindOfInt(array,filename,append)
    integer(kind=kindOfInt),intent(in)::array(:) !< array
    character(len=255),intent(in)::filename      !< filename
    logical,intent(in),optional::append          !< append or not

    logical::doappend=.false.
    character(len=255)::fname
    integer::iunit=10
    integer::i


    fname = trim(filename)
    if(present(append)) doappend = append

    if(doappend) then
       open(iunit, FILE = trim(fname), STATUS = 'OLD', POSITION='APPEND')
       !@warning: using append mode, makes the formatting in the
       !write statment to be ignored (for some strange reason,
       !gfortran)
    else
       open(iunit, FILE = trim(fname), STATUS = 'REPLACE')
    endif

    do i=1,size(array)
       write(iunit,'(I8,I15.5)',advance='YES') i, array(i)
    enddo
    close(iunit)
  end subroutine array2fileKindOfInt


  !> 
  !! Dump 1 dimensional vector as an array to file, using provided
  !! length as stride. Dumps full size of array.
  !! @param array 1d input array
  !! @param fname filename
  !! @param length row length (stride)
  !! 
  !! @sa array2matrixfilekindOfInt
  !<
  subroutine array2matrixfilekindOfReal(array,fname,length)
    real(kind=kindOfReal),intent(in)::array(:)
    character(len=*),intent(in)::fname
    integer,intent(in)::length
    integer::iunit=10

    integer::i

    write(*,*) "dbg: array2matrixfilekindOfReal: warning: using full allocated array length"

    open(iunit, FILE = fname, STATUS = 'REPLACE') 
    do i=1,size(array)
       write(iunit,'(f9.3)',advance='NO') array(i) ! " -100.000"
       if (mod(i,length)==0) write(iunit,'(A)',advance='yes') ! newline
    enddo
    close(iunit)
  end subroutine array2matrixfilekindOfReal

  !> 
  !! Dump 1 dimensional vector as an array to file, using provided
  !! length as stride. Dumps full size of array.
  !! @param array 1d input array
  !! @param fname filename
  !! @param length row length (stride)
  !! 
  !! @sa array2matrixfilekindOfReal
  !<
  subroutine array2matrixfilekindOfInt(array,fname,length)
    integer(kind=kindOfInt),intent(in)::array(:)
    character(len=*),intent(in)::fname
    integer,intent(in)::length
    integer::iunit=10

    integer::i

    write(*,*) "dbg: array2matrixfilekindOfInt: warning: using full allocated array length"
    open(iunit, FILE = fname, STATUS = 'REPLACE') 
    do i=1,size(array)
       write(iunit,'(I5)',advance='NO') array(i)
       if (mod(i,length)==0) write(iunit,'(A)',advance='yes') ! newline
    enddo
    close(iunit)
  end subroutine array2matrixfilekindOfInt

  !> 
  !! Dump 1-dimensional vector as an array to file, using provided
  !! lengths of rows and columns
  !! @param array 1d input array
  !! @param fname filename
  !! @param rowlength row length (stride)
  !! 
  !! @sa array2matrixfileColsRowskindOfReal
  !<
  subroutine array2matrixfileColsRowskindOfInt(array,fname,&
       & rowlength,collength)
    integer(kind=kindOfInt),intent(in)::array(:)
    character(len=*),intent(in)::fname
    integer,intent(in)::rowlength
    integer,intent(in)::collength
    integer::iunit=10

    integer::i
    open(iunit, FILE = fname, STATUS = 'REPLACE') 
    do i=1,rowlength*collength
       write(iunit,'(I5)',advance='NO') array(i)
       if (mod(i,rowlength)==0) write(iunit,'(A)',advance='yes') ! newline
    enddo
    close(iunit)
  end subroutine array2matrixfileColsRowskindOfInt

  !> 
  !! Dump 1-dimensional vector as an array to file, using provided
  !! lengths of rows and columns
  !! @param array 1d input array
  !! @param fname filename
  !! @param rowlength row length (stride)
  !! 
  !! @sa array2matrixfileColsRowskindOfInt
  !<
  subroutine array2matrixfileColsRowskindOfReal(array,fname,&
       & rowlength,collength)
    real(kind=kindOfReal),intent(in)::array(:)
    character(len=*),intent(in)::fname
    integer,intent(in)::rowlength
    integer,intent(in)::collength
    integer::iunit=10

    integer::i

    open(iunit, FILE = fname, STATUS = 'REPLACE') 
    do i=1,rowlength*collength
       write(iunit,'(f9.3)',advance='NO') array(i) ! " -100.000"
       if (mod(i,rowlength)==0) write(iunit,'(A)',advance='yes') ! newline
    enddo
    close(iunit)
  end subroutine array2matrixfileColsRowskindOfReal

end module conradfileio
