MODULE ARRAYTOOLS
  !  #[ documentation
  !
  ! This module contains a handful of functions 
  ! to create and manipulate arrays
  !
  !    Jun 2005 P. Poli     Original version
  !    Aug 2005 J. de Kloe  adapted to F90 standard
  ! 12-May-2006 D. Tan      Null use of ParKind1 module
  ! 25-Jul-2006 J. de Kloe  added some remarks in LUDCMP
  ! 16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  ! 08-Feb-2012 J. de Kloe  implement finvert_simple as replacement for
  !                         FINVERT to avoid possible copyright issues
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: r8_
  !  #]
  !  #[ variables
  implicit none
  !  #]
  !  #[ interface
!  INTERFACE
! ...
!     The explicit interface is already defined when using a module,
!     and specifying it by hand is not needed anymore.
!     Specifying the interface is only needed when overloading several
!     routines to a single name, or when specifying an operator.
!     Specifying them with the same name again is against the F90 standard
!     and my default compiler (g95) refuses to compile the module
!     with this interface in it.
!     Therefore I removed the interface statements (JK).
! ...
!  END INTERFACE
  !  #]
CONTAINS
  !--------
  FUNCTION FARRAY1(mini,step,n) result(array_out)
    !  #[ Create a real*8 array of size n, and fill it
    ! with ascending values, starting with 0.,increasing by "step"

    ! I/O variables
    real (r8_),                  intent (in)  :: mini, step
    integer ,                    intent (in)  :: n
    real (r8_),    dimension(n)               :: array_out
    
    ! local variables
    integer :: i
    integer, dimension(:), allocatable :: tabi
    
    ! Why this (somewhat) complicated trick with allocate?
    ! Why not just say, (which saves a lot of memory for large arrays):
    ! do i=1,n
    !   array_out(i)=step*(i-1)+mini
    ! end
    ! if there is an anvantage in the efficiency of this
    ! calculation by using the allocated array, a little 
    ! explanation would be in place here.

    allocate(tabi(n))
    do i=1,n
       tabi(i)=i-1
    enddo
    array_out(1:n)=step*tabi(1:n)
    array_out(1:n)=array_out(1:n)+mini
    deallocate(tabi)
    
  END FUNCTION FARRAY1
  !  #]
  FUNCTION FCALCN (miny,stepy,maxy) result (n)
    !  #[ Calculate the size of a matlab-like array [miny:stepy:maxy]
    !
    !  15/06/2005  Paul Poli    Original code

    ! I/O variables
    real(r8_), intent(in) :: miny,stepy,maxy
    integer               :: n
    
    ! local variables
    ! none
    
    n=floor((maxy-miny)/stepy)
    n=n+1
    
  END FUNCTION FCALCN
  !  #]
  FUNCTION FCUMPROD_R(n,tabin) result(tabout)
    !  #[ Returns the cumulative product of a real*8 array
    ! History/modifications
    ! 09/06/2005   Paul Poli, METEO FRANCE    Original code

    ! I/O variables
    integer,                 intent (in) :: n
    real(r8_), dimension(n), intent (in) :: tabin
    real(r8_), dimension(n)              :: tabout
    
    ! local variables
    integer :: i
    
    tabout(1)=tabin(1)
    if (n>1) then
       do i=2,n
          tabout(i)=tabout(i-1)*tabin(i)
       enddo
    endif
    
  END FUNCTION FCUMPROD_R
  !  #]
  FUNCTION FCUMPROD_C(n,tabin) result(tabout)
    !  #[ Returns the cumulative product of a complex array
    ! History/modifications
    ! 09/06/2005   Paul Poli, METEO FRANCE    Original code
    
    ! I/O variables
    integer,                    intent (in) :: n
    complex(r8_), dimension(n), intent (in) :: tabin
    complex(r8_), dimension(n)              :: tabout
    
    ! local variables
    integer :: i
    
    tabout(1)=tabin(1)
    if (n>1) then
       do i=2,n
          tabout(i)=tabout(i-1)*tabin(i)
       enddo
    endif
    
  END FUNCTION FCUMPROD_C
  !  #]
  FUNCTION FDIFF_R(n,tabin) result(tabout)
    !  #[ Return the cumulative diff of the elements in a real*8 array
    ! History/modifications
    ! 09/06/2005   Paul Poli, METEO FRANCE    Original code
    
    ! I/O variables
    integer,                   intent (in) :: n
    real(r8_), dimension(n+1), intent (in) :: tabin
    real(r8_), dimension(n)                :: tabout
    
    ! local variables
    integer :: i
    
    do i=1,n
       tabout(i)=tabin(i+1)-tabin(i)
    enddo
    
  END FUNCTION FDIFF_R
  !  #]
  FUNCTION FDIFF_C(n,tabin) result(tabout)
    !  #[ Return the cumulative diff of the elements in a complex array
    ! History/modifications
    ! 09/06/2005   Paul Poli, METEO FRANCE    Original code

    ! I/O variables
    integer,                      intent (in) :: n
    complex(r8_), dimension(n+1), intent (in) :: tabin
    complex(r8_), dimension(n)                :: tabout
    
    ! local variables
    integer :: i

    do i=1,n
       tabout(i)=tabin(i+1)-tabin(i)
    enddo

  END FUNCTION FDIFF_C
  !  #]
  SUBROUTINE LUBKSB(A,N,NP,INDX,B)
    !  #[ Solves set of linear equations Ax=b (to be removed)
    !
    ! INPUT
    !                   a    : LU decomposition of A
    !                   indx : permutation vector from ludcmp
    !                   b    : RHS vector 
    !                   n    : size of b
    !                   np   : dimension of square matrix A
    !
    ! OUTPUT
    !                   b    : returns solution vector x 
    !
    ! See numerical recipes
    
    integer,                     intent(in)  :: n,np
    real(r8_), dimension(np,np), intent(in)  :: A
    integer,   dimension(np),    intent(in)  :: INDX
    real(r8_), dimension(np),    intent(inout) :: B

    ! local variables
    integer   :: II,I,LL,J
    real(r8_) :: SUM

    II=0
    DO I=1,N
       LL=INDX(I)
       SUM=B(LL)
       B(LL)=B(I)
       IF (II.NE.0)THEN
          DO J=II,I-1
             SUM=SUM-A(I,J)*B(J)
          END DO
       ELSE IF (SUM.NE.0.) THEN
          II=I
       ENDIF
       B(I)=SUM
    END DO

    DO I=N,1,-1
       SUM=B(I)
       IF(I.LT.N)THEN
          DO J=I+1,N
             SUM=SUM-A(I,J)*B(J)
          END DO
       ENDIF
       B(I)=SUM/A(I,I)
    END DO

    RETURN

  END SUBROUTINE LUBKSB
  !  #]
  SUBROUTINE LUDCMP(A,N,NP,INDX,D)
    !  #[ Performs LU decomposition (to be removed)
    ! INPUT
    !                   a    : input matrix to decompose
    !                   n    : size of 2D square matrix a
    !                   np   : physical dimensions of a
    !
    ! OUTPUT
    !                   indx : records row permutation
    !                   d    : +/-1 depending on whether # row 
    !                          interchanges even or odd
    !
    ! See numerical recipes
    
    integer,   intent(in)  ::  n, np
    real(r8_), intent(inout), dimension(1:np,1:np) ::  A
    integer,   intent(out),   dimension(1:np)      :: INDX
    real(r8_), intent(out) :: d

    integer,   parameter          :: NMAX=600
    real(r8_), parameter          :: TINY=1.0E-20_r8_
    integer                       :: I,J,K,IMAX
    real(r8_), dimension (1:NMAX) :: VV 
    real(r8_)                     :: SUM,DUM,AAMAX

    ! initialised to suppress uninitialised warning with g95
    ! see remarks in the code below.
    IMAX=-1

    D=1._r8_
    DO I=1,N
       AAMAX=0.
       DO J=1,N
          ! aamax is always 0 or larger !
          IF (ABS(A(I,J)).GT.AAMAX) AAMAX=ABS(A(I,J))
       END DO
       IF (AAMAX.EQ.0.) THEN
          PRINT *,'ludcmp: Singular matrix'
          return
       ENDIF
       ! aamax is at this point always positive
       ! so vv is always positive
       VV(I)=1._r8_/AAMAX
    END DO
    
    DO J=1,N
       
       IF (J.GT.1) THEN
          DO I=1,J-1
             SUM=A(I,J)
             IF (I.GT.1)THEN
                DO K=1,I-1
                   SUM=SUM-A(I,K)*A(K,J)
                END DO
                A(I,J)=SUM
             ENDIF
          END DO
       ENDIF
       
       AAMAX=0.
       DO I=J,N
          SUM=A(I,J)
          IF (J.GT.1)THEN
             DO K=1,J-1
                SUM=SUM-A(I,K)*A(K,J)
             END DO
             A(I,J)=SUM
          ENDIF
          ! if vv has only negative values IMAX is never set
          ! this triggers a compiler warning with g95.
          ! However, since we know vv is always positive at this point
          ! it is safe to initialise IMAX above to suppress this warning.
          DUM=VV(I)*ABS(SUM)
          IF (DUM.GE.AAMAX) THEN
             IMAX=I
             AAMAX=DUM
          ENDIF
       END DO
       
       ! WARNING: if (DUM.lt.AAMAX) in the above if-then
       ! then IMAX stays uninitialised, which may break down the code below !
       ! Paul: can you check if this can occur? JK.

       IF (J.NE.IMAX)THEN
          DO K=1,N
             DUM=A(IMAX,K)
             A(IMAX,K)=A(J,K)
             A(J,K)=DUM
          END DO
          D=-D
          VV(IMAX)=VV(J)
       ENDIF
       
       INDX(J)=IMAX
       IF(J.NE.N)THEN
          IF(A(J,J).EQ.0.)A(J,J)=TINY
          DUM=1._r8_/A(J,J)
          DO I=J+1,N
             A(I,J)=A(I,J)*DUM
          END DO
       ENDIF
       
    END DO
    
    IF(A(N,N).EQ.0.)A(N,N)=TINY
    RETURN
    
  END SUBROUTINE LUDCMP
  !  #]
  function almost_zero(x,eps) result(alm_zero)
    !  #[
    real(r8_), intent(in) :: x,eps
    logical               :: alm_zero ! result

    alm_zero = .false.
    if (abs(x) .lt. eps) alm_zero = .true.
    
  end function almost_zero
    !  #]
  function vector_almost_zero(v,eps) result(alm_zero)
    !  #[
    real(r8_), dimension(:), intent(in) :: v
    real(r8_), intent(in) :: eps
    logical               :: alm_zero ! result

    ! local variables
    integer :: i
    logical :: non_zero_found

    non_zero_found = .false.
    do i=1,size(v)
       if (.not. almost_zero(v(i),eps)) non_zero_found = .true.
    end do

    alm_zero = .true.
    if (non_zero_found) alm_zero = .false.

  end function vector_almost_zero
    !  #]
  function finvert_simple(m) result(m_inv)
    !  #[ Matrix inversion
    ! A routine to invert a square matrix as alternative to the
    ! code from Num. Recipes that we used here before.
    !
    ! This code was written from scratch based only on basic 1st year 
    ! linear algebra. This method is at least 2000 years old, no no
    ! problems on copyrights or patents expected here ....
    ! (see for example
    ! http://en.wikipedia.org/wiki/Gaussian_elimination)
    ! Maybe not the fastest and efficient way to do it, but for our purposes
    ! it works just fine.
    !
    ! Written by J. de Kloe, KNMI, 2012.

    real(r8_), dimension(:,:), intent(in) :: m
    real(r8_), dimension(lbound(m,1):ubound(m,1), &
                         lbound(m,2):ubound(m,2)) :: m_inv

    ! local variables
    real(r8_), dimension(lbound(m,1):ubound(m,1), &
                         lbound(m,2):ubound(m,2)) :: m_copy
    real(r8_), dimension(lbound(m,1):ubound(m,1)) :: vec

    real(r8_) :: factor, s
    integer :: i, j, largest_i !, i2, j2
    integer :: n ! size of m and m_inv

    real(r8_), parameter :: eps = 1.e-99_r8_

    ! 1) assumes input matrix is square
    ! 2) assumes input matrix can be inverted
    
    n = size(m,1)
    !print *,"n=",n
    !stop 127

    if (size(m,2) .ne. n) then
       print *,'ERROR in finvert_simple: input matrix must be square!'
       stop 1
    end if

    m_copy(:,:) = m(:,:)

    ! init m_inv
    m_inv(:,:) = 0._r8_
    do i=1,n
       m_inv(i,i) = 1._r8_
    end do
    
    ! do Gaussian elimination to find a triangular form.
    do i=1,n

       ! double check
       if (vector_almost_zero(m_copy(i,:),eps)) then
          print *,'ERROR in finvert_simple: solving not possible'
          stop 1
       end if

       if (almost_zero(m_copy(i,i), eps)) then
          ! replace with a lower row
          ! switch rows if the largest is not at location i
          largest_i = i-1+maxloc(m_copy(i:n,i),1)
          if (largest_i .ne. i) then
             ! print *,"switching rows: ",i," and ",largest_i
             vec(:) = m_copy(i,:)
             m_copy(i,:) = m_copy(largest_i,:)
             m_copy(largest_i,:) = vec(:)
             vec(:) = m_inv(i,:)
             m_inv(i,:) = m_inv(largest_i,:)
             m_inv(largest_i,:) = vec(:)
          end if
       end if

       ! double check to ensure m_copy(i,i) is not zero now
       if (almost_zero(m_copy(i,i),eps)) then
          print *,'ERROR in finvert_simple: solving not possible'
          stop 1
       end if

       factor = 1._r8_/m_copy(i,i)
       m_copy(i,:) = factor*m_copy(i,:)
       m_inv(i,:) = factor*m_inv(i,:)

       ! subtract this row from all rows below if needed
       do j=i+1,n
          if (m_copy(j,i) .ne. 0._r8_) then
             factor = m_copy(j,i)/m_copy(i,i)
             m_copy(j,:) = m_copy(j,:) - factor*m_copy(i,:)
             m_inv(j,:)  = m_inv(j,:)  - factor*m_inv(i,:)
          end if

       end do

       !do i2=1,n
       !   print *,'(',(m_copy(i2,j),' ',j=1,n),'|',(m_inv(i2,j),' ',j=1,n),')'
       !end do

    end do

    ! now do back-substitution to find the inverse
    do i=n,1,-1
       if (almost_zero(m_copy(i,i), eps)) then
          print *,'ERROR in finvert_simple: solving not possible'
          stop 1
       end if

       ! subtract this row from all rows above if needed
       do j=1,i-1
          if (m_copy(j,i) .ne. 0._r8_) then
             factor = m_copy(j,i)/m_copy(i,i)
             m_copy(j,:) = m_copy(j,:) - factor*m_copy(i,:)
             m_inv(j,:) = m_inv(j,:) - factor*m_inv(i,:)
          end if
          
       end do

       !do i2=1,n
       !   print *,'(',(m_copy(i2,j),' ',j=1,n),'|',(m_inv(i2,j),' ',j=1,n),')'
       !end do
    end do

    ! double check: invert both matrices and ensure the result is I
    do i=1,n
       do j=1,n
          s=0._r8_
          s = sum(m(i,:)*m_inv(:,j))
          if (i .eq. j) then
             ! verify 1
             if (.not. almost_zero(s-1._r8_,1.e-12_r8_)) then
                print *,"Matrix inversion failed ..."
                stop 1
             end if
          else
             ! verify 0
             if (.not. almost_zero(s,1.e-12_r8_)) then
                print *,"Matrix inversion failed ..."
                stop 1
             end if
          end if
       end do
    end do

  end function finvert_simple
    !  #]
  FUNCTION FINVERT (amatrix) result (amatinv)
    !  #[ Matrix inversion (to be removed)
    !
    !        amatinv = invert(amat)
    !     
    !   amat : 2D matrix to invert
    !   amatinv : 2D inverted matrix
    ! See numerical recipes

    ! I/O variables
    real(r8_), dimension(:,:), intent(inout) :: amatrix
    real(r8_), dimension(lbound(amatrix,1):ubound(amatrix,1), &
                         lbound(amatrix,2):ubound(amatrix,2)) :: amatinv
      
    ! local variables
    integer,   dimension (:),   allocatable :: indx
    real(r8_), dimension (:,:), allocatable :: work
    real(r8_)                               :: d
    integer                                 :: j,nsampl

    nsampl=size(amatrix,1)
    if (nsampl .ne. size(amatrix,2)) then
       print *,'can''t invert a non-square matrix'
       stop 1
    endif

    amatinv=0.
    allocate(indx(nsampl))
    allocate(work(nsampl,nsampl))
    work=amatrix
    do j = 0, nsampl-1
       amatinv(j+lbound(amatrix,1),j+lbound(amatrix,2))=1._r8_
    end do
    call ludcmp(amatrix, nsampl, nsampl, indx, d)
    do j = 0, nsampl-1
       call lubksb(amatrix, nsampl, nsampl, indx, & 
            amatinv(:,j+lbound(amatrix,2)))
    end do
    amatrix=work
    deallocate(indx)
    deallocate(work)

  END FUNCTION FINVERT
  !  #]
  FUNCTION FSIGN(x) result(y)
    !  #[ Function which returns the sign of the argument
    !
    ! 2005 Paul Poli   Original version

    ! isn't there a standard fortran function for this?

    ! I/O variables
    real(r8_), intent(in) :: x
    real(r8_)             :: y
    
    IF (x.gt.0._r8_) THEN
       y=1._r8_
    ELSE
       IF (x.lt.0._r8_) THEN
          y=-1._r8_
       ELSE
          y=0._r8_
       ENDIF
    ENDIF
       
  END FUNCTION FSIGN
  !  #]
  !--------
END MODULE ARRAYTOOLS

