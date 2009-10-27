MODULE binning
  !  #[ Description:
  !---------------------------------------------------------
  ! a collection of datastructures and subroutines
  ! for easy determination of distribution properties
  ! of data
  !
  !           Split from scat_subroutines.f90 file:
  !                  02-09-2004 (version nr. 0.92)
  !
  !           Written by:          Jos de Kloe
  !           Copyright:           KNMI
  !
  !  This software was developed by KNMI within the context of the
  !  Climate-SAF project.
  !
  !  Modifications:
  !  17-Jan-2009 J. de Kloe added use parkind1 for compatability
  !                         with ECMWF-IFS build. Remove pseudo-3D 
  !                         binning. Made datastructures more flexible
  !                         by adding allocated arrays. Converted all
  !                         reals to 8 byte precision.
  !---------------------------------------------------------
  !  #]
  !  #[ USE Definitions
  ! a module that defines some generic numerics tricks
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: missing_real, r8_, missing_indicator_real_r8
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_reading_file, error_writing_file
  !  #]
  !  #[ parameters and types used for binning
  IMPLICIT NONE     ! no implicit variable typing

  TYPE binned_1D_data_type
     integer   :: NrSteps
     real(r8_) :: MinVal
     real(r8_) :: MaxVal
     real(r8_) :: StepSize   ! = (MaxVal-MinVal)/NrSteps
     integer   :: NrDatavaluesBinned
     integer   :: NrDatavaluesOutOfRange
     integer, dimension(:), pointer :: data
     logical   :: debug
  END TYPE binned_1D_data_type

  TYPE binned_2D_data_type
     ! first the dimensions of the bin arrays and the stepsizes
     integer   :: NrSteps_x
     real(r8_) :: MinVal_x
     real(r8_) :: MaxVal_X
     real(r8_) :: StepSize_x ! = (MaxVal_x-MinVal_x)/NrSteps_x
     integer   :: NrSteps_y
     real(r8_) :: MinVal_y
     real(r8_) :: MaxVal_y
     real(r8_) :: StepSize_y ! = (MaxVal_y-MinVal_y)/NrSteps_y
     integer   :: NrDatavaluesBinned
     integer   :: NrDatavaluesOutOfRange
     integer, dimension(:,:), pointer :: data
     logical   :: debug
  END TYPE binned_2D_data_type
  !  #]
CONTAINS
  !  #[ 2D binning subroutines
  subroutine init_2D_bin(bin, &
                         NrSteps_x, MinVal_x, MaxVal_x, &
                         NrSteps_y, MinVal_y, MaxVal_y, &
                         error_flag, debug)
    !  #[
    TYPE(binned_2D_data_type), intent(out) :: bin
    integer,   intent(in) :: NrSteps_x
    real(r8_), intent(in) :: MinVal_x, MaxVal_x
    integer,   intent(in) :: NrSteps_y
    real(r8_), intent(in) :: MinVal_y, MaxVal_y
    integer,   intent(out) :: error_flag
    logical, optional, intent(in) :: debug

    ! local variables
    integer :: AllocStat

    error_flag = no_error
    allocate(bin%data(NrSteps_x,NrSteps_y),stat=AllocStat)
    if (AllocStat .ne. no_error) then
       error_flag = error_allocate
       return
    end if

    bin%debug     = .false.
    if (present(debug)) bin%debug = debug

    bin%NrSteps_x   = NrSteps_x
    bin%MinVal_x    = MinVal_x
    bin%MaxVal_x    = MaxVal_x

    bin%NrSteps_y   = NrSteps_y
    bin%MinVal_y    = MinVal_y
    bin%MaxVal_y    = MaxVal_y

    bin%StepSize_x  = (MaxVal_x-MinVal_x)/NrSteps_x
    bin%StepSize_y  = (MaxVal_y-MinVal_y)/NrSteps_y

    bin%data(:,:)   = 0
    bin%NrDatavaluesBinned     = 0
    bin%NrDatavaluesOutOfRange = 0

  end subroutine init_2D_bin
  !  #]
  subroutine close_2D_bin(bin)
    !  #[
    TYPE(binned_2D_data_type), intent(inout) :: bin ! deleted

    bin%NrSteps_x  = 0
    bin%MinVal_x   = missing_indicator_real_r8
    bin%MaxVal_x   = missing_indicator_real_r8
    bin%StepSize_x = missing_indicator_real_r8

    bin%NrSteps_y  = 0
    bin%MinVal_y   = missing_indicator_real_r8
    bin%MaxVal_y   = missing_indicator_real_r8
    bin%StepSize_y = missing_indicator_real_r8

    bin%NrDatavaluesBinned     = 0
    bin%NrDatavaluesOutOfRange = 0    
    deallocate(bin%data)

  end subroutine close_2D_bin
    !  #]
  subroutine sum_2D_bins(sumbin, bin, error_flag)
    !  #[
    TYPE(binned_2D_data_type), intent(inout) :: sumbin
    TYPE(binned_2D_data_type), intent(in)    :: bin
    integer,                   intent(out)   :: error_flag

    ! local variables
    integer :: i,j

    error_flag = no_error

    ! first compare the dimensions and min/max values
    ! to see if summing is possible
    IF (sumbin%NrSteps_x .ne. bin%NrSteps_x) THEN
       print *,"ERROR in sum_2D_bins: unequal number of x steps"
       print *,"Numbers of x steps in sumbin and bin: ",&
            sumbin%NrSteps_x,bin%NrSteps_x
       error_flag = error_programming
       return
    ENDIF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MinVal_x .ne. bin%MinVal_x) then
       print *,'Error in sum_2D_bins: unequal minimum x values.'
       print *,'Minimum x values in sumbin and bin:',&
            sumbin%MinVal_x,bin%Minval_x
       error_flag = error_programming
       return
    END IF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MaxVal_x .ne. bin%MaxVal_x) then
       print *,'Error in sum_2D_bins: unequal maximum x values.'
       print *,'Maximum x values in sumbin and bin:',&
            sumbin%MaxVal_x,bin%Maxval_x
       error_flag = error_programming
       return
    END IF

    IF (sumbin%NrSteps_y .ne. bin%NrSteps_y) THEN
       print *,"ERROR in sum_2D_bins: unequal number of y steps"
       print *,"Numbers of y steps in sumbin and bin: ",&
            sumbin%NrSteps_y,bin%NrSteps_y
       error_flag = error_programming
       return
    ENDIF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MinVal_y .ne. bin%MinVal_y) then
       print *,'Error in sum_2D_bins: unequal minimum y values.'
       print *,'Minimum y values in sumbin and bin:',&
            sumbin%MinVal_y,bin%Minval_y
       error_flag = error_programming
       return
    END IF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MaxVal_y .ne. bin%MaxVal_y) then
       print *,'Error in sum_2D_bins: unequal maximum y values.'
       print *,'Maximum y values in sumbin and bin:',&
            sumbin%MaxVal_y,bin%Maxval_y
       error_flag = error_programming
       return
    END IF

    ! do the actual summation
    DO i=1,sumbin%NrSteps_x
       DO j=1,sumbin%NrSteps_y
          sumbin%data(i,j) = sumbin%data(i,j) + bin%data(i,j)
       END DO
    END DO
    sumbin%NrDatavaluesBinned     = sumbin%NrDatavaluesBinned + &
                                       bin%NrDatavaluesBinned
    sumbin%NrDatavaluesOutOfRange = sumbin%NrDatavaluesOutOfRange + &
                                       bin%NrDatavaluesOutOfRange
  end subroutine sum_2D_bins
  !  #]
  subroutine add_to_2D_bin(bin,x,y)
    !  #[
    TYPE(binned_2D_data_type), intent(inout) :: bin
    real(r8_),                 intent(in)    :: x, y

    ! local variables
    integer :: index_x, index_y

    IF (missing_real(x) .or. missing_real(y)) THEN
       if (bin%debug) &
            print *,"Data not binned because it was missing: ",x,y
    ELSE
       ! first determine the proper indices
       index_x = 1 + floor( (x-bin%MinVal_x)/bin%StepSize_x )
       index_y = 1 + floor( (y-bin%MinVal_y)/bin%StepSize_y )

       ! add some special switches to allow wrapping around
       ! data from 360->0, or 2pi->pi, or pi->-pi, or 180.->-180. etc.
       !IF (bin%maxval .eq. 360.) THEN
       !   ! ok, now we have a direction, so make sure 360 is mapped to 0
       !   IF (index_x1 .gt. bin%NrSteps) index_x1=index_x1-bin%NrSteps
       !   IF (index_x2 .gt. bin%NrSteps) index_x2=index_x2-bin%NrSteps
       !END IF

       ! then check if we are within the array boundaries
       IF ( (index_x .ge. 1) .and. (index_x .le. bin%NrSteps_x) .and. &
            (index_y .ge. 1) .and. (index_y .le. bin%NrSteps_y)      ) THEN
          ! then increment the counters
          bin%NrDatavaluesBinned    = bin%NrDatavaluesBinned    + 1
          bin%data(index_x,index_y) = bin%data(index_x,index_y) + 1
       ELSE
          if (bin%debug) then
             print *,"Data not binned because it was out of range: ",x,y
             print *,"==> index_x = ",index_x," ==> index_y = ",index_y
          end if
          bin%NrDatavaluesOutOfRange = bin%NrDatavaluesOutOfRange + 1
       END IF
    END IF

  end subroutine add_to_2D_bin
  !  #]
  subroutine write_2D_bin(bin,fileunit,error_flag)
    !  #[
    TYPE(binned_2D_data_type), intent(in) :: bin
    integer,                   intent(in) :: fileunit
    integer,                   intent(out) :: error_flag ! output

    ! local variables
    integer :: i,j, ios

    error_flag = no_error
    IF (bin%debug) THEN
      print *,"writing binned 2D data to file:"
      print *,"bin%NrDatavaluesBinned     = ",bin%NrDatavaluesBinned
      print *,"bin%NrDatavaluesOutOfRange = ",bin%NrDatavaluesOutOfRange
    END IF

    ! format:  NrSteps_x MinVal_x MaxVal_x StepSize_x
    !          NrSteps_y MinVal_y MaxVal_y StepSize_y
    !          NrDatavaluesBinned   NrDatavaluesOutOfRange
    !          data
    write(fileunit,*,iostat=ios) bin%NrSteps_x,bin%MinVal_x,&
                                 bin%MaxVal_x,bin%StepSize_x
    if (ios .ne. 0) then
       print *,"ERROR: could not write to file in routine write_2D_bin"
       error_flag = error_writing_file
       return
    end if

    write(fileunit,*,iostat=ios) bin%NrSteps_y,bin%MinVal_y,&
                                 bin%MaxVal_y,bin%StepSize_y
    if (ios .ne. 0) then
       print *,"ERROR: could not write to file in routine write_2D_bin"
       error_flag = error_writing_file
       return
    end if

    write(fileunit,*,iostat=ios) bin%NrDatavaluesBinned, &
                                 bin%NrDatavaluesOutOfRange
    if (ios .ne. 0) then
       print *,"ERROR: could not write to file in routine write_2D_bin"
       error_flag = error_writing_file
       return
    end if

    DO i = 1,bin%NrSteps_x
       DO j = 1,bin%NrSteps_y
          write(fileunit,*) bin%data(i,j)
          if (ios .ne. 0) then
             print *,"ERROR: could not write to file in routine write_2D_bin"
             error_flag = error_writing_file
             return
          end if
       END DO
    END DO

  end subroutine write_2D_bin
  !  #]
  subroutine read_2D_bin(bin,fileunit,error_flag)
    !  #[
    TYPE(binned_2D_data_type), intent(out) :: bin
    integer,                   intent(in)  :: fileunit
    integer,                   intent(out) :: error_flag ! output

    ! local variables
    integer   :: i,j,ios
    integer   :: NrSteps_x, NrSteps_y
    real(r8_) :: MinVal_x, MaxVal_x, StepSize_x
    real(r8_) :: MinVal_y, MaxVal_y, StepSize_y
    real(r8_), parameter :: eps = 1.e-10_r8_

    error_flag = no_error

    ! note: the debug flag is not yet initialised  at this point
    !       so cannot yet be used
    print *,"reading binned data from file:"

    ! format:  NrSteps_x MinVal_x MaxVal_x StepSize_x
    !          NrSteps_y MinVal_y MaxVal_y StepSize_y
    !          NrDatavaluesBinned   NrDatavaluesOutOfRange
    !          data
    read(fileunit,*,iostat=ios) NrSteps_x, MinVal_x, MaxVal_x, StepSize_x
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_2D_bin"
       error_flag = error_reading_file
       return
    end if

    read(fileunit,*,iostat=ios) NrSteps_y, MinVal_y, MaxVal_y, StepSize_y
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_2D_bin"
       error_flag = error_reading_file
       return
    end if

    call init_2D_bin(bin,&
                     NrSteps_x, MinVal_x, MaxVal_x, &
                     NrSteps_y, MinVal_y, MaxVal_y, &
                     error_flag)

    if (abs(bin%StepSize_x-StepSize_x) .gt. eps*MaxVal_x) then
       print *,"ERROR in read_2D_bin: x stepsize given in this file is"
       print *,"not consistent with the MinVal_x,MaxVal_x,NrSteps_x variables"
       print *,"given in the same file !"
       print *,"allowed numerical difference is: ",eps*MaxVal_x
       print *,"but found difference is: ",abs(bin%StepSize_x-StepSize_x)
       error_flag = error_reading_file
       return
    end if

    if (abs(bin%StepSize_y-StepSize_y) .gt. eps*MaxVal_y) then
       print *,"ERROR in read_2D_bin: y stepsize given in this file is"
       print *,"not consistent with the MinVal_y,MaxVal_y,NrSteps_y variables"
       print *,"given in the same file !"
       print *,"allowed numerical difference is: ",eps*MaxVal_y
       print *,"but found difference is: ",abs(bin%StepSize_y-StepSize_y)
       error_flag = error_reading_file
       return
    end if

    read(fileunit,*) &
         bin%NrDatavaluesBinned, bin%NrDatavaluesOutOfRange
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_2D_bin"
       error_flag = error_reading_file
       return
    end if

    DO i = 1,NrSteps_x
       DO j = 1,NrSteps_y
          read(fileunit,*,iostat=ios) bin%data(i,j)
          if (ios .ne. 0) then
             print *,"ERROR: could not read from file in routine read_2D_bin"
             error_flag = error_reading_file
             return
          end if
       END DO
    END DO

  end subroutine read_2D_bin
  !  #]
  subroutine print_2D_bin(bin)
    !  #[
    TYPE(binned_2D_data_type), intent(in) :: bin

    print *,"bin definition:"
    print *,"NrSteps_x, MinVal_x, MaxVal_x, StepSize_x = ",&
         bin%NrSteps_x, bin%MinVal_x, bin%MaxVal_x, bin%StepSize_x
    print *,"NrSteps_y, MinVal_y, MaxVal_y, StepSize_y = ",&
         bin%NrSteps_y, bin%MinVal_y, bin%MaxVal_y, bin%StepSize_y
    print *,"bin collected data thus far:"
    print *,"NrDatavaluesBinned, NrDatavaluesOutOfRange = ",&
         bin%NrDatavaluesBinned, bin%NrDatavaluesOutOfRange
    print *,"bin%data(:,:)  ",bin%data(:,:)

  end subroutine print_2D_bin
  !  #]
  !  #]
  !  #[ 1D binning subroutines
  subroutine init_1D_bin(bin, NrSteps, MinVal, MaxVal, error_flag, debug)
    !  #[
    TYPE(binned_1D_data_type), intent(out) :: bin
    integer,   intent(in)  :: NrSteps
    real(r8_), intent(in)  :: MinVal, MaxVal
    integer,   intent(out) :: error_flag
    logical, optional, intent(in) :: debug

    ! local variables
    integer :: AllocStat

    error_flag = no_error
    allocate(bin%data(NrSteps),stat=AllocStat)
    if (AllocStat .ne. no_error) then
       error_flag = error_allocate
       return
    end if

    bin%debug     = .false.
    if (present(debug)) bin%debug = debug

    bin%NrSteps   = NrSteps
    bin%MinVal    = MinVal
    bin%MaxVal    = MaxVal
    bin%StepSize  = (MaxVal-MinVal)/NrSteps
    bin%data(:)   = 0
    bin%NrDatavaluesBinned     = 0
    bin%NrDatavaluesOutOfRange = 0

  end subroutine init_1D_bin
  !  #]
  subroutine close_1D_bin(bin)
    !  #[
    TYPE(binned_1D_data_type), intent(inout) :: bin ! deleted

    bin%NrSteps   = 0
    bin%MinVal    = missing_indicator_real_r8
    bin%MaxVal    = missing_indicator_real_r8
    bin%StepSize  = missing_indicator_real_r8
    bin%NrDatavaluesBinned     = 0
    bin%NrDatavaluesOutOfRange = 0    
    deallocate(bin%data)

  end subroutine close_1D_bin
    !  #]
  subroutine add_to_1D_bin(bin,x)
    !  #[
    real(r8_), intent(in) :: x
    TYPE(binned_1D_data_type), intent(inout) :: bin

    ! local variable
    integer :: index_x

    IF (missing_real(x)) THEN
       if (bin%debug) &
            print *,"Data not binned because it was missing: ",x
    ELSE
       ! first determine the proper index
       index_x = 1 + floor( (x-bin%MinVal)/bin%StepSize )

       ! add some special switches to allow wrapping around
       ! data from 360->0, or 2pi->pi, or pi->-pi, or 180.->-180. etc.
       !IF (bin%maxval .eq. 360.) THEN
       !   ! ok, now we have a direction, so make sure 360 is mapped to 0
       !   IF (index_x .gt. bin%NrSteps) index_x=index_x-bin%NrSteps
       !END IF

       ! then check if we are within the array boundaries
       IF ( (index_x .ge. 1) .and. (index_x .le. bin%NrSteps) ) THEN
          ! then increment the counters
          bin%NrDatavaluesBinned = bin%NrDatavaluesBinned + 1
          bin%data(index_x)      = bin%data(index_x)      + 1
       ELSE
          if (bin%debug) then
             print *,"Data not binned because it was out of range: ",x
             print *,"==> index_x = ",index_x," x=",x
          end if
          bin%NrDatavaluesOutOfRange = bin%NrDatavaluesOutOfRange + 1
       END IF
    END IF

  end subroutine add_to_1D_bin
  !  #]
  subroutine sum_1D_bins(sumbin,bin,error_flag)
    !  #[
    ! add the data of bin2 to those of bin1, provided that the
    ! binning is identical.
    TYPE(binned_1D_data_type), intent(inout) :: sumbin
    TYPE(binned_1D_data_type), intent(in)    :: bin
    integer,                   intent(out)   :: error_flag

    ! local variable
    integer :: i ! index

    ! init
    error_flag = no_error

    ! Check binning parameters
    IF (sumbin%NrSteps .ne. bin%NrSteps) then
       print *,'Error in sum_1D_bins: unequal number of steps.'
       print *,'Number of steps in sumbin and bin:',sumbin%NrSteps,bin%NrSteps
       error_flag = error_programming
       return
    END IF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MinVal .ne. bin%MinVal) then
       print *,'Error in sum_1D_bins: unequal minimum values.'
       print *,'Minimum values in sumbin and bin:',sumbin%MinVal,bin%Minval
       error_flag = error_programming
       return
    END IF
! todo: compare with allowing eps difference to allow small
!       numerical differences that may occur when one of the 
!       bins has been read from file
    IF (sumbin%MaxVal .ne. bin%MaxVal) then
       print *,'Error in sum_1D_bins: unequal maximum values.'
       print *,'Maximum values in sumbin and bin:',sumbin%MaxVal,bin%Maxval
       error_flag = error_programming
       return
    END IF

    ! Merge bin into sumbin
    sumbin%NrDatavaluesBinned     = sumbin%NrDatavaluesBinned +       &
                                    bin%NrDatavaluesBinned
    sumbin%NrDatavaluesOutOfRange = sumbin%NrDatavaluesOutOfRange +   &
                                    bin%NrDatavaluesOutOfRange

    DO i=1,sumbin%NrSteps
       sumbin%data(i) = sumbin%data(i) + bin%data(i)
    ENDDO

  end subroutine sum_1D_bins
    !  #]
  subroutine get_1D_bin(bin, BMin, BMax, BStep, NB, Nin, Nout ,B, error_flag)
    !  #[
    ! returns the data in struct bin
    TYPE(binned_1D_data_type), &
               intent(in)  :: bin        ! input datastructure
    real(r8_), intent(out) :: BMin,BMax  ! Minimum and maximum
    real(r8_), intent(out) :: BStep      ! Binning step size
    integer,   intent(out) :: NB         ! Number of bins
    integer,   intent(out) :: Nin,Nout   ! number binned/not binned
    integer, dimension(:), &
               pointer     :: B          ! counting data
    integer,   intent(out) :: error_flag ! output

    ! local variable
    integer :: i ! index

    error_flag = no_error
    NB    = bin%NrSteps
    BMin  = bin%MinVal
    BMax  = bin%MaxVal
    BStep = bin%StepSize
    Nin   = bin%NrDatavaluesBinned
    Nout  = bin%NrDatavaluesOutOfRange

    IF (associated(B)) THEN
       print *,"WARNING in get_1D_bin():"
       print *,"The pointer to the result array seems already associated."
       print *,"Please make sure it is nullified, and not pointing to any"
       print *,"memory before entering this routine."
       error_flag = error_programming
       return
    END IF

    allocate(B(NB))
    do i=1,NB
      B(i) = bin%data(i)
    enddo

    return

  end subroutine get_1D_bin
    !  #]
  subroutine write_1D_bin(bin,fileunit,error_flag)
    !  #[
    TYPE(binned_1D_data_type), intent(in)  :: bin
    integer,                   intent(in)  :: fileunit
    integer,                   intent(out) :: error_flag ! output

    ! local variables
    integer :: i, ios

    error_flag = no_error

    if (bin%debug) then
       print *,"writing binned 1D data to file:"
       print *,"bin%NrDatavaluesBinned     = ",bin%NrDatavaluesBinned
       print *,"bin%NrDatavaluesOutOfRange = ",bin%NrDatavaluesOutOfRange
    end if

    ! format:  NrSteps MinVal MaxVal StepSize
    !          NrDatavaluesBinned   NrDatavaluesOutOfRange
    !          data
    write(fileunit,*,iostat=ios) bin%NrSteps,bin%MinVal,&
                                 bin%MaxVal,bin%StepSize
    if (ios .ne. 0) then
       print *,"ERROR: could not write to file in routine write_1D_bin"
       error_flag = error_writing_file
       return
    end if

    write(fileunit,*,iostat=ios) bin%NrDatavaluesBinned, &
                                 bin%NrDatavaluesOutOfRange
    if (ios .ne. 0) then
       print *,"ERROR: could not write to file in routine write_1D_bin"
       error_flag = error_writing_file
       return
    end if

    DO i=1,bin%NrSteps
       write(fileunit,*,iostat=ios) bin%data(i)
       if (ios .ne. 0) then
          print *,"ERROR: could not write to file in routine write_1D_bin"
          error_flag = error_writing_file
          return
       end if
    END DO

  end subroutine write_1D_bin
  !  #]
  subroutine read_1D_bin(bin,fileunit,error_flag)
    !  #[
    TYPE(binned_1D_data_type), intent(out) :: bin
    integer,                   intent(in)  :: fileunit
    integer,                   intent(out) :: error_flag ! output

    ! local variables
    integer   :: i, ios
    integer   :: NrSteps
    real(r8_) :: MinVal, MaxVal, StepSize
    real(r8_), parameter :: eps = 1.e-10_r8_

    error_flag = no_error

    ! note: the debug flag is not yet initialised  at this point
    !       so cannot yet be used
    print *,"reading binned data from file:"

    ! format:  NrSteps MinVal MaxVal StepSize
    !          NrDatavaluesBinned   NrDatavaluesOutOfRange
    !          data
    read(fileunit,*,iostat=ios) NrSteps, MinVal, MaxVal, StepSize
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_1D_bin"
       error_flag = error_writing_file
       return
    end if
    call init_1D_bin(bin, NrSteps, MinVal, MaxVal, error_flag)
    if (error_flag .ne. no_error) return

    if (abs(bin%StepSize-StepSize) .gt. eps*MaxVal) then
       print *,"ERROR in read_1D_bin: stepsize given in this file is"
       print *,"not consistent with the MinVal,MaxVal,NrSteps variables"
       print *,"given in the same file !"
       print *,"allowed numerical difference is: ",eps*MaxVal
       print *,"but found difference is: ",abs(bin%StepSize-StepSize)
       error_flag = error_reading_file
       return
    end if

    read(fileunit,*,iostat=ios) bin%NrDatavaluesBinned, &
                                bin%NrDatavaluesOutOfRange
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_1D_bin"
       error_flag = error_writing_file
       return
    end if

    read(fileunit,*,iostat=ios) (bin%data(i),i=1,NrSteps)
    if (ios .ne. 0) then
       print *,"ERROR: could not read from file in routine read_1D_bin"
       error_flag = error_writing_file
       return
    end if

  end subroutine read_1D_bin
  !  #]
  subroutine print_1D_bin(bin)
    !  #[
    TYPE(binned_1D_data_type), intent(in) :: bin

    print *,"1D bin definition:"
    print *,"NrSteps, MinVal, MaxVal, StepSize = ",&
         bin%NrSteps, bin%MinVal, bin%MaxVal, bin%StepSize
    print *,"1D bin collected data thus far:"
    print *,"NrDatavaluesBinned, NrDatavaluesOutOfRange = ",&
         bin%NrDatavaluesBinned, bin%NrDatavaluesOutOfRange
    print *,"bin%data(:)  ",bin%data(1:bin%NrSteps)

  end subroutine print_1D_bin
    !  #]
  !  #]
END MODULE binning
