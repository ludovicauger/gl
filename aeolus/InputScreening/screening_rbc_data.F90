module screening_rbc_data
  !  #[ Description:
  !
  !     A module to screen all elements of the RBC aux input file
  !     of the Aeolus instrument before actually using them.
  !     
  ! Modifications: 
  ! 26-Sep-2008 J. de Kloe  Initial version
  ! 07-Oct-2008 J. de Kloe  remove some nonstandard comma's in write
  !                         statements, that cause warnings on SUNOS
  ! 20-Oct-2008 J. de Kloe  fix a typo in the error msg in Screen_Fcalib_PTR
  !                         and added some gsov workarounds
  ! 21-Apr-2009 J. de Kloe  fix 2 typos in Screen_Fd
  ! 29-Apr-2009 D. Tan      fix some other typos in logmsgs
  ! 31-Jan-2013 M. Rennie   Modify screening based on Alain Dabas'
  !                         new AUX_RBC file
  ! 10-Feb-2014 J. de Kloe  adapt floor/ceiling statements to F90 standard
  ! 30-Apr-2014 J. de Kloe  prevent comparing 2 reals
  ! 27-Jun-2014 J. de Kloe  add several realacc_precision switches
  ! 06-Nov-2015 J. de Kloe  change log type into log_science_warn for some
  !                         warnings
  ! 19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  ! 11-Jan-2016 M. Rennie   Stop using hardcoded FSR, USR and df - get 
  !                         from AUX_RBC SPH, v3.2
  ! 21-Jan-2016 M. Rennie   Change length of TA/TB text to allow for -ve val
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE screening_checks,  only: CheckResultType, &
                               ThresholdCheck_IntAl, ThresholdCheck_FAdoxy
  USE RBC_DataStructure, only: RBC_DataType, Spec_Grid_PTF_type, &
                               Fcalib_PTR_type, Nab_PTFd_type
  USE RBC_SPH,           only: RBC_SPH_type
  USE EE_CFI_Datatypes,  only: IntAs,  GetIntAs,  SetIntAs,  maxlen_IntAs,  &
                               IntAus, GetIntAus, SetIntAus, maxlen_IntAus, &
                               IntAul, GetIntAul, SetIntAul, maxlen_IntAul, &
                               IntAd,  GetIntAd,  SetIntAd,  maxlen_IntAd,  &
                               missing_indicator_IntAus,&
                               missing_indicator_IntAul,&
                               missing_indicator_IntAd,&
                               FAdoxy, SetFAdoFull_or_Missing, GetFAdoxy
  USE Numerics, only: r8_, missing_real
  USE ErrorHandler, only: no_error, error_programming, error_reading_file, &
                          error_writing_file
  USE Logging, only: logmsg, log_debug, log_info, log_progress, log_warn, &
       log_error, log_science_warn
  !  #]  
  !  #[ Parameter/Variable/Type declarations
  implicit none

  ! activate this switch for now, if you wish to use 
  ! the RBC files cerated by the ACMF for the GSOV testing work
  logical, parameter :: gsov_workaround = .true.
  !logical, parameter :: gsov_workaround = .false.

  !  #]
  !  #[ Module interface
  public
  !  #]
contains
  !-----------------------------
  subroutine Screen_P_grid(P_grid,RBC_SPH,error_flag)
    !  #[
    integer(IntAul), dimension(:), pointer     :: P_Grid
    TYPE(RBC_SPH_type),            pointer     :: RBC_SPH
    integer,                       intent(out) :: error_flag

    ! local variables
    integer         :: i, eps
    integer(IntAs)  :: value_Num_P
    integer(IntAul) :: value_P_min, value_P_max, step, prev_step
    character(maxlen_IntAul) :: txtval_P_grid
    character(maxlen_IntAul) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found

    ! init
    error_flag = no_error

    ! remember that these arrays have been created by 
    ! rounding real numbers to integers, so allow for a small
    ! rounding error when comparing
    eps = 1

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_P,value_Num_P,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAul(RBC_SPH%P_min,value_P_min,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAul(RBC_SPH%P_max,value_P_max,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(P_Grid) .ne. value_Num_P) then
       call logmsg(log_error,"RBC_SPH%Num_P inconsistent with actual size "//&
            "of data array P_Grid. This points to a programming error in "//&
            "the RBC reading routines ...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_P
       if ( (P_grid(i) .lt. value_P_min-eps) .or. &
            (P_grid(i) .gt. value_P_max+eps)       )then
          call SetIntAul(P_grid(i),txtval_P_grid,error_flag)
          if (error_flag .ne. no_error) return

          call logmsg(log_error,"range RBC_SPH%P_min/max inconsistent with "//&
               "actual content of data array P_Grid! "//&
               "P_min= "//trim(adjustl(RBC_SPH%P_min))//" [Pa] "//&
               "P_max= "//trim(adjustl(RBC_SPH%P_max))//" [Pa] "//&
               "but P_grid(i)= "//trim(adjustl(txtval_P_grid))//" [Pa]", &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if
    end do

    ! check first element with min value given in SPH 
    if (P_grid(1) .gt. value_P_min+eps) then
       call SetIntAul(P_grid(1),txtval_P_grid,error_flag)
       if (error_flag .ne. no_error) return
       call logmsg(log_science_warn,"RBC_SPH%P_min inconsistent with actual "//&
            "content of data array P_Grid!"//&
            " P_min= "//trim(adjustl(RBC_SPH%P_min))//&
            " [Pa] but P_grid(1)= "//trim(adjustl(txtval_P_grid))//" [Pa]", &
            realacc_precision=5)
    end if

    ! check last element with max value given in SPH 
    if (P_grid(value_Num_P) .lt. value_P_max-eps) then
       call SetIntAul(P_grid(value_Num_P),txtval_P_grid,error_flag)
       if (error_flag .ne. no_error) return
       call logmsg(log_science_warn,"RBC_SPH%P_max inconsistent with actual "//&
            "content of data array P_Grid!"//&
            " P_max= "//trim(adjustl(RBC_SPH%P_max))//&
            " [Pa] but P_grid(num_P)= "//trim(adjustl(txtval_P_grid))//&
            " [Pa]", realacc_precision=5)
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAul
    do i=1,value_Num_P-1
       step = P_grid(i+1)-P_grid(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetIntAul(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAul(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"stepping in array P_grid is inconsistent! "//&
               "positive/negative steps are mixed or a zero step did "//&
               "occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)), &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if

       prev_step = step
    end do

  end subroutine Screen_P_grid
    !  #]
  subroutine Screen_T_grid(T_grid,RBC_SPH,error_flag)
    !  #[
    integer(IntAus), dimension(:), pointer     :: T_Grid
    TYPE(RBC_SPH_type),            pointer     :: RBC_SPH
    integer,                       intent(out) :: error_flag

    ! local variables
    integer         :: i, eps
    integer(IntAs)  :: value_Num_T
    integer(IntAus) :: value_T_min, value_T_max, step, prev_step
    character(maxlen_IntAus) :: txtval_T_grid
    character(maxlen_IntAus) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found

    ! init
    error_flag = no_error

    ! remember that these arrays have been created by 
    ! rounding real numbers to integers, so allow for a small
    ! rounding error when comparing
    eps = 1

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_T,value_Num_T,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAus(RBC_SPH%T_min,value_T_min,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAus(RBC_SPH%T_max,value_T_max,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(T_Grid) .ne. value_Num_T) then
       call logmsg(log_error,"RBC_SPH%Num_T inconsistent with actual size "//&
            "of data array T_Grid. This points to a programming error in "//&
            "the RBC reading routines ...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_T
       if ( (T_grid(i) .lt. value_T_min-eps) .or. &
            (T_grid(i) .gt. value_T_max+eps)       )then
          call SetIntAus(T_grid(i),txtval_T_grid,error_flag)
          if (error_flag .ne. no_error) return

          call logmsg(log_error,"range RBC_SPH%T_min/max inconsistent with "//&
               "actual content of data array T_Grid! "//&
               "T_min= "//trim(adjustl(RBC_SPH%T_min))//" [10-2K] "//&
               "T_max= "//trim(adjustl(RBC_SPH%T_max))//" [10-2K] "//&
               "but T_grid(i)= "//trim(adjustl(txtval_T_grid))//" [10-2K]", &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if
    end do

    ! check first element with min value given in SPH 
    if (T_grid(1) .gt. value_T_min+eps) then
       call SetIntAus(T_grid(1),txtval_T_grid,error_flag)
       if (error_flag .ne. no_error) return
       call logmsg(log_science_warn,"RBC_SPH%T_min inconsistent with actual "//&
            "content of data array T_Grid!"//&
            " T_min= "//trim(adjustl(RBC_SPH%T_min))//&
            " [10-2K] but T_grid(1)= "//&
            trim(adjustl(txtval_T_grid))//" [10-2K]", &
            realacc_precision=5)
    end if

    ! check last element with max value given in SPH 
    if (T_grid(value_Num_T) .lt. value_T_max-eps) then
       call SetIntAus(T_grid(value_Num_T),txtval_T_grid,error_flag)
       if (error_flag .ne. no_error) return
       call logmsg(log_science_warn,"RBC_SPH%T_max inconsistent with actual "//&
            "content of data array T_Grid!"//&
            " T_max= "//trim(adjustl(RBC_SPH%T_max))//&
            " [10-2K] but T_grid(num_T)= "//&
            trim(adjustl(txtval_T_grid))//" [10-2K]", &
            realacc_precision=5)
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAus
    do i=1,value_Num_T-1
       step = T_grid(i+1)-T_grid(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetIntAus(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAus(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"stepping in array T_grid is inconsistent! "//&
               "positive/negative steps are mixed or a zero step did "//&
               "occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)), &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if

       prev_step = step
    end do

  end subroutine Screen_T_grid
    !  #]
  subroutine Screen_F_grid(F_grid,RBC_SPH,error_flag)
    !  #[
    integer(IntAd), dimension(:), pointer     :: F_Grid
    TYPE(RBC_SPH_type),           pointer     :: RBC_SPH
    integer,                      intent(out) :: error_flag

    ! local variables
    integer        :: i, eps
    integer(IntAs) :: value_Num_F
    integer(IntAus):: value_USR, value_df
    real(FAdoxy)   :: value_FSR
    real(r8_)      :: local_FSR, local_USR, local_df
    integer(IntAd) :: value_F_min, value_F_max, step, prev_step
    character(maxlen_IntAd) :: txtval_F_grid, txtval_F_min, txtval_F_max
    character(maxlen_IntAd) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found
    
    ! init
    error_flag = no_error

    ! remember that these arrays have been created by 
    ! rounding real numbers to integers, so allow for a small
    ! rounding error when comparing
    eps = 1

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_F,value_Num_F,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%USR,value_USR,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%df,value_df,error_flag)
    if (error_flag .ne. no_error) return

    call GetFAdoxy(RBC_SPH%FSR,value_FSR,error_flag)
    if (error_flag .ne. no_error) return

    local_FSR=value_FSR*1.e9_r8_  ! convert from [GHz] to [Hz]
    local_USR=real(value_USR,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]
    local_df=real(value_df,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]

    ! min/max value for F_grid are not stored in the RBC file
    ! but are derived from FSR, USR and df from RBC SPH
    ! Note:
    ! The multiplications by 1e-4 are needed to prevent integer overflow
    ! in the floor/ceiling operations
    value_F_min = int(floor(  -1.0_r8_ * local_FSR*1.e-4_r8_ - &
                               0.5_r8_ * local_USR*1.e-4_r8_ - &
                               0.5_r8_ * local_df *1.e-4_r8_   ),IntAd)*10000_IntAd
    value_F_max = int(ceiling(           local_FSR*1.e-4_r8_ + &
                               0.5_r8_ * local_USR*1.e-4_r8_ + &
                               0.5_r8_ * local_df *1.e-4_r8_   ),IntAd)*10000_IntAd

    ! integrety check of the datastructure itself
    if (size(F_Grid) .ne. value_Num_F) then
       call logmsg(log_error,"RBC_SPH%Num_F inconsistent with actual size "//&
            "of data array F_Gridtmp. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_F
       if ( (F_grid(i) .lt. value_F_min-eps) .or. &
            (F_grid(i) .gt. value_F_max+eps)       )then
          call SetIntAd(F_grid(i),txtval_F_grid,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_F_min,txtval_F_min,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_F_max,txtval_F_max,error_flag)
          if (error_flag .ne. no_error) return

          call logmsg(log_error,"range F_min/max inconsistent with "//&
               "actual content of data array F_Grid! "//&
               "F_min= "//trim(adjustl(txtval_F_min))//" [Hz] "//&
               "F_max= "//trim(adjustl(txtval_F_max))//" [Hz] "//&
               "but F_Gridtmp(i)= "//trim(adjustl(txtval_F_grid))//" [Hz]", &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if
    end do

    ! check first element with min value given in SPH 
    if (F_grid(1) .gt. value_F_min+eps) then
       call SetIntAd(F_grid(1),txtval_F_grid,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_F_min,txtval_F_min,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"F_min inconsistent with actual "//&
            "content of data array F_Grid!"//&
            " F_min= "//trim(adjustl(txtval_F_min))//&
            " [Hz] but F_Gridtmp(1)= "//trim(adjustl(txtval_F_grid))//&
            " [Hz]", realacc_precision=5)
    end if

    ! check last element with max value given in SPH 
    if (F_grid(value_Num_F) .lt. value_F_max-eps) then
       call SetIntAd(F_grid(value_Num_F),txtval_F_grid,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_F_max,txtval_F_max,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"F_max inconsistent with actual "//&
            "content of data array F_Grid!"//&
            " F_max= "//trim(adjustl(txtval_F_max))//&
            " [Hz] but F_Gridtmp(num_F)= "//trim(adjustl(txtval_F_grid))//&
            " [Hz]", realacc_precision=5)
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAus
    do i=1,value_Num_F-1
       step = F_grid(i+1)-F_grid(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetIntAd(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"stepping in array F_grid is inconsistent! "//&
               "positive/negative steps are mixed or a zero step did "//&
               "occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)), &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if

       prev_step = step
    end do

  end subroutine Screen_F_grid
    !  #]
  subroutine Screen_Spec_grid(Spec_Grid_PTF,RBC_SPH,error_flag)
    !  #[
    TYPE(Spec_Grid_PTF_type), dimension(:), pointer     :: Spec_Grid_PTF
    TYPE(RBC_SPH_type),                     pointer     :: RBC_SPH
    integer,                                intent(out) :: error_flag

    ! local variables
    integer :: size_p, size_t, size_f
    integer :: i,j,k,ios
    character(len=30) :: txt_i,txt_j,txt_k
    real(r8_) :: spectrum_val!, minsp,maxsp
    integer(IntAs) :: value_Num_P, value_Num_T, value_Num_F
    character(len=30) :: txt_val

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_P,value_Num_P,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_T,value_Num_T,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_F,value_Num_F,error_flag)
    if (error_flag .ne. no_error) return

    ! get the datastructure sizes
    size_p = size(Spec_Grid_PTF)
    size_t = size(Spec_Grid_PTF(1)%Spec_Grid_TF)
    size_f = size(Spec_Grid_PTF(1)%Spec_Grid_TF(1)%Spec_Grid_F)

    ! integrety checks of the datastructure itself
    if (size_p .ne. value_Num_P) then
       call logmsg(log_error,"RBC_SPH%Num_P inconsistent with actual size "//&
            "of data array Spec_Grid_PTF. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_t .ne. value_Num_T) then
       call logmsg(log_error,"RBC_SPH%Num_T inconsistent with actual size "//&
            "of data array Spec_Grid_PTF(1)%Spec_Grid_TF. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_f .ne. value_Num_F) then
       call logmsg(log_error,"RBC_SPH%Num_F inconsistent with actual size "//&
            "of data array Spec_Grid_PTF(1)%Spec_Grid_TF(1)%Spec_Grid_F. "//&
            "This points to a programming error in the RBC reading routine...")
       error_flag = error_programming
       return
    end if
    
    ! screen the data itself
    !minsp=1.e37_r8_
    !maxsp=0._r8_
    do i=1,size_p
       do j=1,size_t
          do k=1,size_f
             ! note that I cannot check much on these data values, 
             ! because I don't know whether they are supposed to
             ! be normalised to unity (top or surface) for example.
             ! Therefore only check them for being non-negative
             spectrum_val = Spec_Grid_PTF(i)%Spec_Grid_TF(j)%Spec_Grid_F(k)
             if (spectrum_val .lt. 0._r8_) then
                write(txt_i,*,iostat=ios) i
                if (ios .ne. 0) goto 996
                write(txt_j,*,iostat=ios) j
                if (ios .ne. 0) goto 997
                write(txt_k,*,iostat=ios) k
                if (ios .ne. 0) goto 998
                call SetFAdoFull_or_Missing(spectrum_val,txt_val,error_flag)
                if (error_flag .ne. no_error) goto 999

                ! reduce the severity of this error to warn, since
                ! small negative numbers do occur, also in the valid RBC
                ! files that we are currently using......
                ! (typical range I get is -2.8e-16 upto 3.2e-10)

                !call logmsg(log_error,"negative spectral response value "//&
                call logmsg(log_science_warn, &
                     "negative spectral response value "//&
                     "found in array "//&
                     "Spec_Grid_PTF(i)%Spec_Grid_TF(j)%Spec_Grid_F(k) ... "//&
                     " for i= "//trim(adjustl(txt_i))//&
                     " j= "//trim(adjustl(txt_j))//&
                     " k= "//trim(adjustl(txt_k))//&
                     " val= "//trim(adjustl(txt_val)),&
                     realacc_precision=12)
                !error_flag = error_programming
                !return
             end if
             !if (spectrum_val .gt. maxsp) maxsp=spectrum_val
             !if (spectrum_val .lt. minsp) minsp=spectrum_val
          end do
       end do
    end do

    return

996 call logmsg(log_error,"could not convert integer i to a text string")
    error_flag = error_writing_file
    return
997 call logmsg(log_error,"could not convert integer j to a text string")
    error_flag = error_writing_file
    return
998 call logmsg(log_error,"could not convert integer k to a text string")
    error_flag = error_writing_file
    return
999 call logmsg(log_error,"could not convert real spectrum_val "//&
                          "to a text string")
    error_flag = error_writing_file
    return

  end subroutine Screen_Spec_grid
    !  #]
  subroutine Screen_F_FP(F_FP,RBC_SPH,error_flag)
    !  #[
    integer(IntAd), dimension(:), pointer     :: F_FP
    TYPE(RBC_SPH_type),           pointer     :: RBC_SPH
    integer,                      intent(out) :: error_flag

    ! local variables
    integer        :: i, eps
    integer(IntAs) :: value_Num_FP, error_count
    integer(IntAus):: value_USR, value_df
    real(FAdoxy)   :: value_FSR
    real(r8_)      :: local_FSR, local_USR, local_df
    integer(IntAd) :: value_F_FP_min, value_F_FP_max, step, prev_step
    character(maxlen_IntAd) :: txtval_F_FP, txtval_F_FP_min, txtval_F_FP_max
    character(maxlen_IntAd) :: txtval_step, txtval_prev_step
    character(maxlen_IntAs) :: txtval_error_count
    logical :: positive_stepping, negative_stepping, error_found
    character(len=512) :: msg
    
    ! init
    error_flag = no_error

    ! remember that these arrays have been created by 
    ! rounding real numbers to integers, so allow for a small
    ! rounding error when comparing
    eps = 1

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_FP,value_Num_FP,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%USR,value_USR,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%df,value_df,error_flag)
    if (error_flag .ne. no_error) return

    call GetFAdoxy(RBC_SPH%FSR,value_FSR,error_flag)
    if (error_flag .ne. no_error) return

    local_FSR=value_FSR*1.e9_r8_  ! convert from [GHz] to [Hz]
    local_USR=real(value_USR,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]
    local_df=real(value_df,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]

    ! min/max value for F_FP are not stored in the RBC file
    ! but are derived from FSR and df from the RBC SPH
    ! Note:
    ! The multiplications by 1e-4 are needed to prevent integer overflow
    ! in the floor/ceiling operations
    value_F_FP_min = int(floor(  -1._r8_*local_FSR*1.e-4_r8_ - &
                                         local_df *1.e-4_r8_    ),IntAd)*10000_IntAd
    value_F_FP_max = int(ceiling(        local_FSR*1.e-4_r8_ + &
                                         local_df *1.e-4_r8_    ),IntAd)*10000_IntAd

    ! integrety check of the datastructure itself
    if (size(F_FP) .ne. value_Num_FP) then
       call logmsg(log_error,"RBC_SPH%Num_FP inconsistent with actual size "//&
            "of data array F_FP. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    error_count       = 0
    do i=1,value_Num_FP
       if ( (F_FP(i) .lt. value_F_FP_min-eps) .or. &
            (F_FP(i) .gt. value_F_FP_max+eps)       )then
          error_count = error_count+1_IntAs
          call SetIntAd(F_FP(i),txtval_F_FP,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_F_FP_min,txtval_F_FP_min,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_F_FP_max,txtval_F_FP_max,error_flag)
          if (error_flag .ne. no_error) return

          msg = "range F_FP_min/max inconsistent with "//&
               "actual content of data array F_FP! "//&
               "F_FP_min= "//trim(adjustl(txtval_F_FP_min))//" [Hz] "//&
               "F_FP_max= "//trim(adjustl(txtval_F_FP_max))//" [Hz] "//&
               "but F_FP(i)= "//trim(adjustl(txtval_F_FP))//" [Hz]"
          if (gsov_workaround) then
             if (error_count .eq. 1) call logmsg(log_science_warn,msg)
          else
             call logmsg(log_error, msg, realacc_precision=5)
             error_flag = error_reading_file
             return
          end if
       end if
    end do

    if (gsov_workaround) then
       if (error_count .gt. 1) then
          call SetIntAs(error_count,txtval_error_count,error_flag)
          if (error_flag .ne. no_error) return
          msg = "[the above warning was repeated "//trim(txtval_error_count)//&
               " times]"
          call logmsg(log_science_warn,msg)
       end if
    end if

    ! check first element with min value given in SPH 
    if (F_FP(1) .gt. value_F_FP_min+eps) then
       call SetIntAd(F_FP(1),txtval_F_FP,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_F_FP_min,txtval_F_FP_min,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"F_FP_min inconsistent with actual "//&
            "content of data array F_FP! F_FP_min="//&
            trim(adjustl(txtval_F_FP_min))//&
            " [Hz] but F_FP(1)="//trim(adjustl(txtval_F_FP))//" [Hz]", &
            realacc_precision=5)
    end if

    ! check last element with max value given in SPH 
    if (F_FP(value_Num_FP) .lt. value_F_FP_max-eps) then
       call SetIntAd(F_FP(value_Num_FP),txtval_F_FP,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_F_FP_max,txtval_F_FP_max,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"F_FP_max inconsistent with actual "//&
            "content of data array F_FP!"//&
            " F_FP_max= "//trim(adjustl(txtval_F_FP_max))//&
            " [Hz] but F_FP(num_FP)= "//trim(adjustl(txtval_F_FP))//" [Hz]", &
            realacc_precision=5)
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    error_count       = 0
    prev_step = missing_indicator_IntAus
    do i=1,value_Num_FP-1
       step = F_FP(i+1)-F_FP(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          error_count = error_count+1_IntAs
          call SetIntAd(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return

          msg = "stepping in array F_FP is inconsistent! "//&
                "positive/negative steps are mixed or a zero step did "//&
                "occur. step= "//trim(adjustl(txtval_step))//&
                " prev_Step= "//trim(adjustl(txtval_prev_step))
          if (gsov_workaround) then
             if (error_count .eq. 1) &
                  call logmsg(log_science_warn, msg, realacc_precision=5)
          else
             call logmsg(log_error,msg, realacc_precision=5)
             error_flag = error_reading_file
             return
          end if

       end if

       prev_step = step
    end do

    if (gsov_workaround) then
       if (error_count .gt. 1) then
          call SetIntAs(error_count,txtval_error_count,error_flag)
          if (error_flag .ne. no_error) return
          msg = "[the above warning was repeated "//trim(txtval_error_count)//&
               " times]"
          call logmsg(log_science_warn,msg)
       end if
    end if

  end subroutine Screen_F_FP
    !  #]
  subroutine Screen_TA_FP(TA_FP,RBC_SPH,error_flag)
    !  #[
    real(FAdoxy), dimension(:), pointer     :: TA_FP
    TYPE(RBC_SPH_type),         pointer     :: RBC_SPH
    integer,                    intent(out) :: error_flag

    ! local variables
    integer        :: i, ios
    integer(IntAs) :: value_Num_FP
    character(len=30) :: txt_val
    character(len=30) :: txt_i

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_FP,value_Num_FP,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(TA_FP) .ne. value_Num_FP) then
       call logmsg(log_error,"RBC_SPH%Num_FP inconsistent with actual size "//&
            "of data array TA_FP. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_FP
       ! note that I cannot check much on these data values, 
       ! because I don't know whether they are supposed to
       ! be normalised to unity (top or surface) for example.
       ! Therefore only check them for being non-negative
       if (TA_FP(i) .lt. 0._r8_) then
          write(txt_i,*,iostat=ios) i
          if (ios .ne. 0) goto 998
          call SetFAdoFull_or_Missing(TA_FP(i),txt_val,error_flag)
          if (error_flag .ne. no_error) goto 999
          
          ! reduce the severity of this error to warn, since
          ! small negative numbers do occur, also in the valid RBC
          ! files that we are currently using......
          ! (typical range I get is -2.8e-16 upto 3.2e-10)
          ! For consistency, do the same in routine Screen_TB_FP
          
          !call logmsg(log_error,"negative spectral response value "//&
          call logmsg(log_science_warn,&
                      "negative spectral response value "//&
                      "found in array TA_FP(i) ... "//&
                      " for i= "//trim(adjustl(txt_i))//&
                      " val= "//trim(adjustl(txt_val)),&
                      realacc_precision=12)
          !error_flag = error_programming
          !return

       end if
    end do

    return

998 call logmsg(log_error,"could not convert integer i to a text string")
    error_flag = error_writing_file
    return
999 call logmsg(log_error,"could not convert real TA_FP(i) "//&
                          "to a text string")
    error_flag = error_writing_file
    return

  end subroutine Screen_TA_FP
    !  #]
  subroutine Screen_TB_FP(TB_FP,RBC_SPH,error_flag)
    !  #[
    real(FAdoxy), dimension(:), pointer     :: TB_FP
    TYPE(RBC_SPH_type),         pointer     :: RBC_SPH
    integer,                    intent(out) :: error_flag

    ! local variables
    integer        :: i, ios
    integer(IntAs) :: value_Num_FP
    character(len=30) :: txt_val
    character(len=30) :: txt_i

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_FP,value_Num_FP,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(TB_FP) .ne. value_Num_FP) then
       call logmsg(log_error,"RBC_SPH%Num_FP inconsistent with actual size "//&
            "of data array TB_FP. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_FP
       ! note that I cannot check much on these data values, 
       ! because I don't know whether they are supposed to
       ! be normalised to unity (top or surface) for example.
       ! Therefore only check them for being non-negative
       if (TB_FP(i) .lt. 0._r8_) then
          write(txt_i,*,iostat=ios) i
          if (ios .ne. 0) goto 998
          call SetFAdoFull_or_Missing(TB_FP(i),txt_val,error_flag)
          if (error_flag .ne. no_error) goto 999
          
          ! reduce the severity of this error to warn, consistent with
          ! routine Screen_TA_FP
          
          !call logmsg(log_error,"negative spectral response value "//&
          call logmsg(log_science_warn,"negative spectral response value "//&
                      "found in array TB_FP(i) ... "//&
                      " for i= "//trim(adjustl(txt_i))//&
                      " val= "//trim(adjustl(txt_val)),&
                      realacc_precision=12)
          !error_flag = error_programming
          !return

       end if
    end do

    return

998 call logmsg(log_error,"could not convert integer i to a text string")
    error_flag = error_writing_file
    return
999 call logmsg(log_error,"could not convert real TB_FP(i) "//&
                          "to a text string")
    error_flag = error_writing_file
    return

  end subroutine Screen_TB_FP
    !  #]
  subroutine Screen_Fd(Fd,RBC_SPH,error_flag)
    !  #[
    integer(IntAd), dimension(:), pointer     :: Fd
    TYPE(RBC_SPH_type),           pointer     :: RBC_SPH
    integer,                      intent(out) :: error_flag

    ! local variables
    integer        :: i, eps
    integer(IntAs) :: value_Num_Fd
    integer(IntAus):: value_USR, value_df
    real(r8_)      :: local_USR, local_df
    integer(IntAd) :: value_Fd_min, value_Fd_max, step, prev_step
    character(maxlen_IntAd) :: txtval_Fd, txtval_Fd_min, txtval_Fd_max
    character(maxlen_IntAd) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found
    
    ! init
    error_flag = no_error

    ! remember that these arrays have been created by 
    ! rounding real numbers to integers, so allow for a small
    ! rounding error when comparing
    eps = 1

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_Fd,value_Num_Fd,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%USR,value_USR,error_flag)
    if (error_flag .ne. no_error) return

    call GetIntAus(RBC_SPH%df,value_df,error_flag)
    if (error_flag .ne. no_error) return

    local_USR=real(value_USR,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]
    local_df=real(value_df,r8_)*1.e6_r8_ ! convert from [MHz] to [Hz]

    ! min/max value for Fd are not stored in the RBC file
    ! but are derived from USR and df stored in the RBC SPH
    value_Fd_min = int(floor(  -0.5_r8_*local_USR - 0.5_r8_*local_df),IntAd)
    value_Fd_max = int(ceiling( 0.5_r8_*local_USR + 0.5_r8_*local_df),IntAd)

    ! integrety check of the datastructure itself
    if (size(Fd) .ne. value_Num_Fd) then
       call logmsg(log_error,"RBC_SPH%Num_Fd inconsistent with actual size "//&
            "of data array Fd. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    do i=1,value_Num_Fd
       if ( (Fd(i) .lt. value_Fd_min-eps) .or. &
            (Fd(i) .gt. value_Fd_max+eps)       )then
          call SetIntAd(Fd(i),txtval_Fd,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_Fd_min,txtval_Fd_min,error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(value_Fd_max,txtval_Fd_max,error_flag)
          if (error_flag .ne. no_error) return

          call logmsg(log_error,"range Fd_min/max inconsistent with "//&
               "actual content of data array Fd! "//&
               "Fd_min= "//trim(adjustl(txtval_Fd_min))//" [Hz] "//&
               "Fd_max= "//trim(adjustl(txtval_Fd_max))//" [Hz] "//&
               "but Fd(i)= "//trim(adjustl(txtval_Fd))//" [Hz]", &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if
    end do

    ! check first element with min value given in SPH 
    if (Fd(1) .gt. value_Fd_min+eps) then
       call SetIntAd(Fd(1),txtval_Fd,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_Fd_min,txtval_Fd_min,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"Fd_min inconsistent with actual "//&
            "content of data array Fd!"//&
            " Fd_min= "//trim(adjustl(txtval_Fd_min))//&
            " [Hz] but Fd(1)= "//trim(adjustl(txtval_Fd))//" [Hz]", &
            realacc_precision=5)
    end if

    ! check last element with max value given in SPH 
    if (Fd(value_Num_Fd) .lt. value_Fd_max-eps) then
       call SetIntAd(Fd(value_Num_Fd),txtval_Fd,error_flag)
       if (error_flag .ne. no_error) return
       call SetIntAd(value_Fd_max,txtval_Fd_max,error_flag)
       if (error_flag .ne. no_error) return

       call logmsg(log_science_warn,"Fd_max inconsistent with actual "//&
            "content of data array Fd!"//&
            " Fd_max= "//trim(adjustl(txtval_Fd_max))//&
            " [Hz] but Fd(num_Fd)= "//trim(adjustl(txtval_Fd))//" [Hz]", &
            realacc_precision=5)
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAus
    do i=1,value_Num_Fd-1
       step = Fd(i+1)-Fd(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetIntAd(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"stepping in array F_Fd is inconsistent! "//&
               "positive/negative steps are mixed or a zero step did "//&
               "occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)), &
               realacc_precision=5)
          error_flag = error_reading_file
          return
       end if

       prev_step = step
    end do

  end subroutine Screen_Fd
    !  #]
  subroutine Screen_RR(RR,RBC_SPH,error_flag)
    !  #[
    real(FAdoxy), dimension(:), pointer     :: RR
    TYPE(RBC_SPH_type),         pointer     :: RBC_SPH
    integer,                    intent(out) :: error_flag

    ! local variables
    integer        :: i, ios
    integer(IntAs) :: value_Num_RR
    character(maxlen_IntAd) :: txt_val, txt_val2
    character(len=30)       :: txt_i
    real(r8_) :: actual_RR_min, actual_RR_max
    real(r8_) :: step, prev_step
    character(maxlen_IntAd) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found
    character(len=512) :: msg

    real(r8_), parameter :: expected_RR_min = -0.6_r8_
    real(r8_), parameter :: expected_RR_max =  0.6_r8_
    real(r8_), parameter :: eps             = 1.e-6_r8_
    real(r8_), parameter :: eps_zero_check  = 1.e-30_r8_

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_RR,value_Num_RR,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(RR) .ne. value_Num_RR) then
       call logmsg(log_error,"RBC_SPH%Num_RR inconsistent with actual size "//&
            "of data array RR. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! check with range given in SPH 
    actual_RR_min = 0._r8_
    actual_RR_max = 0._r8_
    do i=1,value_Num_RR
       if ( (RR(i) .lt. expected_RR_min-eps) .or. &
            (RR(i) .gt. expected_RR_max+eps) ) then
          write(txt_i,*,iostat=ios) i
          if (ios .ne. 0) goto 998
          call SetFAdoFull_or_Missing(RR(i),txt_val,error_flag)
          if (error_flag .ne. no_error) goto 999
          
          msg = "RR response seems outside valid range!"//&
                " for i= "//trim(adjustl(txt_i))//&
                " RR(i)= "//trim(adjustl(txt_val))
          if (gsov_workaround) then
             call logmsg(log_science_warn,msg,realacc_precision=12)
          else
             call logmsg(log_error,msg,realacc_precision=12)
             error_flag = error_programming
             return
          end if
       end if
       if (RR(i) .lt. actual_RR_min) actual_RR_min = RR(i)
       if (RR(i) .gt. actual_RR_max) actual_RR_max = RR(i)
    end do

    ! check if the RR range of -0.5 upto 0.5 is properly defined
    if ( abs(actual_RR_min-expected_RR_min) .gt. eps) then
       call SetFAdoFull_or_Missing(actual_RR_min,txt_val,error_flag)
       if (error_flag .ne. no_error) goto 996
       call SetFAdoFull_or_Missing(expected_RR_min,txt_val2,error_flag)
       if (error_flag .ne. no_error) goto 997
       
       msg = "RR seems seems not to span the expected"//&
             " range! expected_RR_min= "//trim(adjustl(txt_val2))//&
             " but actual_RR_min= "//trim(adjustl(txt_val))
       if (gsov_workaround) then
          call logmsg(log_science_warn,msg,realacc_precision=12)
       else
          call logmsg(log_error,msg,realacc_precision=12)
          error_flag = error_reading_file
          return
       end if
    end if
    if ( abs(actual_RR_max-expected_RR_max) .gt. eps) then
       call SetFAdoFull_or_Missing(actual_RR_max,txt_val,error_flag)
       if (error_flag .ne. no_error) goto 998
       call SetFAdoFull_or_Missing(expected_RR_max,txt_val2,error_flag)
       if (error_flag .ne. no_error) goto 999
       
       msg = "RR seems seems not to span the expected"//&
             " range! expected_RR_max= "//trim(adjustl(txt_val2))//&
             " but actual_RR_max= "//trim(adjustl(txt_val))
       if (gsov_workaround) then
          call logmsg(log_science_warn,msg,realacc_precision=12)
       else
          call logmsg(log_error,msg,realacc_precision=12)
          error_flag = error_reading_file
          return
       end if
    end if

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAus
    do i=1,value_Num_RR-1
       step = RR(i+1)-RR(i)
       if (abs(step) .lt. eps_zero_check) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetFAdoFull_or_Missing(step,txtval_step,error_flag)
          if (error_flag .ne. no_error) return
          call SetFAdoFull_or_Missing(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return
          call logmsg(log_error,"stepping in array RR is inconsistent! "//&
               "positive/negative steps are mixed or a zero step did "//&
               "occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)),&
               realacc_precision=12)
          error_flag = error_reading_file
          return
       end if

       prev_step = step
    end do

    return

996 call logmsg(log_error,"could not convert real actual_RR_min "//&
                          "to a text string")
    error_flag = error_writing_file
    return

997 call logmsg(log_error,"could not convert real expected_RR_min "//&
                          "to a text string")
    error_flag = error_writing_file
    return

998 call logmsg(log_error,"could not convert real actual_RR_max "//&
                          "to a text string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"could not convert real expected_RR_max "//&
                          "to a text string")
    error_flag = error_writing_file
    return

  end subroutine Screen_RR
    !  #]
  subroutine Screen_Fcalib_PTR(Fcalib_PTR,RBC_SPH,error_flag)
    !  #[
    TYPE(Fcalib_PTR_type),    dimension(:), pointer     :: Fcalib_PTR
    TYPE(RBC_SPH_type),                     pointer     :: RBC_SPH
    integer,                                intent(out) :: error_flag

    ! local variables
    integer :: size_p, size_T, size_RR1, size_RR2
    integer :: i,j,k,ios
    character(len=30) :: txt_i,txt_j,txt_k
    real(r8_) :: freq_val!, freq_err_val!, minfc,maxfc,minfce,maxfce
    integer(IntAs) :: value_Num_P, value_Num_T, value_Num_RR
    character(len=30) :: txt_val

    ! typical values for Fcalib_R are in the range -1.5e9 to 1.5e9
    ! typical values for Fcalib_R_error are 1.7e38 (so missing)
    ! so screening Fcalib_R_error is currently useless
    real(r8_), parameter :: Fcalib_R_min = -2.0e9_r8_
    real(r8_), parameter :: Fcalib_R_max =  2.0e9_r8_


    ! note: this frequency translate to LOS velocity as follows:
    ! LOS = f * lambda/2
    ! so the allowed LOS wind speed range is -266 to 266 m/s
    ! which seems reasonable for screening purposes

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_P,value_Num_P,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_T,value_Num_T,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_RR,value_Num_RR,error_flag)
    if (error_flag .ne. no_error) return

    ! get the datastructure sizes
    size_p   = size(Fcalib_PTR)
    size_T   = size(Fcalib_PTR(1)%Fcalib_TR)
    size_RR1 = size(Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R)
    size_RR2 = size(Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R_error)

    ! integrety checks of the datastructure itself
    if (size_p .ne. value_Num_P) then
       call logmsg(log_error,"RBC_SPH%Num_P inconsistent with actual size "//&
            "of data array Fcalib_PTR. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_T .ne. value_Num_T) then
       call logmsg(log_error,"RBC_SPH%Num_T inconsistent with actual size "//&
            "of data array Fcalib_PTR(1)%Fcalib_TR. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_RR1 .ne. value_Num_RR) then
       call logmsg(log_error,"RBC_SPH%Num_RR inconsistent with actual size "//&
            "of data array Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R. "//&
            "This points to a programming error in the RBC reading routine...")
       error_flag = error_programming
       return
    end if
    if (size_RR2 .ne. value_Num_RR) then
       call logmsg(log_error,"RBC_SPH%Num_RR inconsistent with actual size "//&
            "of data array Fcalib_PTR(1)%Fcalib_TR(1)%Fcalib_R_error. "//&
            "This points to a programming error in the RBC reading routine...")
       error_flag = error_programming
       return
    end if
    
    ! screen the data itself
    !minfc  = 1.7e38_r8_
    !maxfc  = 0._r8_
    !minfce = 1.7e38_r8_
    !maxfce = 0._r8_
    do i=1,size_p
       do j=1,size_T
          kloop: do k=1,size_RR1
             ! note that I cannot check much on these data values, 
             ! because I don't know whether they are supposed to
             ! be normalised to unity (top or surface) for example.
             ! Therefore only check them for being non-negative
             freq_val     = Fcalib_PTR(i)%Fcalib_TR(j)%Fcalib_R(k)
             !freq_err_val = Fcalib_PTR(i)%Fcalib_TR(j)%Fcalib_R_error(k)

             if (gsov_workaround) then
                if (missing_real(freq_val)) cycle kloop
             end if

             if ( (freq_val .lt. Fcalib_R_min) .or. &
                  (freq_val .gt. Fcalib_R_max)      ) then
                write(txt_i,*,iostat=ios) i
                if (ios .ne. 0) goto 996
                write(txt_j,*,iostat=ios) j
                if (ios .ne. 0) goto 997
                write(txt_k,*,iostat=ios) k
                if (ios .ne. 0) goto 998
                call SetFAdoFull_or_Missing(freq_val,txt_val,error_flag)
                if (error_flag .ne. no_error) goto 999
                
                call logmsg(log_error,"out-of-range spectral response "//&
                            "value found in array "//&
                            "Fcalib_PTR(i)%Fcalib_TR(j)%Fcalib_R(k), for"//&
                            " i= "//trim(adjustl(txt_i))//&
                            " j= "//trim(adjustl(txt_j))//&
                            " k= "//trim(adjustl(txt_k))//&
                            " val= "//trim(adjustl(txt_val)),&
                            realacc_precision=12)
                error_flag = error_reading_file
                return
             end if
             !if (freq_val .gt. maxfc) maxfc=freq_val
             !if (freq_val .lt. minfc) minfc=freq_val
             !if (freq_err_val .gt. maxfce) maxfce=freq_err_val
             !if (freq_err_val .lt. minfce) minfce=freq_err_val
          end do kloop
       end do
    end do

    return

996 call logmsg(log_error,"could not convert integer i to a text string")
    error_flag = error_writing_file
    return
997 call logmsg(log_error,"could not convert integer j to a text string")
    error_flag = error_writing_file
    return
998 call logmsg(log_error,"could not convert integer k to a text string")
    error_flag = error_writing_file
    return
999 call logmsg(log_error,"could not convert real freq_val "//&
                          "to a text string")
    error_flag = error_writing_file
    return

  end subroutine Screen_Fcalib_PTR
    !  #]
  subroutine Screen_Nab_PTFd(Nab_PTFd,RBC_SPH,error_flag)
    !  #[
    TYPE(Nab_PTFd_type), dimension(:), pointer     :: Nab_PTFd
    TYPE(RBC_SPH_type),                pointer     :: RBC_SPH
    integer,                           intent(out) :: error_flag

    ! local variables
    integer :: size_p, size_T, size_Na_Fd, size_Nb_Fd
    integer(IntAs)    :: value_Num_P, value_Num_T, value_Num_Fd

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_P,value_Num_P,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_T,value_Num_T,error_flag)
    if (error_flag .ne. no_error) return
    call GetIntAs(RBC_SPH%Num_Fd,value_Num_Fd,error_flag)
    if (error_flag .ne. no_error) return

    ! get the datastructure sizes
    size_p     = size(Nab_PTFd)
    size_T     = size(Nab_PTFd(1)%Nab_TFd)
    size_Na_Fd = size(Nab_PTFd(1)%Nab_TFd(1)%Na_Fd)
    size_Nb_Fd = size(Nab_PTFd(1)%Nab_TFd(1)%Nb_Fd)

    ! integrety checks of the datastructure itself
    if (size_p .ne. value_Num_P) then
       call logmsg(log_error,"RBC_SPH%Num_P inconsistent with actual size "//&
            "of data array Nab_PTFd. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_T .ne. value_Num_T) then
       call logmsg(log_error,"RBC_SPH%Num_T inconsistent with actual size "//&
            "of data array Nab_PTFd(1)%Nab_TFd. This points to a "//&
            "programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if
    if (size_Na_Fd .ne. value_Num_Fd) then
       call logmsg(log_error,"RBC_SPH%Num_Fd inconsistent with actual size "//&
            "of data array Nab_PTFd(1)%Nab_TFd(1)%Na_Fd. "//&
            "This points to a programming error in the RBC reading routine...")
       error_flag = error_programming
       return
    end if
    if (size_Nb_Fd .ne. value_Num_Fd) then
       call logmsg(log_error,"RBC_SPH%Num_Fd inconsistent with actual size "//&
            "of data array Nab_PTFd(1)%Nab_TFd(1)%Nb_Fd. "//&
            "This points to a programming error in the RBC reading routine...")
       error_flag = error_programming
       return
    end if
    
    ! screen the data itself
    ! actually no usefull screening can be implemented, since 
    ! the datatype is IntAul (no check for negative possible)
    ! and all values from 0-maxint seem possible here...

    !do i=1,size_p
    !   do j=1,size_T
    !      do k=1,size_RR1
    !         Na_Fd  = Nab_PTFd(i)%Nab_TFd(j)%Na_Fd(k)
    !         Nb_Fd  = Nab_PTFd(i)%Nab_TFd(j)%Nb_Fd(k)
    !      end do
    !   end do
    !end do

    return

  end subroutine Screen_Nab_PTFd
    !  #]
  subroutine Screen_Fint_R(Fint_R,RBC_SPH,error_flag)
    !  #[
    integer(IntAd), dimension(:), pointer     :: Fint_R
    TYPE(RBC_SPH_type),           pointer     :: RBC_SPH
    integer,                      intent(out) :: error_flag

    ! local variables
    integer        :: i
    integer(IntAs) :: value_Num_RR
    integer(IntAd) :: step, prev_step
!    integer(IntAd) :: value_Fint_R_min, value_Fint_R_max
!    character(maxlen_IntAd) :: txtval_Fint_R_min, txtval_Fint_R_max
!    character(maxlen_IntAd) :: txtval_Fint_R
    character(maxlen_IntAd) :: txtval_step, txtval_prev_step
    logical :: positive_stepping, negative_stepping, error_found
    logical :: stepping_warning_issued

    ! init
    error_flag = no_error

    ! get some numerical values from the RBC SPH
    call GetIntAs(RBC_SPH%Num_RR,value_Num_RR,error_flag)
    if (error_flag .ne. no_error) return

    ! integrety check of the datastructure itself
    if (size(Fint_R) .ne. value_Num_RR) then
       call logmsg(log_error,"RBC_SPH%Num_RR inconsistent with actual size "//&
            "of data array Fint_R. This points to "//&
            "a programming error in the RBC reading routines...")
       error_flag = error_programming
       return
    end if

    ! this array seems not yet filled with sensible data
    ! so no screening is yet implemented

    ! check with allowed range
!    do i=1,value_Num_RR
!       if ( (Fint_R(i) .lt. value_Fint_R_min-eps) .or. &
!            (Fint_R(i) .gt. value_Fint_R_max+eps)       )then
!          call SetIntAd(Fint_R(i),txtval_Fint_R,error_flag)
!          if (error_flag .ne. no_error) return
!          call SetIntAd(value_Fint_R_min,txtval_Fint_R_min,error_flag)
!          if (error_flag .ne. no_error) return
!          call SetIntAd(value_Fint_R_max,txtval_Fint_R_max,error_flag)
!          if (error_flag .ne. no_error) return
!
!          call logmsg(log_error,"range Fint_R_min/max inconsistent with "//&
!               "actual content of data array Fint_R! "//&
!               "Fint_R_min= "//trim(adjustl(txtval_Fint_R_min))//" [Hz] "//&
!               "Fint_R_max= "//trim(adjustl(txtval_Fint_R_max))//" [Hz] "//&
!               "but Fint_R(i)= "//trim(adjustl(txtval_Fint_R))//" [Hz]")
!          error_flag = error_reading_file
!          return
!       end if
!    end do

    ! check stepping to be non-zero and all negative or all positive
    ! (note that this array is used for interpolations, so if the
    !  values are non-monotonic we are in trouble!)
    positive_stepping = .false.
    negative_stepping = .false.
    error_found       = .false.
    prev_step = missing_indicator_IntAd
    stepping_warning_issued = .false.
    do i=1,value_Num_RR-1
       step = Fint_R(i+1)-Fint_R(i)
       if (step .eq. 0) then
          error_found = .true.
       end if
       if (step .lt. 0) then
          if (positive_stepping) error_found = .true.
          if (.not. negative_stepping) negative_stepping = .true.
       end if
       if (step .gt. 0) then
          if (negative_stepping) error_found = .true.
          if (.not. positive_stepping) positive_stepping = .true.
       end if

       if (error_found) then
          call SetIntAd(step,     txtval_step,     error_flag)
          if (error_flag .ne. no_error) return
          call SetIntAd(prev_step,txtval_prev_step,error_flag)
          if (error_flag .ne. no_error) return

          ! reduce the severity of this error to warn, since
          ! our current files seem to have this array not
          ! properly filled. In our test files this array partly
          ! is filled with -MaxIntAd and partly with 0 ...

          if (.not. stepping_warning_issued) then
             call logmsg(log_science_warn, &
                         "stepping in array Fint_R is inconsistent!"//&
          !call logmsg(log_error,"stepping in array Fint_R is inconsistent!"//&
               " positive/negative steps are mixed or a zero step did"//&
               " occur. step= "//trim(adjustl(txtval_step))//&
               " prev_Step= "//trim(adjustl(txtval_prev_step)), &
               realacc_precision=5)
          !error_flag = error_reading_file
          !return
          end if
          stepping_warning_issued = .true.
       end if

       prev_step = step
    end do

  end subroutine Screen_Fint_R
    !  #]
  subroutine Screen_RBC_Data(RBC,error_flag)
    !  #[
    TYPE(RBC_DataType), intent(in)  :: RBC
    integer,            intent(out) :: error_flag

    error_flag = no_error

    call logmsg(log_progress, "RBC screening starting")

    call Screen_P_grid(RBC%RBC_DS%P_grid,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%P_grid done")

    call Screen_T_grid(RBC%RBC_DS%T_grid,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%T_grid done")

    call Screen_F_grid(RBC%RBC_DS%F_Gridtmp,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%F_Gridtmp done")

    call Screen_Spec_grid(RBC%RBC_DS%Spec_Grid_PTF,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%Spec_Grid_PTF done")

    call Screen_F_FP(RBC%RBC_DS%F_FP,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%F_FP done")

    call Screen_TA_FP(RBC%RBC_DS%TA_FP,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%TA_FP done")

    call Screen_TB_FP(RBC%RBC_DS%TB_FP,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%TB_FP done")

    call Screen_Fd(RBC%RBC_DS%Fd,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%Fd done")

    call Screen_RR(RBC%RBC_DS%RR,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%RR done")

    call Screen_Fcalib_PTR(RBC%RBC_DS%Fcalib_PTR,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%Fcalib_PTR done")

    call Screen_Nab_PTFd(RBC%RBC_DS%Nab_PTFd,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%Nab_PTFd done")

    call Screen_Fint_R(RBC%RBC_DS%Fint_R,RBC%SPH,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug,"screening RBC%RBC_DS%Fint_R done")

    call logmsg(log_progress, "RBC screening done")

  end subroutine Screen_RBC_Data
    !  #]
  !-----------------------------
end module screening_rbc_data
