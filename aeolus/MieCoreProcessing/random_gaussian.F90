module random_gaussian
  !  #[ Description
  !---------------------------------------------------
  ! purpose: a module with some helper routines
  ! 
  !    Written by:  Jos de Kloe.
  !    created:     25-Aug-2008 (copy from functions already defined
  !                              in GenerateTestAccdCounts.F90)
  !    Modifications
  !    -------------
  !    11-Sep-2008 J. de Kloe  removed Gaussian to its own module
  !    19-Feb-2014 J. de kloe  fix a real .eq. comparison
  !
  !---------------------------------------------------
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE numerics, only: r8_
  !  #]
contains
  !-------------------
  subroutine init_random_nr_generator(s1,s2)
    !  #[
    integer, intent(in) :: s1,s2

    ! local variables
    integer :: nrandomseeds, i
    integer, dimension(:), allocatable :: randomseeds

    ! prepare the default Fortran90 random generator

    ! retrieve the number of random seeds used by the current
    ! implementation. This is platform and compiler dependent:
    ! -g95 32 bit uses 4 seeds
    ! -g95 64 bit uses 2 seeds
    ! -gfortran 32 and 64 bit use 8 seeds
    ! -pgf90 uses 34 seeds
    ! -ifort uses 2 seeds

    call random_seed(size=nrandomseeds)
    !print *,"size of seeds array for this compiler: n=",nrandomseeds
    allocate(randomseeds(nrandomseeds))
    do i=1,nrandomseeds
       randomseeds(i) = s1 + s2*i
    end do
    CALL random_seed(put=randomseeds(1:nrandomseeds))
    deallocate(randomseeds)

  end subroutine init_random_nr_generator
    !  #]
  function gaussian_rnd_nr() result(r)
    !  #[
    !-------------------------------------------
    ! a function, inspired on gasdev from numerical recipes
    ! to calculate a gaussian distributed random number
    !-------------------------------------------
    ! see http://www.bearcave.com/misl/misl_tech/wavelets/hurst/random.html
    ! or  http://www.taygeta.com/random/gaussian.html
    ! which make clear that this algorithm is only used by,
    ! and certainly not invented by numerical recipes.
    !-------------------------------------------
    real(r8_) :: r ! result

    integer,   save :: iset = 0
    real(r8_), save :: gset
    real(r8_) :: v1,v2,rsq,fac,u1,u2

    if (iset.eq.0) then
1      call random_number(u1)
       call random_number(u2)
       v1  = u1*2 - 1.0_r8_
       v2  = u2*2 - 1.0_r8_
       rsq = v1*v1 + v2*v2
       if ((rsq .ge. 1.0_r8_) .or. (abs(rsq) .lt. 1.e-20_r8_) ) goto 1
       fac  = sqrt(-2.0_r8_*log(rsq)/rsq)
       gset = v1*fac
       r    = v2*fac
       iset = 1
    else
       r    = gset
       iset = 0
    end if

    return

  end function gaussian_rnd_nr
    !  #]
  !-------------------
end module random_gaussian
