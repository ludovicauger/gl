module verticalprofilemultiplier_interface_mod
  !> Interfaces to be called from C++ for handling
  use iso_c_binding
  use parkind1, only: jprb, jpim
  use config_mod
  use envar_tools_mod
  use pm_linked_list_mod
  implicit none
  save

  type(pm_linked_list) :: verticalprofilemultiplier_list

  private
  public :: get_verticalprofilemultiplier

contains

  ! ------------------------------------------------------------------------------

  subroutine ifs_vertical_profile_create_c(c_self, c_conf) bind(c,name='ifs_vertical_profile_create_f90')

    implicit none
    integer(kind=c_int),intent(inout) :: c_self
    type(c_ptr)        ,intent(in)    :: c_conf  !< Configuration

    type(vertical_profile) :: template
    type(vertical_profile), pointer :: self

    logical            :: llev1,llev2,llev
    real(kind=jprb)    :: lev1,lev2,coef1,coef2,lvl
    integer(kind=jpim) :: ipt,jlev,nlev
    character(len=8)   :: ctag
    character(len=3)   :: cpoint

    call verticalprofilemultiplier_list%add(c_self,template)
    self=>get_verticalprofilemultiplier(c_self)

    if (config_element_exists(c_conf, "top_coefficient") ) then
      self%top_coefficient = config_get_real(c_conf, "top_coefficient")
      self%bottom_coefficient = config_get_real(c_conf, "bottom_coefficient")
      self%top_pressure = config_get_real(c_conf, "top_pressure")
      self%bottom_pressure = config_get_real(c_conf, "bottom_pressure")
      self%l_is_sqrt = config_element_exists(c_conf, "sqrt")
    else
      llev=.true.
      ipt=0
      do while (llev)
        ipt=ipt+1
        write(cpoint,'(I0.3)') ipt
        ctag="levl_"//cpoint
        llev=config_element_exists(c_conf, ctag)
        if (llev) nlev=config_get_real(c_conf,ctag)
      enddo

      allocate(self%vert_profile(nlev))
      lev1=config_get_real(c_conf,"levl_001")
      coef1=config_get_real(c_conf,"coef_001")
      self%vert_profile(1)=coef1
      llev=.true.
      ipt=2
      write(cpoint,'(I0.3)') ipt
      do while (llev)
        ctag="levl_"//cpoint
        lev2=config_get_real(c_conf,ctag)
        ctag="coef_"//cpoint
        coef2=config_get_real(c_conf,ctag)

        do jlev=lev1+1,lev2-1
          lvl=jlev
          lvl=(lvl-lev1)/(lev2-lev1)
          self%vert_profile(jlev)=(1.0_jprb-lvl)*coef1+lvl*coef2
        enddo
        self%vert_profile(lev2)=coef2

        ipt=ipt+1
        write(cpoint,'(I0.3)') ipt
        ctag="levl_"//cpoint
        llev=config_element_exists(c_conf, ctag)
        lev1=lev2
        coef1=coef2
      enddo
      !write(*,*) "VERTICAL_PROFILE: ",self%vert_profile(:)

      self%l_init=.true.
    endif

  end subroutine ifs_vertical_profile_create_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_vertical_profile_mult_c(c_self, c_xx) bind(c,name='ifs_vertical_profile_mult_f90')
    use fields_base_mod
    use fields_list_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_xx

    type(vertical_profile), pointer :: self
    class(*),pointer :: this_xx=>null()

    call fields_list%get(c_xx, this_xx)
    self=>get_verticalprofilemultiplier(c_self)
    select type(xx => this_xx)
      class is (fields_base)
      call vertical_profile_mult(self, xx)
      class default
      call abor1('ifs_vertical_profile_mult_c : unexpected type ')
    end select

  end subroutine ifs_vertical_profile_mult_c

  ! ------------------------------------------------------------------------------
  function  get_verticalprofilemultiplier(c_self)
    integer(kind=c_int), intent(in) :: c_self
    type(vertical_profile),pointer ::  get_verticalprofilemultiplier
    class(*),pointer :: this=>null()

    call verticalprofilemultiplier_list%get(c_self,this)
    select type(self => this)
      type is (vertical_profile)
      get_verticalprofilemultiplier=>self
      class default
      call abor1('get_verticalprofilemultiplier : unexpected type ')
    end select

  end function get_verticalprofilemultiplier

! ------------------------------------------------------------------------------
end module verticalprofilemultiplier_interface_mod
