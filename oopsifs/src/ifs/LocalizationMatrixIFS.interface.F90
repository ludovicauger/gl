!> Interfaces to be called from C++ for Fortran handling of model fields
module localization_interface_mod

  use yomct0,  only : lelam
  use parkind1 , only : jprb, jpim
  use iso_c_binding
  use config_mod
  use fields_base_mod
  use fields_list_mod
  use localization_data_mod
  use localization_mod
  use elocalization_setup_mod

  use mpl_data_module
  use geometry_mod
  use geometry_interface_mod
  use pm_linked_list_mod


  ! TODO: use elocalization_setup_mod

  implicit none

  ! A derived type to hold private localizationibutes
  type localization
    type(def_loc)       :: loc
  end type localization

  private
  type(pm_linked_list) :: localization_list

  public :: get_localization

! ------------------------------------------------------------------------------
contains

  ! ------------------------------------------------------------------------------
  subroutine ifs_localization_setup_c(c_self, c_conf, c_geom) &
    & bind(c,name='ifs_localization_setup_f90')
    !** Read localization config **
    !
    ! Be aware that :
    ! ---------------
    !  1. if loctype=1 (Spectral localization, vertical by explicit matrix)
    !    * for the horizontal :
    !        - if provided, optimal lengthscales (based on Ménétrier et al (2015))
    !        are expected to correspond to Daley's lengthscale of Gaspari and Cohn (GC) function
    !        - empirical lengthscales broadly equal to "2c" lengths of GC are expected
    !        => the normalization within GC is canceled upstream
    !    * for the vertical :
    !        - optimal localization functions can be explicitely provided
    !        - for empirical lengthscales, the same treatment than for the horizontal is done
    !
    !  2. if loctype=2 (Gridpoint localization, vertical by deformed recursive filters)
    !      Quasi Gaussian functions are used instead of GC's
    !    * for the horizontal :
    !       - empirical values are expected to be Daley's lengthscales of a Gaussian
    !       - diagnosed values for the horizontal are converted to Daley's lengthscales of a Gaussian
    !    * for the vertical :
    !       - optimal localization functions can be explicitely provided
    !       - empirical values are expected to be Daley's lengthscales of a Gaussian
    !
    !  3. if loctype=3 (Spectral localization, vertical by deformed recursive filters)
    !    * for the horizontal, same as loctype=1
    !    * for the vertical, same as loctype=2
    !
    !

    implicit none
    integer(kind=c_int)   , intent(inout) :: c_self
    type(c_ptr)           , intent(inout) :: c_conf
    integer(kind=c_int)   , intent(in)    :: c_geom !< Geometry

    type(localization), pointer   :: self
    type(geometry),     pointer   :: geom
    logical                       :: llev1,llev2,llev,l_exist
    real(kind=jprb)               :: hlen1,hlen2,lvl,vlen1,vlen2
    integer(kind=jpim)            :: lev1,lev2,ipt,jlev,ilen,jtrunc,isep,nflevg
    character(len=8)              :: ctag
    character(len=3)              :: cpoint
    type(localization)            :: template


#include "abor1.intfb.h"
    !--------------------------------------------
    write(*,*) '====> ifs_loc_setup'

    call localization_list%add(c_self,template)
    self=>get_localization(c_self)

    geom=>get_geometry(c_geom)
    self%loc%geom => geom

    !* Define horizontal localization lengths
    !----------------------------------------

    nflevg=self%loc%geom%yrdimv%nflevg
    allocate(self%loc%hlengths(nflevg+1))
    self%loc%type = config_get_int(c_conf,"loc_type")

    llev1=config_element_exists(c_conf, "levl_001")
    llev2=config_element_exists(c_conf, "levl_002")

    if (llev1.and.llev2) then
      lev1=config_get_int(c_conf,"levl_001")
      hlen1=config_get_real(c_conf,"hlen_001")
      self%loc%hlengths(1)=hlen1
      llev=.true.
      ipt=2
      write(cpoint,'(I0.3)') ipt

      do while (llev)
        ctag="levl_"//cpoint
        lev2=config_get_int(c_conf,ctag)
        ctag="hlen_"//cpoint
        hlen2=config_get_real(c_conf,ctag)

        do jlev=lev1+1,lev2-1
          lvl=jlev
          lvl=(lvl-lev1)/(lev2-lev1)
          self%loc%hlengths(jlev)=(1.0_jprb-lvl)*hlen1+lvl*hlen2
        enddo
        self%loc%hlengths(lev2)=hlen2

        ipt=ipt+1
        write(cpoint,'(I0.3)') ipt
        ctag="levl_"//cpoint
        llev=config_element_exists(c_conf, ctag)
        lev1=lev2
        hlen1=hlen2
      enddo

      if (lev2/=(nflevg+1)) then
        call abor1('ifs_loc_setup : WRONG HORIZONTAL LOCALIZATION '//&
          & 'LENGTHs IN XML FILE')
      endif

    else
      self%loc%hlength = config_get_real(c_conf,"h_length_scale")
      self%loc%hlengths(:) = self%loc%hlength
    endif
    if (self%loc%type.eq.1.OR.self%loc%type.eq.3) then
      self%loc%hlengths(:) = self%loc%hlengths(:) * SQRT(3.0_jprb/10.0_jprb)
      write(*,*) 'hlengths normalized to get the right Gaspari and Cohn lengths'
    endif

    ! Overwrite horizontal localization lengths from file if available
    self%loc%clfile_h='NO_HORZLOC_FILE'
    if ( config_element_exists(c_conf, "explicit_horzloc_file") ) then
      self%loc%clfile_h = config_get_string(c_conf, &
        & len(self%loc%clfile_h),"explicit_horzloc_file")
      inquire(file=self%loc%clfile_h,exist=l_exist)
      if (l_exist) then
        write(*,*) "Reading Daley's horizontal localization lengths in ",trim(self%loc%clfile_h)
        open(unit=60,file=trim(self%loc%clfile_h),form='formatted')
        do jlev=1,nflevg+1
          read(60,*) self%loc%hlengths(jlev)
        enddo
        if (self%loc%clfile_h(13:15).eq."gas") then
          write(*,*) ' => corresponding to a Gaspari and Cohn function'
        elseif (self%loc%clfile_h(13:15).eq."gau") then
          write(*,*) ' => corresponding to a Gaussian function'
        endif
        close(60)
      endif
    endif

    write(*,*) "PROFIL HLEN:", self%loc%hlengths

    ! Switch to activate FDL
    self%loc%l_flowdep_hzloc = .false.
    if ( config_element_exists(c_conf, "flowdep_hzloc") ) then
        self%loc%l_flowdep_hzloc = .true.
    endif

    !* Define vertical localization lengths
    !--------------------------------------

    self%loc%vlength = config_get_real(c_conf,"v_length_scale")

    self%loc%l_vert_loc_ps = .true.
    if ( config_element_exists(c_conf, "vert_loc_no_ps") ) then
        self%loc%l_vert_loc_ps = .false.
    endif

    self%loc%l_flowdep_vtloc = .false.
    if ( config_element_exists(c_conf, "flowdep_vtloc") ) then
        self%loc%l_flowdep_vtloc = .true.
    endif

    if (self%loc%type.eq.1) then
      self%loc%vlength = self%loc%vlength * sqrt(3.0_jprb/10.0_jprb)
      write(*,*) 'vlength normalized to get the right Gaspari and Cohn length'
    endif

    self%loc%clfile_v='NO_VERTLOC_FILE'
    if ( config_element_exists(c_conf, "explicit_vertloc_file") ) then
      self%loc%clfile_v = config_get_string(c_conf, &
        & len(self%loc%clfile_v),"explicit_vertloc_file")
    endif

    ! Allow vertical localisation not to be positive in the spectral case only
    self%loc%l_vert_loc_is_positive = .true.
    if ( config_element_exists(c_conf, "vert_loc_not_positive") .and. self%loc%type==1 ) then
      self%loc%l_vert_loc_is_positive = .false.
    endif

    ! Realize setup
    if (LELAM) then
       call elocalization_setup(self%loc)
    else
       call localization_setup(self%loc)
    endif

    return
  end subroutine ifs_localization_setup_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_localization_delete_c(c_self) bind(c,name='ifs_localization_delete_f90')


    implicit none
    integer(kind=c_int)   , intent(inout) :: c_self
    type(localization), pointer :: self

    self=>get_localization(c_self)
    ! TODO:
    ! call delete_localization(self)
    call localization_list%remove(c_self)
    c_self = 0

    return
  end subroutine ifs_localization_delete_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_localization_mult_c(c_self, c_dx) bind(c,name='ifs_localization_mult_f90')

    implicit none
    integer(kind=c_int)   , intent(in)    :: c_self
    integer(kind=c_int)   , intent(inout) :: c_dx

    type(localization), pointer       :: self
    class(*)          , pointer       :: this_dx=>null()

    self=>get_localization(c_self)
    call fields_list%get(c_dx, this_dx)

    select type(dx => this_dx)
    type is (fields_base)
      call localization_mult(self%loc, dx)
    class default
       call abor1('ifs_localization_mult_c : unexpected type ')
    end select

  end subroutine ifs_localization_mult_c

! ------------------------------------------------------------------------------
function  get_localization(c_self)
integer(kind=c_int), intent(in) :: c_self
type(localization),pointer ::  get_localization
class(*),pointer :: this=>null()

call localization_list%get(c_self,this)
select type(self => this)
type is (localization)
  get_localization=>self
class default
  call abor1('get_localization : unexpected type ')
end select

end function get_localization

! ------------------------------------------------------------------------------
end module localization_interface_mod

